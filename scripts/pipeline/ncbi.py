
"""NCBI RefSeq selection, metadata collection, and FASTA downloads."""

from __future__ import annotations

import json
import shutil
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

from .config import API, API_KEY, SPECIES
from .helpers import normalise_identifier


class NCBIRequestError(RuntimeError):
    """Raised when an NCBI request cannot be completed."""


def request_url(url, params=None, accept="application/json", timeout=180):
    if params:
        url += "?" + urllib.parse.urlencode(params)

    headers = {
        "Accept": accept,
        "User-Agent": "AMR-Gene-Explorer/3.0",
    }

    if API_KEY:
        headers["api-key"] = API_KEY

    last_error = None

    for attempt in range(1, 5):
        try:
            time.sleep(0.4)
            request = urllib.request.Request(url, headers=headers)
            return urllib.request.urlopen(request, timeout=timeout)

        except urllib.error.HTTPError as error:
            if error.code != 429 and error.code < 500:
                raise NCBIRequestError(
                    f"NCBI returned HTTP {error.code}."
                ) from error
            last_error = error

        except (urllib.error.URLError, TimeoutError, OSError) as error:
            last_error = error

        if attempt < 4:
            wait = 2 ** attempt
            print(
                f"Temporary NCBI connection problem. "
                f"Retrying in {wait} seconds."
            )
            time.sleep(wait)

    raise NCBIRequestError(f"NCBI request failed: {last_error}")


def get_refseq_reports(taxon):
    params = {
        "filters.assembly_level": "complete_genome",
        "filters.assembly_source": "refseq",
        "filters.assembly_version": "current",
        "filters.exclude_atypical": "true",
        "page_size": 1000,
    }

    reports = []

    while True:
        with request_url(
            f"{API}/genome/taxon/{taxon}/dataset_report",
            params=params,
        ) as response:
            data = json.load(response)

        reports.extend(data.get("reports", []))
        token = data.get("next_page_token")

        if not token:
            break

        params["page_token"] = token

    return sorted(
        reports,
        key=lambda item: item.get("accession", ""),
    )


def get_attribute(biosample, *names):
    wanted = {name.casefold() for name in names}

    for attribute in biosample.get("attributes") or []:
        if str(attribute.get("name", "")).casefold() in wanted:
            value = attribute.get("value")
            if value not in (None, ""):
                return str(value)

    return ""


def make_metadata_row(species, report):
    organism = report.get("organism") or {}
    assembly = report.get("assembly_info") or {}
    stats = report.get("assembly_stats") or {}
    biosample = assembly.get("biosample") or {}
    infra = organism.get("infraspecific_names") or {}

    strain = (
        infra.get("strain", "")
        or get_attribute(biosample, "strain")
        or infra.get("isolate", "")
        or get_attribute(biosample, "isolate")
    )

    raw_size = stats.get("total_sequence_length")

    try:
        genome_size = (
            int(raw_size)
            if raw_size not in (None, "")
            else ""
        )
    except (ValueError, TypeError):
        genome_size = ""

    return {
        "species": species,
        "accession": report.get("accession", ""),
        "source": "NCBI RefSeq",
        "source_type": "NCBI",
        "source_path": "",
        "organism": organism.get("organism_name", ""),
        "strain": str(strain).strip(),
        "assembly_name": assembly.get("assembly_name", ""),
        "assembly_level": assembly.get("assembly_level", ""),
        "genome_size": genome_size,
        "biosample": biosample.get("accession", ""),
        "isolation_source": get_attribute(
            biosample,
            "isolation_source",
            "isolation source",
        ),
        "host": get_attribute(biosample, "host"),
        "location": get_attribute(
            biosample,
            "geo_loc_name",
            "geographic location",
        ),
        "collection_date": get_attribute(
            biosample,
            "collection_date",
            "collection date",
        ),
        "download_status": "NOT_STARTED",
        "download_error": "",
    }


def select_ncbi_genomes(per_species):
    selected = []

    for species, settings in SPECIES.items():
        print(f"\nNCBI selection: {species}")

        reports = get_refseq_reports(settings["taxon"])
        species_rows = []
        seen_strains = set()
        seen_biosamples = set()

        for report in reports:
            row = make_metadata_row(species, report)

            if not row["organism"].casefold().startswith(
                species.casefold()
            ):
                continue

            if not row["accession"].startswith("GCF_"):
                continue

            strain_key = normalise_identifier(row["strain"])
            biosample_key = row["biosample"].casefold()

            if not strain_key or strain_key in seen_strains:
                continue

            if biosample_key and biosample_key in seen_biosamples:
                continue

            seen_strains.add(strain_key)

            if biosample_key:
                seen_biosamples.add(biosample_key)

            species_rows.append(row)

            if len(species_rows) == per_species:
                break

        print(
            f"Selected {len(species_rows)} of "
            f"{per_species} for {species}."
        )

        if len(species_rows) < per_species:
            raise NCBIRequestError(
                f"NCBI returned only {len(species_rows)} distinct "
                f"strains for {species}; {per_species} requested."
            )

        selected.extend(species_rows)

    return selected


def download_genome_fasta(accession, destination):
    params = {
        "include_annotation_type": "GENOME_FASTA",
        "filename": f"{accession}.zip",
    }

    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)

    part_path = destination.with_name(destination.name + ".part")

    try:
        with tempfile.TemporaryDirectory() as temp_dir:
            zip_path = Path(temp_dir) / "genome_package.zip"

            with request_url(
                f"{API}/genome/accession/{accession}/download",
                params=params,
                accept="application/zip",
                timeout=600,
            ) as response, open(zip_path, "wb") as output:
                shutil.copyfileobj(response, output)

            with zipfile.ZipFile(zip_path) as archive:
                corrupt = archive.testzip()

                if corrupt:
                    raise ValueError(
                        f"NCBI download archive failed integrity check: "
                        f"{corrupt}"
                    )

                fna_files = [
                    name for name in archive.namelist()
                    if name.lower().endswith(".fna")
                ]

                genomic = [
                    name for name in fna_files
                    if name.lower().endswith("_genomic.fna")
                ]

                if len(genomic) == 1:
                    selected = genomic[0]
                elif len(genomic) > 1:
                    raise ValueError(
                        "Multiple genomic FASTA files were found "
                        "in the NCBI package."
                    )
                elif len(fna_files) == 1:
                    selected = fna_files[0]
                else:
                    raise ValueError(
                        "No unambiguous genomic FASTA was found "
                        "in the NCBI package."
                    )

                with archive.open(selected) as source, open(
                    part_path,
                    "wb",
                ) as output:
                    shutil.copyfileobj(source, output)

        if not part_path.is_file() or part_path.stat().st_size == 0:
            raise ValueError("The extracted FASTA is missing or empty.")

        part_path.replace(destination)

    finally:
        if part_path.exists():
            part_path.unlink()