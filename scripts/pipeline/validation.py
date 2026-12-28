
"""FASTA discovery, parsing, validation, and duplicate detection."""

from __future__ import annotations

import hashlib
import re
from collections import Counter
from pathlib import Path

from Bio import SeqIO

from .config import (
    RAW,
    NCBI_COLLECTED,
    FASTA_EXTENSIONS,
    DNA_IUPAC,
    AMBIGUOUS,
    PROTEIN_SPECIFIC,
)
from .helpers import (
    sha256_file,
    resolve_path,
    find_previous_metadata,
    infer_species_from_raw_folder,
    clean_species,
)


def discover_fasta_files(directory):
    directory = Path(directory).expanduser()

    if not directory.exists():
        return []

    if directory.is_file():
        if directory.suffix.lower() in FASTA_EXTENSIONS:
            return [directory.resolve()]
        return []

    return sorted(
        (
            path.resolve()
            for path in directory.rglob("*")
            if path.is_file()
            and path.suffix.lower() in FASTA_EXTENSIONS
        ),
        key=lambda path: str(path).casefold(),
    )


def discover_all_inputs(extra_inputs):
    discovered = []

    for directory in (RAW, NCBI_COLLECTED):
        discovered.extend(discover_fasta_files(directory))

    for item in extra_inputs:
        path = Path(item).expanduser()

        if path.exists():
            discovered.extend(discover_fasta_files(path))
        else:
            print(f"WARNING: Input not found: {path}")

    unique = {
        str(path.resolve()).casefold(): path.resolve()
        for path in discovered
    }

    return sorted(
        unique.values(),
        key=lambda path: str(path).casefold(),
    )


def read_fasta(path):
    result = {
        "readable": True,
        "read_error": "",
        "structure_errors": [],
        "records": [],
        "counts": Counter(),
        "lowercase": False,
        "possible_protein": False,
        "sequence_fingerprint": "",
    }

    try:
        if not path.is_file() or path.stat().st_size == 0:
            raise OSError("FASTA file is missing or empty.")

        seen_ids = set()
        has_header = False

        with open(path, encoding="ascii") as handle:
            for number, raw in enumerate(handle, start=1):
                line = raw.rstrip("\r\n")

                if not line.strip():
                    continue

                if line.startswith(">"):
                    has_header = True
                    header = line[1:].strip()

                    if not header:
                        result["structure_errors"].append(
                            f"Empty header on line {number}"
                        )
                    else:
                        record_id = header.split()[0]

                        if record_id in seen_ids:
                            result["structure_errors"].append(
                                f"Duplicate record ID '{record_id}'"
                            )

                        seen_ids.add(record_id)

                else:
                    if not has_header:
                        result["structure_errors"].append(
                            f"Sequence before header on line {number}"
                        )

                    if (
                        line != line.strip()
                        or any(character in line for character in (" ", "\t"))
                    ):
                        result["structure_errors"].append(
                            f"Whitespace in sequence line {number}"
                        )

        hashes = []

        with open(path, encoding="ascii") as handle:
            for record in SeqIO.parse(handle, "fasta"):
                sequence = str(record.seq)
                upper = sequence.upper()

                result["records"].append({
                    "header": record.description,
                    "length": len(sequence),
                })

                result["lowercase"] |= sequence != upper
                result["counts"].update(upper)

                hashes.append(
                    hashlib.sha256(upper.encode("ascii")).hexdigest()
                )

        if not result["records"]:
            result["structure_errors"].append(
                "No FASTA records parsed"
            )

        if len(result["records"]) != len(seen_ids):
            result["structure_errors"].append(
                f"Parsed {len(result['records'])} records but found "
                f"{len(seen_ids)} headers"
            )

        result["possible_protein"] = bool(
            result["counts"].keys() & PROTEIN_SPECIFIC
        )

        hashes.sort()

        if hashes:
            result["sequence_fingerprint"] = hashlib.sha256(
                "|".join(hashes).encode("ascii")
            ).hexdigest()

    except (OSError, UnicodeDecodeError, ValueError) as error:
        result["readable"] = False
        result["read_error"] = str(error)

    return result


def validate_genome(row, fasta):
    counts = fasta["counts"]
    records = fasta["records"]

    flags = []
    failures = []
    reasons = []

    total_length = sum(record["length"] for record in records)
    empty_records = [
        record for record in records
        if record["length"] == 0
    ]

    unexpected = {
        character: count
        for character, count in counts.items()
        if character not in DNA_IUPAC
    }

    ambiguous = {
        character: count
        for character, count in counts.items()
        if character in AMBIGUOUS
    }

    ambiguous_total = sum(ambiguous.values())
    ambiguous_percent = (
        100 * ambiguous_total / total_length
        if total_length else 0
    )

    if not fasta["readable"]:
        failures.append(
            "Unreadable file: " + fasta["read_error"]
        )

    if fasta["readable"] and fasta["structure_errors"]:
        failures.append(
            "FASTA structure: "
            + "; ".join(fasta["structure_errors"][:5])
        )

    structure_ok = (
        fasta["readable"]
        and not fasta["structure_errors"]
    )

    if empty_records:
        failures.append(
            f"{len(empty_records)} empty FASTA record(s)"
        )

    unexpected_detail = ", ".join(
        f"{character}={count}"
        for character, count in sorted(unexpected.items())
    )

    if unexpected:
        failures.append(
            "Characters outside the DNA IUPAC alphabet: "
            + unexpected_detail
        )

        if fasta["possible_protein"]:
            reasons.append(
                "Protein-specific characters were detected; "
                "the file may contain protein sequence or another "
                "non-nucleotide input."
            )
        else:
            reasons.append(
                "Characters outside the DNA nucleotide alphabet "
                "were detected."
            )

    if fasta["possible_protein"]:
        sequence_type = "POSSIBLE_PROTEIN_OR_NON_NUCLEOTIDE"
    elif unexpected:
        sequence_type = "INVALID_OR_UNKNOWN"
    elif fasta["readable"]:
        sequence_type = "NUCLEOTIDE"
    else:
        sequence_type = "UNKNOWN"

    if not records:
        failures.append("No usable sequence records.")
    elif total_length == 0:
        failures.append("All FASTA records are empty.")

    if ambiguous_total:
        flags.append(
            f"{ambiguous_total} ambiguous bases "
            f"({ambiguous_percent:.5f}%)"
        )
        reasons.append(
            "Ambiguous nucleotide bases are present; "
            "review before analysis."
        )

    species = clean_species(row.get("species", "UNKNOWN"))
    organism = str(row.get("organism", "")).strip()

    if organism and species != "UNKNOWN":
        identity = (
            "PASS"
            if organism.casefold().startswith(species.casefold())
            else "MISMATCH"
        )

        if identity == "MISMATCH":
            flags.append(
                f"Recorded organism '{organism}' does not match "
                f"the supplied species '{species}'."
            )
            reasons.append("Species metadata should be checked.")
    else:
        identity = "UNKNOWN"

    assembly = str(row.get("assembly_level", "")).strip()
    duplicate_of = row.get("duplicate_of", "")
    duplicate_status = "DUPLICATE" if duplicate_of else "UNIQUE"

    if duplicate_of:
        reasons.append(
            f"Duplicate of input {duplicate_of}; "
            "excluded to avoid double-counting."
        )

    if failures:
        status = "REJECTED"
        suitability = "NOT_SUITABLE"
    elif duplicate_of:
        status = "DUPLICATE"
        suitability = "DUPLICATE_INPUT"
    elif flags:
        status = "PENDING_REVIEW"
        suitability = "REVIEW"
    else:
        status = "ACCEPTED"
        suitability = "SUITABLE"

    acgt = sum(counts[base] for base in "ACGT")
    gc = (
        100 * (counts["G"] + counts["C"]) / acgt
        if acgt else ""
    )

    validation = {
        "input_id": row.get("input_id", ""),
        "species": species,
        "accession": row.get("accession", ""),
        "source_type": row.get("source_type", ""),
        "fasta_path": row.get("fasta_path", ""),
        "file_readable": "PASS" if fasta["readable"] else "FAIL",
        "fasta_structure": "PASS" if structure_ok else "FAIL",
        "record_count": len(records),
        "empty_records": "FAIL" if empty_records else "PASS",
        "sequence_type": sequence_type,
        "nucleotide_alphabet": (
            "PASS"
            if (
                fasta["readable"]
                and not unexpected
                and not fasta["structure_errors"]
            )
            else "FAIL"
        ),
        "ambiguous_bases": (
            f"{ambiguous_total} ({ambiguous_percent:.5f}%)"
        ),
        "total_length": total_length,
        "species_identity": identity,
        "assembly_level": assembly or "UNKNOWN",
        "assembly_level_check": "RECORDED" if assembly else "UNKNOWN",
        "unexpected_characters": unexpected_detail,
        "duplicate_status": duplicate_status,
        "rgi_suitability": suitability,
        "rgi_reasons": " | ".join(reasons),
        "flags": " | ".join(flags),
        "failures": " | ".join(failures),
        "status": status,
        "review_decision": "",
        "rgi_fasta_path": "",
        "card_batch": "",
    }

    statistics = {
        "input_id": row.get("input_id", ""),
        "species": species,
        "accession": row.get("accession", ""),
        "n_records": len(records),
        "plasmid_records_by_header": sum(
            "plasmid" in record["header"].casefold()
            for record in records
        ),
        "total_length": total_length,
        "gc_percent_of_acgt": (
            round(gc, 3) if gc != "" else ""
        ),
        "gc_denominator_acgt": acgt,
        "ambiguous_count": ambiguous_total,
        "ambiguous_percent": round(ambiguous_percent, 5),
        "ambiguous_detail": ";".join(
            f"{character}:{count}"
            for character, count in sorted(ambiguous.items())
        ),
    }

    return validation, statistics


def metadata_for_local_fasta(path, previous):
    old = find_previous_metadata(path, previous)

    species = (
        old.get("species", "")
        or infer_species_from_raw_folder(path)
    )

    accession = old.get("accession", "")

    if not accession:
        match = re.search(
            r"GCF_\d+\.\d+|GCA_\d+\.\d+",
            path.name,
            re.IGNORECASE,
        )
        accession = match.group(0) if match else ""

    source_type = old.get("source_type", "LOCAL")

    if source_type not in {"NCBI", "LOCAL"}:
        source_type = "LOCAL"

    return {
        "species": clean_species(species),
        "accession": accession,
        "source": old.get("source", "Local FASTA"),
        "source_type": source_type,
        "source_path": str(path.resolve()),
        "organism": old.get("organism", ""),
        "strain": old.get("strain", ""),
        "assembly_name": old.get("assembly_name", path.stem),
        "assembly_level": old.get("assembly_level", ""),
        "genome_size": old.get("genome_size", ""),
        "biosample": old.get("biosample", ""),
        "isolation_source": old.get("isolation_source", ""),
        "host": old.get("host", ""),
        "location": old.get("location", ""),
        "collection_date": old.get("collection_date", ""),
        "download_status": "EXISTING",
        "download_error": "",
        "fasta_path": str(path.resolve()),
    }


def calculate_duplicates(rows):
    seen_files = {}
    seen_sequences = {}

    for row in rows:
        path = resolve_path(row["fasta_path"])

        if not path.is_file():
            row.update({
                "file_sha256": "",
                "sequence_fingerprint": "",
                "duplicate_of": "",
            })
            continue

        try:
            file_hash = sha256_file(path)
            fasta = read_fasta(path)
            sequence_hash = fasta["sequence_fingerprint"]

            row["file_sha256"] = file_hash
            row["sequence_fingerprint"] = sequence_hash

            duplicate = seen_files.get(file_hash)

            if not duplicate and sequence_hash:
                duplicate = seen_sequences.get(sequence_hash)

            row["duplicate_of"] = duplicate or ""

            if not duplicate:
                seen_files[file_hash] = row["input_id"]

                if sequence_hash:
                    seen_sequences[sequence_hash] = row["input_id"]

        except OSError as error:
            print(f"WARNING: Could not process {path}: {error}")
            row.update({
                "file_sha256": "",
                "sequence_fingerprint": "",
                "duplicate_of": "",
            })