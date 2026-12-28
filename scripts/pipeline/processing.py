
"""Input preparation, review, RGI files, batches, and reports."""

from __future__ import annotations

import csv
import json
import shutil
import sys
from datetime import datetime
from pathlib import Path

from .config import (
    NCBI_COLLECTED,
    RGI_ACCEPTED,
    RGI_BATCHES,
    METADATA,
    PROCESSED,
    CATALOGUE,
    REVIEW_DECISIONS,
    RGI_ACCEPTED_MANIFEST,
    RGI_BATCH_MANIFEST,
    META_COLUMNS,
    VALIDATION_COLUMNS,
    STATISTICS_COLUMNS,
    GENOME_LIST_COLUMNS,
    CATALOGUE_EXTRA_COLUMNS,
    REVIEW_DECISION_COLUMNS,
)

from .helpers import (
    make_input_id,
    safe_filename_part,
    resolve_path,
    relative_or_absolute,
    species_folder_name,
    write_csv,
)

from .validation import (
    metadata_for_local_fasta,
    read_fasta,
    validate_genome,
)

from .ncbi import download_genome_fasta


def prepare_input_rows(paths, ncbi_rows, previous_metadata):
    rows = []
    number = 0
    known_accessions = set()

    for path in paths:
        number += 1

        row = metadata_for_local_fasta(path, previous_metadata)
        row["input_id"] = make_input_id(number, path.name)
        row["fasta_path"] = str(path.resolve())
        row["source_path"] = str(path.resolve())

        accession = str(row.get("accession", "")).strip()
        if accession:
            known_accessions.add(accession.casefold())

        rows.append(row)

    for ncbi_row in ncbi_rows:
        accession = str(ncbi_row.get("accession", "")).strip()

        if not accession:
            continue

        if accession.casefold() in known_accessions:
            continue

        number += 1
        row = dict(ncbi_row)

        filename = f"{safe_filename_part(accession)}_genomic.fna"
        destination = NCBI_COLLECTED / filename

        row["input_id"] = make_input_id(number, filename)
        row["fasta_path"] = str(destination.resolve())
        row["source_path"] = "NCBI RefSeq"

        if destination.is_file() and destination.stat().st_size > 0:
            row["download_status"] = "REUSED"
            row["download_error"] = ""
            print(f"Using existing NCBI FASTA: {accession}")

        else:
            print(f"Downloading NCBI genome: {accession}")

            try:
                download_genome_fasta(accession, destination)
                row["download_status"] = "DOWNLOADED"
                row["download_error"] = ""

            except Exception as error:
                row["download_status"] = "FAILED"
                row["download_error"] = str(error)
                print(f"DOWNLOAD FAILED ({accession}): {error}")

        known_accessions.add(accession.casefold())
        rows.append(row)

    return rows


def load_review_decisions():
    decisions = {}

    if not REVIEW_DECISIONS.is_file():
        return decisions

    try:
        with open(
            REVIEW_DECISIONS,
            newline="",
            encoding="utf-8-sig",
        ) as handle:
            for row in csv.DictReader(handle):
                fingerprint = row.get("sequence_fingerprint", "")
                decision = row.get("decision", "").upper()

                if fingerprint and decision in {"APPROVE", "DECLINE"}:
                    decisions[fingerprint] = row

    except (OSError, csv.Error) as error:
        print(f"WARNING: Could not load review decisions: {error}")

    return decisions


def save_review_decisions(decisions):
    write_csv(
        REVIEW_DECISIONS,
        REVIEW_DECISION_COLUMNS,
        list(decisions.values()),
    )


def review_flagged_inputs(rows, validation_rows):
    decisions = load_review_decisions()

    validation_by_id = {
        row["input_id"]: row
        for row in validation_rows
    }

    changed = False
    noninteractive_pending = False

    for row in rows:
        validation = validation_by_id[row["input_id"]]

        if validation["status"] != "PENDING_REVIEW":
            continue

        fingerprint = row.get("sequence_fingerprint", "")

        if not fingerprint:
            continue

        previous = decisions.get(fingerprint)

        if previous:
            decision = previous["decision"].upper()
            print(
                f"Previously reviewed: {row['input_id']} "
                f"({decision})"
            )

        else:
            print("\n" + "-" * 55)
            print("GENOME REQUIRING MANUAL REVIEW")
            print("-" * 55)
            print("Input:", row["input_id"])
            print("Species:", row.get("species", "UNKNOWN"))
            print("Organism:", row.get("organism", ""))
            print("Strain:", row.get("strain", ""))
            print("FASTA:", row["fasta_path"])
            print("Flags:", validation["flags"])
            print("Reasons:", validation["rgi_reasons"])

            if not sys.stdin.isatty():
                noninteractive_pending = True
                continue

            while True:
                answer = input(
                    "\nApprove [a], decline [d], or skip [s]: "
                ).strip().casefold()

                if answer in {"a", "approve"}:
                    decision = "APPROVE"
                    break

                if answer in {"d", "decline"}:
                    decision = "DECLINE"
                    break

                if answer in {"s", "skip", ""}:
                    decision = "PENDING"
                    break

                print("Enter a, d, or s.")

            if decision == "PENDING":
                continue

            decisions[fingerprint] = {
                "sequence_fingerprint": fingerprint,
                "decision": decision,
                "decision_date": datetime.now().isoformat(
                    timespec="seconds"
                ),
                "input_path": row["fasta_path"],
                "reason": validation["flags"],
            }

            changed = True

        if decision == "APPROVE":
            validation["status"] = "APPROVED"
            validation["rgi_suitability"] = "APPROVED_FOR_RGI"
            validation["review_decision"] = "APPROVED"
            row["review_decision"] = "APPROVED"

        elif decision == "DECLINE":
            validation["status"] = "DECLINED"
            validation["rgi_suitability"] = "EXCLUDED_BY_USER"
            validation["review_decision"] = "DECLINED"
            row["review_decision"] = "DECLINED"

    if changed:
        save_review_decisions(decisions)

    if noninteractive_pending:
        print(
            "\nSome genomes remain pending review because "
            "no interactive terminal was available."
        )


def clear_generated_fastas(directory, recursive=True):
    """Remove generated FASTA copies from a dedicated output directory."""
    directory = Path(directory)

    if not directory.exists():
        return

    pattern = "**/*.fna" if recursive else "*.fna"

    for path in directory.glob(pattern):
        if path.is_file():
            path.unlink()


def prepare_rgi_fasta(eligible):
    RGI_ACCEPTED.mkdir(parents=True, exist_ok=True)

    source_paths = {
        resolve_path(row["fasta_path"])
        for row in eligible
        if row.get("fasta_path")
    }

    for row in eligible:
        row["rgi_fasta_path"] = ""

    for old_file in RGI_ACCEPTED.rglob("*.fna"):
        if old_file.resolve() not in source_paths:
            old_file.unlink()

    copied = 0
    used_names = set()

    for row in eligible:
        source = resolve_path(row["fasta_path"])

        if not source.is_file() or source.stat().st_size == 0:
            print(f"WARNING: Missing input; not copied: {source}")
            continue

        try:
            source.relative_to(RGI_ACCEPTED.resolve())
            source_is_in_output = True
        except ValueError:
            source_is_in_output = False

        if source_is_in_output:
            row["rgi_fasta_path"] = relative_or_absolute(source)
            copied += 1
            used_names.add(str(source).casefold())
            continue

        folder = RGI_ACCEPTED / species_folder_name(
            row.get("species")
        )
        folder.mkdir(parents=True, exist_ok=True)

        species = safe_filename_part(row.get("species"))
        strain = safe_filename_part(
            row.get("strain")
            or row.get("assembly_name")
            or row["input_id"]
        )
        accession = safe_filename_part(
            row.get("accession") or row["input_id"]
        )

        base_name = f"{species}_{strain}_{accession}"
        destination = folder / f"{base_name}.fna"
        counter = 1

        while str(destination.resolve()).casefold() in used_names:
            destination = folder / f"{base_name}_{counter}.fna"
            counter += 1

        shutil.copy2(source, destination)

        used_names.add(str(destination.resolve()).casefold())
        row["rgi_fasta_path"] = relative_or_absolute(destination)
        copied += 1

    manifest_rows = [
        {
            "input_id": row.get("input_id", ""),
            "species": row.get("species", ""),
            "accession": row.get("accession", ""),
            "fasta_path": row.get("rgi_fasta_path", ""),
        }
        for row in eligible
        if row.get("rgi_fasta_path")
    ]

    write_csv(
        RGI_ACCEPTED_MANIFEST,
        ["input_id", "species", "accession", "fasta_path"],
        manifest_rows,
    )

    print(f"RGI FASTA files prepared: {copied}")

    return copied


def prepare_rgi_batches(eligible, batch_size):
    RGI_BATCHES.mkdir(parents=True, exist_ok=True)

    clear_generated_fastas(RGI_BATCHES)

    for folder in RGI_BATCHES.glob("batch_*"):
        if folder.is_dir():
            try:
                folder.rmdir()
            except OSError:
                pass

    batchable = [
        row for row in eligible
        if row.get("rgi_fasta_path")
        and resolve_path(row["rgi_fasta_path"]).is_file()
    ]

    manifest = []

    batch_count = (
        len(batchable) + batch_size - 1
    ) // batch_size

    for index in range(batch_count):
        folder = RGI_BATCHES / f"batch_{index + 1:02d}"
        folder.mkdir(parents=True, exist_ok=True)

        group = batchable[
            index * batch_size:(index + 1) * batch_size
        ]

        for row in group:
            source = resolve_path(row["rgi_fasta_path"])
            destination = folder / source.name

            shutil.copy2(source, destination)

            row["card_batch"] = folder.name

            manifest.append({
                "batch": folder.name,
                "input_id": row.get("input_id", ""),
                "species": row.get("species", ""),
                "organism": row.get("organism", ""),
                "strain": row.get("strain", ""),
                "accession": row.get("accession", ""),
                "source_type": row.get("source_type", ""),
                "fasta_file": relative_or_absolute(destination),
                "size_bytes": destination.stat().st_size,
            })

        print(f"{folder.name}: {len(group)} genome(s)")

    write_csv(
        RGI_BATCH_MANIFEST,
        [
            "batch", "input_id", "species", "organism",
            "strain", "accession", "source_type",
            "fasta_file", "size_bytes",
        ],
        manifest,
    )

    print(f"RGI upload batches prepared: {batch_count}")

    return batch_count


def create_reports(rows, batch_size):
    for folder in (
        METADATA,
        PROCESSED,
        CATALOGUE,
        NCBI_COLLECTED,
        RGI_ACCEPTED,
        RGI_BATCHES,
    ):
        folder.mkdir(parents=True, exist_ok=True)

    validation_rows = []
    statistics_rows = []

    print("\nVALIDATION RESULTS")
    print("------------------")

    for row in rows:
        fasta = read_fasta(resolve_path(row["fasta_path"]))
        validation, statistics = validate_genome(row, fasta)

        validation_rows.append(validation)
        statistics_rows.append(statistics)

        print(
            f"{row.get('input_id', ''):<35} "
            f"{row.get('species', 'UNKNOWN'):<25} "
            f"{validation['status']}"
        )

    review_flagged_inputs(rows, validation_rows)

    validation_by_id = {
        row["input_id"]: row
        for row in validation_rows
    }

    accepted_statuses = {"ACCEPTED", "APPROVED"}

    eligible = [
        row for row in rows
        if validation_by_id[row["input_id"]]["status"]
        in accepted_statuses
    ]

    pending = [
        row for row in rows
        if validation_by_id[row["input_id"]]["status"]
        == "PENDING_REVIEW"
    ]

    declined = [
        row for row in rows
        if validation_by_id[row["input_id"]]["status"]
        == "DECLINED"
    ]

    rejected = [
        row for row in rows
        if validation_by_id[row["input_id"]]["status"]
        == "REJECTED"
    ]

    duplicates = [
        row for row in rows
        if validation_by_id[row["input_id"]]["status"]
        == "DUPLICATE"
    ]

    prepare_rgi_fasta(eligible)
    batch_count = prepare_rgi_batches(eligible, batch_size)

    for validation in validation_rows:
        matching = next(
            (
                row for row in rows
                if row["input_id"] == validation["input_id"]
            ),
            None,
        )

        if matching:
            validation["rgi_fasta_path"] = matching.get(
                "rgi_fasta_path", ""
            )
            validation["card_batch"] = matching.get(
                "card_batch", ""
            )
            validation["review_decision"] = matching.get(
                "review_decision", ""
            )

    write_csv(
        METADATA / "validation_report.csv",
        VALIDATION_COLUMNS,
        validation_rows,
    )

    write_csv(
        METADATA / "genome_statistics.csv",
        STATISTICS_COLUMNS,
        statistics_rows,
    )

    write_csv(
        METADATA / "genome_metadata.csv",
        META_COLUMNS,
        rows,
    )

    rgi_ready = [
        row for row in eligible
        if row.get("rgi_fasta_path")
        and resolve_path(row["rgi_fasta_path"]).is_file()
    ]

    write_csv(
        PROCESSED / "rgi_ready_genomes.csv",
        GENOME_LIST_COLUMNS,
        [
            {
                **row,
                "rgi_suitability": (
                    "APPROVED_FOR_RGI"
                    if row.get("review_decision") == "APPROVED"
                    else "SUITABLE"
                ),
            }
            for row in rgi_ready
        ],
    )

    def write_genome_list(filename, selected, suitability):
        write_csv(
            PROCESSED / filename,
            GENOME_LIST_COLUMNS,
            [
                {
                    **row,
                    "rgi_suitability": suitability,
                }
                for row in selected
            ],
        )

    write_genome_list(
        "review_required_genomes.csv",
        pending,
        "REVIEW",
    )

    write_genome_list(
        "declined_genomes.csv",
        declined,
        "EXCLUDED_BY_USER",
    )

    write_genome_list(
        "rejected_genomes.csv",
        rejected,
        "NOT_SUITABLE",
    )

    write_csv(
        PROCESSED / "duplicate_genomes.csv",
        META_COLUMNS,
        duplicates,
    )

    catalogue = []

    for row in rows:
        validation = validation_by_id[row["input_id"]]
        item = dict(row)

        item.update({
            "fasta_filename": Path(row["fasta_path"]).name,
            "validation_status": validation["status"],
            "validation_flags": validation["flags"],
            "validation_failures": validation["failures"],
            "rgi_suitability": validation["rgi_suitability"],
            "rgi_reasons": validation["rgi_reasons"],
            "duplicate_status": validation["duplicate_status"],
            "review_decision": validation["review_decision"],
        })

        catalogue.append(item)

    write_csv(
        CATALOGUE / "genome_catalogue.csv",
        META_COLUMNS + CATALOGUE_EXTRA_COLUMNS,
        catalogue,
    )

    summary = {
        "total_inputs": len(rows),
        "accepted_or_approved": len(eligible),
        "rgi_ready_files": len(rgi_ready),
        "review_required": len(pending),
        "declined": len(declined),
        "rejected": len(rejected),
        "duplicates": len(duplicates),
        "rgi_batches": batch_count,
        "batch_size": batch_size,
        "minimum_length_threshold": None,
        "assembly_level_required": False,
        "created": datetime.now().isoformat(timespec="seconds"),
    }

    with open(
        METADATA / "pipeline_summary.json",
        "w",
        encoding="utf-8",
    ) as handle:
        json.dump(summary, handle, indent=4)

    print("\nPIPELINE SUMMARY")
    print("----------------")
    print(f"Total inputs:              {len(rows)}")
    print(f"Accepted or approved:      {len(eligible)}")
    print(f"RGI-ready FASTA files:     {len(rgi_ready)}")
    print(f"Pending review:            {len(pending)}")
    print(f"Declined:                  {len(declined)}")
    print(f"Rejected:                  {len(rejected)}")
    print(f"Duplicates:                {len(duplicates)}")
    print(f"RGI upload batches:        {batch_count}")

    print("\nReports: data/metadata/")
    print("Processed lists: data/processed/")
    print("Genome catalogue: data/genome_catalogue/")
    print("RGI FASTA files: data/rgi_accepted/")
    print("RGI upload batches: data/rgi_batches/")

    return summary