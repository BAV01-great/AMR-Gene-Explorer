
#!/usr/bin/env python3
"""AMR Gene Explorer pipeline entry point."""

from __future__ import annotations

import argparse
import sys

from pipeline.config import (
    DEFAULT_BATCH_SIZE,
    DEFAULT_PER_SPECIES,
    NCBI_COLLECTED,
    RGI_ACCEPTED,
    RGI_BATCHES,
    METADATA,
    PROCESSED,
    CATALOGUE,
)
from pipeline.helpers import load_previous_metadata
from pipeline.ncbi import NCBIRequestError, select_ncbi_genomes
from pipeline.processing import prepare_input_rows, create_reports
from pipeline.validation import discover_all_inputs, calculate_duplicates


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Collect, validate, catalogue, and prepare FASTA files "
            "for antimicrobial resistance gene analysis."
        )
    )

    parser.add_argument(
        "--input",
        action="append",
        default=[],
        help="Additional FASTA file or directory.",
    )

    parser.add_argument(
        "--batch-size",
        type=int,
        default=DEFAULT_BATCH_SIZE,
        help="Number of genomes per RGI upload batch.",
    )

    args = parser.parse_args()

    if args.batch_size < 1:
        parser.error("--batch-size must be at least 1.")

    try:
        print("\nAMR GENE EXPLORER")
        print("=================")

        for folder in (
            NCBI_COLLECTED,
            RGI_ACCEPTED,
            RGI_BATCHES,
            METADATA,
            PROCESSED,
            CATALOGUE,
        ):
            folder.mkdir(parents=True, exist_ok=True)

        previous_metadata = load_previous_metadata()

        print("\nDiscovering existing FASTA inputs...")
        local_paths = discover_all_inputs(args.input)
        print(f"Existing FASTA files: {len(local_paths)}")

        print("\nCollecting NCBI RefSeq genomes...")
        print(f"Target selection: {DEFAULT_PER_SPECIES} per species")

        ncbi_rows = select_ncbi_genomes(DEFAULT_PER_SPECIES)

        rows = prepare_input_rows(
            local_paths,
            ncbi_rows,
            previous_metadata,
        )

        if not rows:
            raise RuntimeError(
                "No FASTA inputs were available for processing."
            )

        print(f"\nTotal inputs: {len(rows)}")

        print("\nChecking for duplicate sequences...")
        calculate_duplicates(rows)

        print("\nValidating inputs...")
        create_reports(rows, args.batch_size)

        print("\nPipeline completed successfully.")
        return 0

    except (
        NCBIRequestError,
        FileNotFoundError,
        OSError,
        ValueError,
        RuntimeError,
    ) as error:
        print(f"\nERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())