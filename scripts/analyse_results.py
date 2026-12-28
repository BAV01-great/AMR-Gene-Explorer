
#!/usr/bin/env python3
"""Analyse CARD website RGI results at record, genome, strain and species level."""

from __future__ import annotations

import argparse
import csv
import logging
import re
import sys
from pathlib import Path
from typing import Iterable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]

DEFAULT_INPUT_DIR = ROOT / "results" / "RGI results"
DEFAULT_OUTPUT_DIR = ROOT / "results"

TABLE_DIRNAME = "tables"
FIGURE_DIRNAME = "figures"
LOG_FILENAME = "analysis.log"

REQUIRED_COLUMNS = [
    "ORF_ID",
    "Contig",
    "Start",
    "Stop",
    "Orientation",
    "Cut_Off",
    "Best_Hit_ARO",
    "ARO",
    "Model_type",
    "SNPs_in_Best_Hit_ARO",
    "Drug Class",
    "Resistance Mechanism",
    "AMR Gene Family",
]

NOT_EMPTY_COLUMNS = [
    "ORF_ID",
    "Cut_Off",
    "Best_Hit_ARO",
    "ARO",
    "Model_type",
]

KNOWN_COLUMNS = REQUIRED_COLUMNS + [
    "Pass_Bitscore",
    "Best_Hit_Bitscore",
    "Best_Identities",
    "Other_SNPs",
    "Predicted_DNA",
    "Predicted_Protein",
    "CARD_Protein_Sequence",
    "Percentage Length of Reference Sequence",
    "ID",
    "Model_ID",
    "Nudged",
    "Note",
    "Hit_Start",
    "Hit_End",
    "Antibiotic",
    "AST_Source",
]

# Add patterns here when extending the analysis to other organisms.
# A species is assigned automatically only when exactly one pattern matches.
SPECIES_PATTERNS = {
    "Escherichia coli": r"escherichia|e[ ._-]*coli",
    "Klebsiella pneumoniae": r"klebsiella|k[ ._-]*pneumoniae",
    "Pseudomonas aeruginosa": r"pseudomonas|aeruginosa",
    "Salmonella enterica": r"salmonella|s[ ._-]*enterica",
}

CATEGORIES = ["Perfect", "Strict", "Loose"]


def slugify(label: str) -> str:
    """Convert a label into a safe filename/column-name component."""
    return re.sub(r"[^A-Za-z0-9]+", "_", label).strip("_")


def normalise_column_name(value: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(value).lower())


def metadata_key(value: object) -> str:
    """Create a comparison key for FASTA names, folders and accessions."""
    return re.sub(
        r"[^a-z0-9]",
        "",
        str(value).strip().lower(),
    )


def setup_logging(log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.FileHandler(
                log_path,
                mode="w",
                encoding="utf-8",
            ),
            logging.StreamHandler(sys.stdout),
        ],
        force=True,
    )


def join_unique(values: Iterable[object]) -> str:
    cleaned = {
        str(value).strip()
        for value in values
        if pd.notna(value)
        and str(value).strip() not in {"", "nan", "None"}
    }

    return "; ".join(sorted(cleaned))


def find_species(text: str) -> str | None:
    """Identify a species from a result-folder name."""

    matches = [
        name
        for name, pattern in SPECIES_PATTERNS.items()
        if re.search(pattern, text, flags=re.I)
    ]

    return matches[0] if len(matches) == 1 else None


def find_column(
    frame: pd.DataFrame,
    possible_names: list[str],
) -> str | None:
    """Find a metadata column using alternative possible names."""

    normalised = {
        normalise_column_name(column): column
        for column in frame.columns
    }

    for name in possible_names:
        match = normalised.get(normalise_column_name(name))

        if match is not None:
            return match

    return None


def extract_accession(text: str) -> str:
    """Extract an NCBI assembly accession where one is present."""

    match = re.search(
        r"\bGC[AF]_\d+\.\d+\b",
        str(text),
        flags=re.I,
    )

    return match.group(0) if match else ""


def load_genome_metadata() -> dict[str, dict[str, str]]:
    """
    Load the genome catalogue and index its entries.

    The catalogue provides strain and assembly information.
    It does not determine which genomes have CARD results.
    """

    catalogue_path = (
        ROOT
        / "data"
        / "genome_catalogue"
        / "genome_catalogue.csv"
    )

    if not catalogue_path.is_file():
        logging.warning(
            "Genome catalogue not found at %s. "
            "Strain names will fall back to result-folder names.",
            catalogue_path,
        )
        return {}

    try:
        metadata = pd.read_csv(
            catalogue_path,
            dtype=str,
            keep_default_na=False,
        )

    except Exception as exc:
        logging.warning(
            "Could not read genome catalogue %s: %s",
            catalogue_path,
            exc,
        )
        return {}

    columns = {
        normalise_column_name(column): column
        for column in metadata.columns
    }

    def value(row: pd.Series, *names: str) -> str:
        for name in names:
            column = columns.get(normalise_column_name(name))

            if column is not None:
                item = str(row[column]).strip()

                if item and item.lower() not in {"nan", "none"}:
                    return item

        return ""

    lookup: dict[str, dict[str, str]] = {}

    for _, row in metadata.iterrows():
        fasta_path = value(row, "fasta_path", "FASTA path")
        fasta_filename = value(row, "fasta_filename", "FASTA filename")
        accession = value(row, "accession", "assembly accession")

        details = {
            "Accession": accession,
            "Strain": value(row, "strain", "strain name"),
            "Organism": (
                value(row, "organism", "organism name")
                or value(row, "species")
            ),
            "Assembly_name": value(
                row,
                "assembly_name",
                "assembly name",
            ),
            "Assembly_level": value(
                row,
                "assembly_level",
                "assembly level",
            ),
            "BioSample": value(row, "biosample", "BioSample"),
            "FASTA_filename": (
                fasta_filename or Path(fasta_path).name
            ),
            "FASTA_path": fasta_path,
        }

        candidate_keys = [
            fasta_filename,
            Path(fasta_filename).name if fasta_filename else "",
            Path(fasta_filename).stem if fasta_filename else "",
            Path(fasta_path).name if fasta_path else "",
            Path(fasta_path).stem if fasta_path else "",
            accession,
        ]

        for key in candidate_keys:
            normalised = metadata_key(key)

            if normalised:
                lookup[normalised] = details

    logging.info(
        "Loaded %d genome entries from the genome catalogue.",
        len(metadata),
    )

    logging.info(
        "Created %d metadata lookup keys.",
        len(lookup),
    )

    return lookup


def metadata_for_genome(
    genome: str,
    metadata_lookup: dict[str, dict[str, str]],
) -> dict[str, str]:
    """Find catalogue metadata for a CARD result folder."""

    details = metadata_lookup.get(metadata_key(genome), {})

    if not details:
        accession = extract_accession(genome)

        if accession:
            details = metadata_lookup.get(
                metadata_key(accession),
                {},
            )

    return details


def identify_genome_species(
    genome: str,
    metadata_lookup: dict[str, dict[str, str]],
) -> str | None:
    """
    Identify species from the result-folder name first.

    If the name is not recognised, use the organism recorded in
    the genome catalogue. No species is guessed when neither
    source provides a usable identification.
    """

    species = find_species(genome)

    if species:
        return species

    details = metadata_for_genome(
        genome,
        metadata_lookup,
    )

    organism = details.get("Organism", "").strip()

    if not organism:
        return None

    recognised = find_species(organism)

    if recognised:
        return recognised

    # Preserve a catalogue-provided organism label for organisms
    # outside the four originally configured study species.
    return organism


def read_result(
    path: Path,
    genome: str,
    species: str,
) -> tuple[pd.DataFrame, list[str]]:
    """Read and validate one CARD tab-separated result file."""

    with path.open(
        "r",
        encoding="utf-8-sig",
        newline="",
    ) as handle:
        header = next(csv.reader(handle, delimiter="\t"), None)

    if not header:
        raise ValueError("Result file is empty or has no header")

    cleaned_header = [
        str(column).strip()
        for column in header
    ]

    if len(cleaned_header) != len(set(cleaned_header)):
        raise ValueError("Duplicate column names detected")

    missing = [
        column
        for column in REQUIRED_COLUMNS
        if column not in cleaned_header
    ]

    if missing:
        raise ValueError(
            "Missing required columns: "
            + ", ".join(missing)
        )

    frame = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        encoding="utf-8-sig",
    )

    frame.columns = [
        str(column).strip()
        for column in frame.columns
    ]

    if len(frame.columns) != len(set(frame.columns)):
        raise ValueError("Duplicate column names detected")

    unexpected = [
        column
        for column in frame.columns
        if column not in KNOWN_COLUMNS
    ]

    for column in NOT_EMPTY_COLUMNS:
        if not frame.empty and (
            frame[column].astype(str).str.strip().eq("").any()
        ):
            raise ValueError(
                f"Required field '{column}' contains blank values"
            )

    if not frame.empty:
        invalid = sorted(
            set(frame["Cut_Off"].str.strip()) - set(CATEGORIES)
        )

        if invalid:
            raise ValueError(
                "Unrecognised Cut_Off values: "
                + ", ".join(invalid)
            )

    frame.insert(0, "Species", species)
    frame.insert(0, "Genome", genome)
    frame.insert(0, "Source_file", str(path))

    return frame, unexpected


def empty_records_frame() -> pd.DataFrame:
    """Return an empty records table with the expected columns."""

    return pd.DataFrame(
        columns=[
            "Source_file",
            "Genome",
            "Species",
            *REQUIRED_COLUMNS,
        ]
    )


def load_data(
    input_dir: Path,
    metadata_lookup: dict[str, dict[str, str]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Discover and load CARD result folders.

    One valid .txt file is expected per genome folder.
    A valid header-only file represents a successful analysis
    with zero detected records and remains in the genome denominator.
    """

    if not input_dir.is_dir():
        raise FileNotFoundError(
            f"Input directory not found: {input_dir}"
        )

    folders = sorted(
        path
        for path in input_dir.iterdir()
        if path.is_dir()
    )

    if not folders:
        raise ValueError(
            f"No genome result subfolders found in {input_dir}"
        )

    records = []
    genome_rows = []

    skipped = 0
    zero_detection_genomes = 0

    for folder in folders:
        txt_files = sorted(folder.glob("*.txt"))

        if not txt_files:
            logging.warning(
                "Skipping %s: no .txt result file.",
                folder.name,
            )
            skipped += 1
            continue

        if len(txt_files) != 1:
            logging.warning(
                "Skipping %s: expected exactly one .txt file, "
                "found %d.",
                folder.name,
                len(txt_files),
            )
            skipped += 1
            continue

        species = identify_genome_species(
            folder.name,
            metadata_lookup,
        )

        if species is None:
            logging.warning(
                "Skipping %s: species could not be identified "
                "from the folder name or genome catalogue.",
                folder.name,
            )
            skipped += 1
            continue

        try:
            frame, unexpected = read_result(
                txt_files[0],
                folder.name,
                species,
            )

            records.append(frame)

            genome_rows.append({
                "Genome": folder.name,
                "Species": species,
                "Source_file": str(txt_files[0]),
                "Original_records": len(frame),
                "Analysis_status": (
                    "ZERO_DETECTIONS"
                    if frame.empty
                    else "DETECTIONS_FOUND"
                ),
            })

            if frame.empty:
                zero_detection_genomes += 1

                logging.info(
                    "Loaded %s (%s): valid CARD result with "
                    "zero detection records.",
                    folder.name,
                    species,
                )
            else:
                logging.info(
                    "Loaded %s (%s): %d records.",
                    folder.name,
                    species,
                    len(frame),
                )

            if unexpected:
                logging.warning(
                    "%s contains additional columns retained "
                    "in all_records.csv: %s",
                    folder.name,
                    ", ".join(unexpected),
                )

        except Exception as exc:
            logging.error(
                "Skipping %s: %s",
                folder.name,
                exc,
            )
            skipped += 1

    if not genome_rows:
        raise ValueError(
            "No valid CARD genome result files were loaded."
        )

    genome_table = pd.DataFrame(genome_rows)

    nonempty_records = [
        frame
        for frame in records
        if not frame.empty
    ]

    if nonempty_records:
        data = pd.concat(
            nonempty_records,
            ignore_index=True,
            sort=False,
        )
    else:
        data = empty_records_frame()

    logging.info(
        "Valid CARD result folders: %d",
        len(genome_table),
    )

    logging.info(
        "Skipped result folders: %d",
        skipped,
    )

    logging.info(
        "Genomes with zero detection records: %d",
        zero_detection_genomes,
    )

    logging.info(
        "Total RGI detection records: %d",
        len(data),
    )

    present = set(genome_table["Species"])
    absent = set(SPECIES_PATTERNS) - present

    if absent:
        logging.warning(
            "Configured study species not represented in this "
            "analysis: %s",
            "; ".join(sorted(absent)),
        )

    return data, genome_table


def category_label(values: Iterable[object]) -> str:
    found = {
        str(value).strip()
        for value in values
        if pd.notna(value) and str(value).strip()
    }

    return "+".join(
        category
        for category in CATEGORIES
        if category in found
    )


def genome_level(records: pd.DataFrame) -> pd.DataFrame:
    """Create one row for each genome–ARO detection."""

    columns = [
        "Genome",
        "Species",
        "ARO",
        "ARO_name",
        "Detection_categories",
        "Record_count",
        "ORF_IDs",
        "Model_types",
        "Drug_Classes",
        "Resistance_Mechanisms",
        "AMR_Gene_Families",
    ]

    if records.empty:
        return pd.DataFrame(columns=columns)

    return (
        records.groupby(
            ["Genome", "Species", "ARO"],
            dropna=False,
        )
        .agg(
            ARO_name=("Best_Hit_ARO", join_unique),
            Detection_categories=("Cut_Off", category_label),
            Record_count=("ARO", "size"),
            ORF_IDs=("ORF_ID", join_unique),
            Model_types=("Model_type", join_unique),
            Drug_Classes=("Drug Class", join_unique),
            Resistance_Mechanisms=(
                "Resistance Mechanism",
                join_unique,
            ),
            AMR_Gene_Families=("AMR Gene Family", join_unique),
        )
        .reset_index()
    )


def annotation_summary(
    records: pd.DataFrame,
    column: str,
    genomes: pd.DataFrame,
) -> pd.DataFrame:
    """Summarise drug classes or resistance mechanisms."""

    denominators = (
        genomes.groupby("Species")["Genome"]
        .nunique()
        .to_dict()
    )

    base_columns = [
        "Annotation",
        "Genomes",
        "Prevalence_percent",
        "Species_detected",
    ]

    for species in denominators:
        safe = slugify(species)
        base_columns.extend([
            f"{safe}_genomes",
            f"{safe}_prevalence_percent",
        ])

    rows = []

    if not records.empty:
        for _, row in records[
            ["Genome", "Species", column]
        ].iterrows():
            value = str(row[column]).strip()

            if not value:
                continue

            for item in re.split(r"\s*;\s*", value):
                item = item.strip()

                if item:
                    rows.append({
                        "Genome": row["Genome"],
                        "Species": row["Species"],
                        "Annotation": item,
                    })

    if not rows:
        return pd.DataFrame(columns=base_columns)

    annotation_data = pd.DataFrame(rows).drop_duplicates(
        ["Genome", "Annotation"]
    )

    output = (
        annotation_data.groupby("Annotation")["Genome"]
        .nunique()
        .rename("Genomes")
        .reset_index()
    )

    total_genomes = genomes["Genome"].nunique()

    output["Prevalence_percent"] = (
        output["Genomes"] / total_genomes * 100
    ).round(1)

    species_rows = (
        annotation_data.groupby("Annotation")["Species"]
        .agg(lambda values: "; ".join(sorted(set(values))))
        .rename("Species_detected")
    )

    output = output.merge(
        species_rows,
        on="Annotation",
        how="left",
    )

    for species, denominator in denominators.items():
        counts = (
            annotation_data[
                annotation_data["Species"] == species
            ]
            .groupby("Annotation")["Genome"]
            .nunique()
        )

        safe = slugify(species)

        output[f"{safe}_genomes"] = (
            output["Annotation"]
            .map(counts)
            .fillna(0)
            .astype(int)
        )

        output[f"{safe}_prevalence_percent"] = (
            output[f"{safe}_genomes"] / denominator * 100
        ).round(1)

    return output.sort_values(
        ["Genomes", "Annotation"],
        ascending=[False, True],
    ).reset_index(drop=True)


def build_strain_catalogue(
    records: pd.DataFrame,
    detections: pd.DataFrame,
    genomes: pd.DataFrame,
    metadata_lookup: dict[str, dict[str, str]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build the strain-level detection catalogue and genome summary."""

    metadata_rows = []

    for genome_row in genomes.itertuples(index=False):
        details = metadata_for_genome(
            genome_row.Genome,
            metadata_lookup,
        )

        metadata_rows.append({
            "Genome": genome_row.Genome,
            "Organism": (
                details.get("Organism", "")
                or genome_row.Species
            ),
            "Strain": (
                details.get("Strain", "")
                or genome_row.Genome
            ),
            "Accession": (
                details.get("Accession", "")
                or extract_accession(genome_row.Genome)
            ),
            "Assembly_name": details.get("Assembly_name", ""),
            "Assembly_level": details.get("Assembly_level", ""),
            "BioSample": details.get("BioSample", ""),
            "FASTA_filename": details.get("FASTA_filename", ""),
            "FASTA_path": details.get("FASTA_path", ""),
        })

    metadata_frame = pd.DataFrame(metadata_rows)

    catalogue = detections.merge(
        metadata_frame,
        on="Genome",
        how="left",
    )

    catalogue_columns = [
        "Organism",
        "Species",
        "Strain",
        "Accession",
        "Assembly_name",
        "Assembly_level",
        "BioSample",
        "FASTA_filename",
        "FASTA_path",
        "Genome",
        "ARO",
        "ARO_name",
        "Drug_Classes",
        "Resistance_Mechanisms",
        "AMR_Gene_Families",
        "Detection_categories",
        "Record_count",
        "ORF_IDs",
        "Model_types",
    ]

    catalogue = catalogue.reindex(
        columns=catalogue_columns
    )

    catalogue = catalogue.sort_values(
        ["Species", "Strain", "ARO"],
        na_position="last",
    ).reset_index(drop=True)

    if records.empty:
        unique_orfs = pd.Series(
            dtype=int,
            name="Unique_ORFs",
        )
        unique_orf_aro = pd.Series(
            dtype=int,
            name="Unique_ORF_ARO_Hits",
        )
        original_records = pd.Series(
            dtype=int,
            name="Original_RGI_Records",
        )
    else:
        unique_orfs = (
            records.drop_duplicates(["Genome", "ORF_ID"])
            .groupby("Genome")["ORF_ID"]
            .nunique()
            .rename("Unique_ORFs")
        )

        unique_orf_aro = (
            records.drop_duplicates(
                ["Genome", "ORF_ID", "ARO"]
            )
            .groupby("Genome")
            .size()
            .rename("Unique_ORF_ARO_Hits")
        )

        original_records = (
            records.groupby("Genome")
            .size()
            .rename("Original_RGI_Records")
        )

    if detections.empty:
        unique_aros = pd.Series(
            dtype=int,
            name="Unique_AROs",
        )
    else:
        unique_aros = (
            detections.groupby("Genome")["ARO"]
            .nunique()
            .rename("Unique_AROs")
        )

    summary = genomes[["Genome", "Species"]].merge(
        metadata_frame,
        on="Genome",
        how="left",
    )

    for series in [
        original_records,
        unique_orfs,
        unique_orf_aro,
        unique_aros,
    ]:
        summary = summary.merge(
            series,
            on="Genome",
            how="left",
        )

    count_columns = [
        "Original_RGI_Records",
        "Unique_ORFs",
        "Unique_ORF_ARO_Hits",
        "Unique_AROs",
    ]

    summary[count_columns] = (
        summary[count_columns]
        .fillna(0)
        .astype(int)
    )

    def count_annotations(column: str) -> pd.Series:
        if catalogue.empty:
            return pd.Series(dtype=int)

        return (
            catalogue.groupby("Genome")[column]
            .apply(
                lambda values: len({
                    item.strip()
                    for value in values
                    for item in str(value).split(";")
                    if item.strip()
                })
            )
        )

    drug_counts = count_annotations(
        "Drug_Classes"
    ).rename("Distinct_Drug_Class_Annotations")

    mechanism_counts = count_annotations(
        "Resistance_Mechanisms"
    ).rename("Distinct_Resistance_Mechanism_Annotations")

    summary = summary.merge(
        drug_counts,
        on="Genome",
        how="left",
    )

    summary = summary.merge(
        mechanism_counts,
        on="Genome",
        how="left",
    )

    annotation_count_columns = [
        "Distinct_Drug_Class_Annotations",
        "Distinct_Resistance_Mechanism_Annotations",
    ]

    summary[annotation_count_columns] = (
        summary[annotation_count_columns]
        .fillna(0)
        .astype(int)
    )

    summary = summary.sort_values(
        ["Species", "Strain"],
        na_position="last",
    ).reset_index(drop=True)

    return catalogue, summary


def summaries(
    records: pd.DataFrame,
    detections: pd.DataFrame,
    genomes: pd.DataFrame,
):
    """Generate genome, species, presence and prevalence summaries."""

    genome_summary = genomes[
        [
            "Genome",
            "Species",
            "Original_records",
            "Analysis_status",
        ]
    ].copy()

    genome_summary["Original_records"] = pd.to_numeric(
        genome_summary["Original_records"]
    )

    if records.empty:
        per_genome = pd.DataFrame(
            columns=[
                "Genome",
                "Unique_ORFs",
                "Unique_ORF_ARO_Hits",
            ]
        )
    else:
        unique_orfs = (
            records.drop_duplicates(["Genome", "ORF_ID"])
            .groupby("Genome")["ORF_ID"]
            .nunique()
            .rename("Unique_ORFs")
        )

        unique_orf_aro = (
            records.drop_duplicates(
                ["Genome", "ORF_ID", "ARO"]
            )
            .groupby("Genome")
            .size()
            .rename("Unique_ORF_ARO_Hits")
        )

        per_genome = pd.concat(
            [unique_orfs, unique_orf_aro],
            axis=1,
        ).reset_index()

    if detections.empty:
        unique_aro = pd.DataFrame(
            columns=["Genome", "Unique_ARO"]
        )
    else:
        unique_aro = (
            detections.groupby("Genome")["ARO"]
            .nunique()
            .rename("Unique_ARO")
            .reset_index()
        )

    genome_summary = genome_summary.merge(
        per_genome,
        on="Genome",
        how="left",
    )

    genome_summary = genome_summary.merge(
        unique_aro,
        on="Genome",
        how="left",
    )

    count_columns = [
        "Unique_ORFs",
        "Unique_ORF_ARO_Hits",
        "Unique_ARO",
    ]

    genome_summary[count_columns] = (
        genome_summary[count_columns]
        .fillna(0)
        .astype(int)
    )

    if records.empty:
        cutoff = pd.DataFrame(
            index=pd.Index([], name="Genome")
        )
    else:
        cutoff = (
            records.groupby(["Genome", "Cut_Off"])
            .size()
            .unstack(fill_value=0)
        )

    for category in CATEGORIES:
        if category in cutoff.columns:
            series = cutoff[category]
        else:
            series = pd.Series(dtype=int)

        genome_summary[f"{category}_records"] = (
            genome_summary["Genome"]
            .map(series)
            .fillna(0)
            .astype(int)
        )

    if detections.empty:
        matrix = pd.DataFrame(
            index=pd.Index([], name="ARO"),
            columns=genomes["Genome"].tolist(),
        )
    else:
        matrix = (
            pd.crosstab(
                detections["ARO"],
                detections["Genome"],
            )
            .clip(upper=1)
            .reindex(
                columns=genomes["Genome"].tolist(),
                fill_value=0,
            )
        )

    matrix = matrix.astype(int)
    matrix.index.name = "ARO"

    species_order = list(
        dict.fromkeys(genomes["Species"].tolist())
    )

    if detections.empty:
        aro_names = {}
    else:
        aro_names = (
            detections.groupby("ARO")["ARO_name"]
            .agg(join_unique)
            .to_dict()
        )

    prevalence_rows = []

    for aro in matrix.index:
        detected = [
            species
            for species in species_order
            if detections.loc[
                (detections["ARO"] == aro)
                & (detections["Species"] == species),
                "Genome",
            ].nunique() > 0
        ]

        row = {
            "ARO": aro,
            "ARO_name": aro_names.get(aro, ""),
            "Genomes": int(matrix.loc[aro].sum()),
            "Prevalence_percent": round(
                float(matrix.loc[aro].mean() * 100),
                1,
            ),
            "Species_detected": "; ".join(detected),
            "Species_count": len(detected),
        }

        for species in species_order:
            subset = genomes.loc[
                genomes["Species"] == species,
                "Genome",
            ]

            count = int(
                matrix.loc[
                    aro,
                    matrix.columns.intersection(subset),
                ].sum()
            )

            key = slugify(species)

            row[f"{key}_genomes_n"] = count

            row[f"{key}_prevalence_percent"] = (
                round(count / len(subset) * 100, 1)
                if len(subset)
                else 0.0
            )

        prevalence_rows.append(row)

    prevalence_columns = [
        "ARO",
        "ARO_name",
        "Genomes",
        "Prevalence_percent",
        "Species_detected",
        "Species_count",
    ]

    for species in species_order:
        key = slugify(species)
        prevalence_columns.extend([
            f"{key}_genomes_n",
            f"{key}_prevalence_percent",
        ])

    prevalence = pd.DataFrame(
        prevalence_rows,
        columns=prevalence_columns,
    )

    if not prevalence.empty:
        prevalence = prevalence.sort_values(
            ["Genomes", "ARO"],
            ascending=[False, True],
        ).reset_index(drop=True)

    # Begin with every represented species so that species whose
    # genomes have zero detections remain in the species summary.
    species_summary = (
        genomes.groupby("Species")
        .agg(
            Genomes=("Genome", "nunique"),
        )
        .reset_index()
    )

    if detections.empty:
        detection_summary = pd.DataFrame(
            columns=[
                "Species",
                "Unique_genome_ARO_detections",
            ]
        )
    else:
        detection_summary = (
            detections.groupby("Species")
            .agg(
                Unique_genome_ARO_detections=("ARO", "size"),
            )
            .reset_index()
        )

    if records.empty:
        species_records = pd.DataFrame(
            columns=[
                "Species",
                "Original_records",
                "Unique_ORFs",
                "Unique_ORF_ARO_Hits",
            ]
        )
    else:
        # Count ORFs within each genome first. Summing these counts
        # prevents identical ORF identifiers in different genomes
        # from being treated as the same ORF.
        per_genome_species = (
            records.drop_duplicates(["Genome", "ORF_ID"])
            .groupby(["Species", "Genome"])["ORF_ID"]
            .nunique()
            .rename("Unique_ORFs")
            .reset_index()
        )

        species_orfs = (
            per_genome_species.groupby("Species")["Unique_ORFs"]
            .sum()
        )

        species_record_counts = (
            records.groupby("Species")
            .size()
            .rename("Original_records")
        )

        species_hit_counts = (
            records.drop_duplicates(
                ["Species", "Genome", "ORF_ID", "ARO"]
            )
            .groupby("Species")
            .size()
            .rename("Unique_ORF_ARO_Hits")
        )

        species_records = pd.concat(
            [
                species_record_counts,
                species_orfs,
                species_hit_counts,
            ],
            axis=1,
        ).reset_index()

    species_summary = species_summary.merge(
        detection_summary,
        on="Species",
        how="left",
    )

    species_summary = species_summary.merge(
        species_records,
        on="Species",
        how="left",
    )

    species_count_columns = [
        "Unique_genome_ARO_detections",
        "Original_records",
        "Unique_ORFs",
        "Unique_ORF_ARO_Hits",
    ]

    species_summary[species_count_columns] = (
        species_summary[species_count_columns]
        .fillna(0)
        .astype(int)
    )

    return (
        genome_summary,
        matrix,
        prevalence,
        species_summary,
    )


def save_figure(path: Path) -> None:
    plt.tight_layout()
    plt.savefig(
        path,
        dpi=220,
        bbox_inches="tight",
    )
    plt.close()

    logging.info("Saved figure: %s", path)


def aro_label(
    prevalence: pd.DataFrame,
    aro: object,
    limit: int,
) -> str:
    if prevalence.empty:
        return str(aro)

    match = prevalence.loc[
        prevalence["ARO"].astype(str) == str(aro),
        "ARO_name",
    ]

    name = match.iloc[0] if not match.empty else ""

    return f"{aro} | {str(name)[:limit]}"


def figures(
    genome_summary: pd.DataFrame,
    species_summary: pd.DataFrame,
    matrix: pd.DataFrame,
    prevalence: pd.DataFrame,
    figure_dir: Path,
    top_n: int = 20,
) -> None:
    """Generate genome- and species-level analysis figures."""

    figure_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    ordered = genome_summary.sort_values(
        ["Species", "Genome"]
    )

    # Figure 1: unique AROs per genome.
    plt.figure(
        figsize=(max(10, len(ordered) * 0.55), 5)
    )

    plt.bar(
        ordered["Genome"],
        ordered["Unique_ARO"],
        color="#4472C4",
    )

    plt.ylabel("Number of unique AROs detected")
    plt.xlabel("Genome")
    plt.xticks(
        rotation=75,
        ha="right",
        fontsize=8,
    )
    plt.title("Unique CARD AROs detected per genome")

    save_figure(
        figure_dir / "01_unique_aros_per_genome.png"
    )

    # Figure 2: RGI match categories per genome.
    category_cols = [
        f"{category}_records"
        for category in CATEGORIES
    ]

    ordered.set_index("Genome")[category_cols].plot(
        kind="bar",
        stacked=True,
        figsize=(max(10, len(ordered) * 0.55), 5),
    )

    plt.ylabel("RGI records")
    plt.xlabel("Genome")
    plt.title("RGI match categories per genome")
    plt.xticks(
        rotation=75,
        ha="right",
        fontsize=8,
    )

    plt.legend(
        [
            column.replace("_records", "")
            for column in category_cols
        ],
        title="RGI category",
    )

    save_figure(
        figure_dir / "02_rgi_match_categories_per_genome.png"
    )

    # Figure 3: genome-level detections by species.
    plt.figure(figsize=(9, 5))

    plt.bar(
        species_summary["Species"],
        species_summary["Unique_genome_ARO_detections"],
        color="#70AD47",
    )

    plt.ylabel("Genome–ARO detections")
    plt.xlabel("Species")
    plt.title("Genome-level ARO detections by species")
    plt.xticks(
        rotation=25,
        ha="right",
    )

    save_figure(
        figure_dir / "03_aro_detections_by_species.png"
    )

    # ARO-specific figures require at least one detection.
    if prevalence.empty or matrix.empty:
        logging.warning(
            "No ARO detections are available. "
            "ARO-specific figures 04, 05 and 06 were not generated."
        )
        return

    selected = (
        prevalence.head(top_n)["ARO"]
        .astype(str)
        .tolist()
    )

    heat = matrix.loc[
        matrix.index.astype(str).isin(selected)
    ]

    # Figure 4: ARO presence/absence heatmap.
    if not heat.empty:
        plt.figure(
            figsize=(
                max(10, len(heat.columns) * 0.55),
                max(6, len(heat) * 0.28),
            )
        )

        plt.imshow(
            heat.values,
            aspect="auto",
            interpolation="nearest",
            cmap="Blues",
            vmin=0,
            vmax=1,
        )

        plt.colorbar(
            label="Detection (0 = not detected, 1 = detected)"
        )

        plt.yticks(
            range(len(heat.index)),
            [
                aro_label(prevalence, aro, 45)
                for aro in heat.index
            ],
            fontsize=7,
        )

        plt.xticks(
            range(len(heat.columns)),
            heat.columns,
            rotation=75,
            ha="right",
            fontsize=7,
        )

        plt.title(
            f"Presence/absence heatmap: top {len(heat)} "
            "AROs by genome prevalence"
        )

        save_figure(
            figure_dir
            / "04_aro_presence_heatmap_top_prevalence.png"
        )

    # Figure 5: most frequently detected AROs.
    top = prevalence.head(top_n).sort_values("Genomes")

    plt.figure(
        figsize=(10, max(5, len(top) * 0.32))
    )

    labels = [
        f"{row.ARO} | {str(row.ARO_name)[:48]}"
        for row in top.itertuples()
    ]

    plt.barh(
        labels,
        top["Genomes"],
        color="#ED7D31",
    )

    plt.xlabel("Number of genomes with detection")
    plt.title(
        f"Top {len(top)} AROs by genome prevalence"
    )

    save_figure(
        figure_dir / "05_top_aro_determinants.png"
    )

    # Figure 6: prevalence within each represented species.
    species_cols = [
        column
        for column in prevalence.columns
        if column.endswith("_prevalence_percent")
    ]

    if species_cols and not top.empty:
        comp = (
            prevalence.head(top_n)
            .set_index("ARO")[species_cols]
        )

        comp.index = [
            aro_label(prevalence, aro, 35)
            for aro in comp.index
        ]

        plt.figure(
            figsize=(11, max(5, len(comp) * 0.32))
        )

        plt.imshow(
            comp.values,
            aspect="auto",
            interpolation="nearest",
            cmap="YlGnBu",
            vmin=0,
            vmax=100,
        )

        plt.colorbar(
            label="Within-species prevalence (%)"
        )

        plt.yticks(
            range(len(comp.index)),
            comp.index,
            fontsize=7,
        )

        plt.xticks(
            range(len(species_cols)),
            [
                column.replace(
                    "_prevalence_percent",
                    "",
                ).replace("_", " ")
                for column in species_cols
            ],
            rotation=25,
            ha="right",
            fontsize=8,
        )

        plt.title(
            "Species-level prevalence of the most "
            "frequently detected AROs"
        )

        save_figure(
            figure_dir
            / "06_top_aro_species_prevalence_heatmap.png"
        )


def build_cross_species_tables(
    prevalence: pd.DataFrame,
    genomes: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    Build common-ARO, cross-species prevalence and ranking tables.

    Common AROs are defined relative to the species represented
    in the successfully loaded CARD result dataset.
    """

    expected_species = sorted(
        genomes["Species"].unique()
    )

    if prevalence.empty:
        common = prevalence.copy()
    else:
        common = prevalence[
            prevalence["Species_count"] == len(expected_species)
        ].copy()

    common.insert(
        0,
        "Species_represented",
        len(expected_species),
    )

    common.insert(
        0,
        "Species_in_dataset",
        len(expected_species),
    )

    species_counts = (
        genomes.groupby("Species")["Genome"]
        .nunique()
        .to_dict()
    )

    long_rows = []

    for _, row in prevalence.iterrows():
        for species in expected_species:
            long_rows.append({
                "ARO": row["ARO"],
                "ARO_name": row["ARO_name"],
                "Species": species,
                "Genomes_with_detection": row.get(
                    f"{slugify(species)}_genomes_n",
                    0,
                ),
                "Species_genome_count": int(
                    species_counts.get(species, 0)
                ),
                "Within_species_prevalence_percent": row.get(
                    f"{slugify(species)}_prevalence_percent",
                    0,
                ),
            })

    cross_species_columns = [
        "ARO",
        "ARO_name",
        "Species",
        "Genomes_with_detection",
        "Species_genome_count",
        "Within_species_prevalence_percent",
    ]

    cross_species = pd.DataFrame(
        long_rows,
        columns=cross_species_columns,
    )

    if not cross_species.empty:
        cross_species = cross_species.sort_values(
            [
                "Species",
                "Within_species_prevalence_percent",
                "ARO",
            ],
            ascending=[True, False, True],
        ).reset_index(drop=True)

        top_by_species = cross_species.copy()

        top_by_species["Rank_within_species"] = (
            top_by_species.groupby("Species")[
                "Within_species_prevalence_percent"
            ]
            .rank(
                method="min",
                ascending=False,
            )
            .astype(int)
        )

    else:
        top_by_species = cross_species.copy()
        top_by_species["Rank_within_species"] = pd.Series(
            dtype=int
        )

    return common, cross_species, top_by_species


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Analyse CARD website RGI results for any number "
            "of genome result folders."
        )
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT_DIR,
        help=(
            "Folder containing one subfolder per genome, "
            "each with one CARD RGI .txt result file."
        ),
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Results directory for tables, figures and analysis log.",
    )

    parser.add_argument(
        "--top-n",
        type=int,
        default=20,
        help=(
            "Number of most prevalent AROs shown in selected "
            "figures (default: 20)."
        ),
    )

    args = parser.parse_args()

    if args.top_n < 1:
        parser.error("--top-n must be at least 1")

    input_dir = args.input.resolve()
    output_dir = args.output.resolve()

    table_dir = output_dir / TABLE_DIRNAME
    figure_dir = output_dir / FIGURE_DIRNAME
    log_path = output_dir / LOG_FILENAME

    table_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    setup_logging(log_path)

    try:
        logging.info("Starting CARD result analysis.")
        logging.info("Input directory: %s", input_dir)
        logging.info("Output directory: %s", output_dir)

        metadata_lookup = load_genome_metadata()

        records, genomes = load_data(
            input_dir,
            metadata_lookup,
        )

        detections = genome_level(records)

        (
            genome_summary,
            matrix,
            prevalence,
            species_summary,
        ) = summaries(
            records,
            detections,
            genomes,
        )

        drug_summary = annotation_summary(
            records,
            "Drug Class",
            genomes,
        ).rename(
            columns={"Annotation": "Drug_Class"}
        )

        mechanism_summary = annotation_summary(
            records,
            "Resistance Mechanism",
            genomes,
        ).rename(
            columns={
                "Annotation": "Resistance_Mechanism"
            }
        )

        if records.empty:
            non_homolog = records.copy()
        else:
            non_homolog = records[
                ~records["Model_type"].str.contains(
                    "protein homolog",
                    case=False,
                    na=False,
                )
            ].copy()

        (
            common,
            cross_species,
            top_by_species,
        ) = build_cross_species_tables(
            prevalence,
            genomes,
        )

        strain_catalogue, strain_summary = build_strain_catalogue(
            records,
            detections,
            genomes,
            metadata_lookup,
        )

        outputs = {
            "all_records.csv": records,
            "genome_aro_detections.csv": detections,
            "genome_summary.csv": genome_summary,
            "species_summary.csv": species_summary,
            "aro_presence_matrix.csv": (
                matrix.rename_axis("ARO").reset_index()
            ),
            "aro_prevalence.csv": prevalence,
            "drug_class_summary.csv": drug_summary,
            "mechanism_summary.csv": mechanism_summary,
            "non_homolog_model_records.csv": non_homolog,
            "cross_species_common_aros.csv": common,
            "cross_species_prevalence.csv": cross_species,
            "top_aro_by_species.csv": top_by_species,
            "strain_amr_catalogue.csv": strain_catalogue,
            "strain_amr_summary.csv": strain_summary,
        }

        for filename, frame in outputs.items():
            output_path = table_dir / filename

            frame.to_csv(
                output_path,
                index=False,
            )

            logging.info(
                "Saved table: %s (%d rows)",
                output_path,
                len(frame),
            )

        figures(
            genome_summary,
            species_summary,
            matrix,
            prevalence,
            figure_dir,
            args.top_n,
        )

        species_count = genomes["Species"].nunique()
        zero_detection_count = int(
            (genomes["Original_records"] == 0).sum()
        )

        logging.info(
            "Analysis completed successfully."
        )

        logging.info(
            "Summary: %d genomes, %d species, %d records, "
            "%d unique AROs and %d genome–ARO detections.",
            len(genomes),
            species_count,
            len(records),
            len(prevalence),
            len(detections),
        )

        print(
            "\nANALYSIS COMPLETED"
            "\n=================="
            f"\nGenomes analysed: {len(genomes)}"
            f"\nSpecies represented: {species_count}"
            f"\nRGI detection records: {len(records)}"
            f"\nGenomes with zero detections: {zero_detection_count}"
            f"\nUnique AROs detected: {len(prevalence)}"
            f"\nGenome–ARO detections: {len(detections)}"
            f"\nStrain catalogue entries: {len(strain_catalogue)}"
            f"\nTables generated: {len(outputs)}"
            f"\n\nTables: {table_dir}"
            f"\nFigures: {figure_dir}"
            f"\nLog: {log_path}"
        )

        logging.info("Tables directory: %s", table_dir)
        logging.info("Figures directory: %s", figure_dir)
        logging.info("Analysis log: %s", log_path)

        return 0

    except Exception as exc:
        logging.exception(
            "Analysis failed: %s",
            exc,
        )

        print(
            f"Analysis failed: {exc}",
            file=sys.stderr,
        )

        return 1


if __name__ == "__main__":
    raise SystemExit(main())