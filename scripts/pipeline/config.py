
"""Central project configuration."""

from __future__ import annotations

import os
import re
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]

DATA = BASE / "data"
RAW = DATA / "raw"
NCBI_COLLECTED = DATA / "ncbi_collected"
RGI_ACCEPTED = DATA / "rgi_accepted"
RGI_BATCHES = DATA / "rgi_batches"
METADATA = DATA / "metadata"
PROCESSED = DATA / "processed"
CATALOGUE = DATA / "genome_catalogue"

RESULTS = BASE / "results"

OLD_METADATA = METADATA / "genome_metadata.csv"
REVIEW_DECISIONS = METADATA / "review_decisions.csv"

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
API_KEY = os.environ.get("NCBI_API_KEY")

FASTA_EXTENSIONS = {".fna", ".fasta", ".fa"}
DNA_IUPAC = set("ACGTRYSWKMBDHVN")
AMBIGUOUS = set("RYSWKMBDHVN")
PROTEIN_SPECIFIC = set("EFILPQZJO")

DEFAULT_BATCH_SIZE = 2
DEFAULT_PER_SPECIES = 6

SPECIES = {
    "Escherichia coli": {
        "taxon": 562,
        "folder": "Escherichia_coli",
    },
    "Klebsiella pneumoniae": {
        "taxon": 573,
        "folder": "Klebsiella_pneumoniae",
    },
    "Salmonella enterica": {
        "taxon": 28901,
        "folder": "Salmonella_enterica",
    },
    "Pseudomonas aeruginosa": {
        "taxon": 287,
        "folder": "Pseudomonas_aeruginosa",
    },
}

SPECIES_FOLDER_LOOKUP = {
    re.sub(r"[^a-z0-9]", "", value.casefold()): species
    for species, settings in SPECIES.items()
    for value in (species, settings["folder"])
}

META_COLUMNS = [
    "input_id", "species", "accession", "source", "source_type",
    "source_path", "organism", "strain", "assembly_name",
    "assembly_level", "genome_size", "biosample", "isolation_source",
    "host", "location", "collection_date", "download_status",
    "download_error", "fasta_path", "file_sha256",
    "sequence_fingerprint", "duplicate_of", "rgi_fasta_path",
    "card_batch", "review_decision",
]

VALIDATION_COLUMNS = [
    "input_id", "species", "accession", "source_type", "fasta_path",
    "file_readable", "fasta_structure", "record_count", "empty_records",
    "sequence_type", "nucleotide_alphabet", "ambiguous_bases",
    "total_length", "species_identity", "assembly_level",
    "assembly_level_check", "unexpected_characters", "duplicate_status",
    "rgi_suitability", "rgi_reasons", "flags", "failures", "status",
    "review_decision", "rgi_fasta_path", "card_batch",
]

STATISTICS_COLUMNS = [
    "input_id", "species", "accession", "n_records",
    "plasmid_records_by_header", "total_length",
    "gc_percent_of_acgt", "gc_denominator_acgt",
    "ambiguous_count", "ambiguous_percent", "ambiguous_detail",
]

GENOME_LIST_COLUMNS = [
    "input_id", "species", "accession", "organism", "strain",
    "assembly_level", "source_type", "source_path", "fasta_path",
    "rgi_fasta_path", "card_batch", "rgi_suitability",
    "review_decision",
]

CATALOGUE_EXTRA_COLUMNS = [
    "fasta_filename", "validation_status", "validation_flags",
    "validation_failures", "rgi_suitability", "rgi_reasons",
    "duplicate_status",
]

REVIEW_DECISION_COLUMNS = [
    "sequence_fingerprint", "decision", "decision_date",
    "input_path", "reason",
]

RGI_ACCEPTED_MANIFEST = PROCESSED / "rgi_accepted_manifest.csv"
RGI_BATCH_MANIFEST = RGI_BATCHES / "batch_manifest.csv"