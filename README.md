# AMR-Gene-Explorer

A Python-based bioinformatics pipeline for bacterial genome collection, quality assessment, preparation for antimicrobial resistance gene detection, and comparative analysis of CARD/RGI results.

## Overview

AMR-Gene-Explorer was developed to organise and analyse bacterial genome data for the computational investigation of antimicrobial resistance (AMR)-associated genes.

The project combines genome retrieval, FASTA validation, metadata management, manual review, RGI input preparation, batch organisation and downstream analysis of CARD website RGI results.

The pipeline is designed to accommodate a variable number of genome FASTA files rather than depending on a fixed dataset size.

## Project Objectives

- Collect bacterial genome assemblies from NCBI RefSeq.
- Organise local and downloaded genome FASTA files.
- Validate genome FASTA structure and nucleotide sequences.
- Record genome metadata and quality-control information.
- Identify duplicate genome files or sequence collections.
- Support manual review of flagged genomes.
- Prepare eligible genome FASTA files for RGI analysis.
- Organise prepared files into manageable batches.
- Analyse CARD/RGI result files at genome, strain and species levels.
- Generate summary tables and visualisations of detected resistance-associated determinants.

## Target Organisms

The current dataset covers four bacterial species:

1. Escherichia coli
2. Klebsiella pneumoniae
3. Pseudomonas aeruginosa
4. Salmonella enterica

## Dataset Overview

The current genome catalogue contains 24 entries.

| Species | Local genomes | NCBI genomes | Total |
|---|---:|---:|---:|
| Escherichia coli | 5 | 1 | 6 |
| Klebsiella pneumoniae | 5 | 1 | 6 |
| Pseudomonas aeruginosa | 5 | 1 | 6 |
| Salmonella enterica | 5 | 1 | 6 |
| **Total** | **20** | **4** | **24** |

The latest pipeline run reports:

| Metric | Count |
|---|---:|
| Genome catalogue entries | 24 |
| Accepted genomes | 19 |
| Manually approved genomes | 1 |
| Pending review | 3 |
| Declined | 1 |
| Rejected | 0 |
| Duplicates | 0 |
| RGI-ready FASTA files | 20 |
| RGI batches | 10 |

**Important dataset distinction:** The completed CARD website analysis covers 15 original genomes only. The four additional NCBI genomes were added during the expanded pipeline preparation stage and were not included in the completed CARD analysis.

The 20 RGI-ready files must therefore not be interpreted as 20 completed CARD analyses.

See [DATASET_NOTES.md](DATASET_NOTES.md) for the dataset history and provenance.

## Workflow

The project consists of two main computational stages.

### Stage 1: Genome collection and preparation

The pipeline:

1. Discovers available local genome FASTA files.
2. Retrieves RefSeq complete-genome assembly metadata from NCBI.
3. Downloads selected genome FASTA files.
4. Collects and consolidates genome metadata.
5. Validates FASTA structure and nucleotide sequences using Biopython.
6. Calculates genome statistics and sequence fingerprints.
7. Identifies duplicate genomes.
8. Separates accepted, pending-review, declined and rejected entries.
9. Supports manual approval or decline of flagged genomes.
10. Copies eligible genomes into named RGI input directories.
11. Creates batches and manifests.

Run the pipeline using:

```bash
python scripts/run_pipeline.py
```

An optional batch size can be supplied:

```bash
python scripts/run_pipeline.py --batch-size 2
```

Additional FASTA files or directories can be supplied using `--input`:

```bash
python scripts/run_pipeline.py --input /path/to/genomes
```

The pipeline automatically attempts NCBI RefSeq collection as part of its workflow. An internet connection is required for NCBI retrieval.

The current default NCBI selection setting is six candidate genomes per configured species. Existing accessions are checked before additional downloads are prepared.

The pipeline prepares and organises input files. It does not itself perform CARD website analysis or complete local RGI command-line analysis.

### Stage 2: CARD result analysis

The analysis script processes the available CARD website RGI result folders.

Run:

```bash
python scripts/analyse_results.py
```

The analysis script discovers the available result folders and processes the result files without assuming a fixed number of genomes.

The current analysis was performed on 15 completed CARD website result datasets.

It generated:

- 14 CSV analysis tables.
- 6 figures.
- An analysis log.

See [ANALYSIS_METHODS.md](ANALYSIS_METHODS.md) for the methods and [RESULTS_GUIDE.md](RESULTS_GUIDE.md) for explanations of the outputs.

## Software and Dependencies

The project uses:

- Python 3
- Biopython
- Pandas
- Matplotlib
- NCBI Datasets API
- CARD/RGI result files

The Python environment used for the project included Python 3.12, Biopython, Pandas and Matplotlib.

Create or activate an appropriate Python environment and install the main Python dependencies:

```bash
conda create -n bioinformatics python=3.12
conda activate bioinformatics

pip install biopython pandas matplotlib
```

The NCBI collection stage requires internet access.

## Repository Structure

```text
AMR-Gene-Explorer/
│
├── README.md
├── ANALYSIS_METHODS.md
├── DATASET_NOTES.md
├── RESULTS_GUIDE.md
├── .gitignore
│
├── scripts/
│   ├── run_pipeline.py
│   ├── analyse_results.py
│   ├── test.py
│   └── pipeline/
│       ├── __init__.py
│       ├── config.py
│       ├── helpers.py
│       ├── ncbi.py
│       ├── processing.py
│       └── validation.py
│
├── data/
│   ├── genome_catalogue/
│   ├── metadata/
│   └── processed/
│
└── results/
    ├── RGI results/
    ├── tables/
    └── figures/
```

Large raw FASTA collections, generated FASTA copies, local CARD database files and incomplete local RGI command-line outputs are excluded from the public repository.

## Analysis Summary

The completed analysis of 15 CARD website result datasets produced:

| Metric | Result |
|---|---:|
| Genomes analysed | 15 |
| Species represented | 4 |
| Original RGI detection records | 703 |
| Unique ARO identifiers | 172 |
| Unique genome-ARO detections | 683 |
| Genomes with zero detections | 0 |
| Analysis tables | 14 |
| Figures | 6 |

An original RGI detection record is not necessarily a unique resistance-associated gene detection. Multiple records can contribute to the same genome-ARO detection.

The analysis therefore distinguishes original records, genome-ARO detections, unique ARO identifiers and other counting units.

## Main Outputs

### Metadata and quality control

- `data/genome_catalogue/genome_catalogue.csv`
- `data/metadata/genome_metadata.csv`
- `data/metadata/genome_statistics.csv`
- `data/metadata/validation_report.csv`
- `data/metadata/pipeline_summary.json`

### Processed dataset records

- `data/processed/rgi_accepted_manifest.csv`
- `data/processed/review_required_genomes.csv`
- `data/processed/declined_genomes.csv`
- `data/processed/rejected_genomes.csv`
- `data/processed/duplicate_genomes.csv`

### Analysis outputs

- `results/tables/`
- `results/figures/`
- `results/analysis.log`

## Interpretation and Scope

This project focuses on computational identification and comparison of resistance-associated genetic determinants.

The analysis is gene-level. It does not establish whether a bacterium is clinically susceptible or resistant to a particular antimicrobial agent.

A detected resistance-associated determinant is a computational finding based on CARD/RGI reference data and detection criteria. It is not equivalent to experimentally confirmed resistance.

The project does not include:

- Clinical antimicrobial susceptibility prediction.
- Phenotypic resistance confirmation.
- Promoter or regulatory-region analysis.
- Experimental validation of detected genes.

Phenotypic antimicrobial susceptibility testing and other appropriate laboratory investigations are required to evaluate actual resistance characteristics.

## Limitations

- The completed CARD website analysis covers 15 genomes, not the expanded 24-genome catalogue.
- Four additional NCBI genomes were collected for pipeline expansion but were not included in the completed CARD analysis.
- CARD/RGI results depend on the reference database version and detection criteria used.
- Genome annotation and assembly quality can influence computational detection.
- Gene detection alone cannot establish gene expression or clinical resistance.
- Local RGI command-line processing was explored but not completed because of local computational resource limitations.

## Documentation

- [Analysis Methods](ANALYSIS_METHODS.md)
- [Dataset Notes](DATASET_NOTES.md)
- [Results Guide](RESULTS_GUIDE.md)

## Acknowledgements and Resources

- NCBI RefSeq and NCBI Datasets API for genome assemblies and metadata.
- CARD (Comprehensive Antibiotic Resistance Database) for antimicrobial resistance reference information.
- RGI (Resistance Gene Identifier) for the computational detection framework used to generate the CARD result files.
- Biopython for sequence parsing and validation.
- Pandas and Matplotlib for data analysis and visualisation.

## Disclaimer

AMR-Gene-Explorer is an academic bioinformatics project. Its computational outputs are intended for research and educational purposes and should not be used as a substitute for clinical antimicrobial susceptibility testing.

## Why the Project Was Designed This Way

### Why Python and Biopython?

Python is the main programming language used to coordinate the workflow, manage files, retrieve metadata, validate inputs, generate reports and organise analysis.

Biopython is a Python library used specifically for biological sequence handling. Its `Bio.SeqIO` module parses FASTA records and allows the pipeline to inspect nucleotide sequences.

Pandas is used to organise and analyse tabular RGI results, while Matplotlib generates visual summaries.

Python is therefore the programming language, and Biopython is one of the biological computing libraries used within it.

### Why Separate Genome Preparation from Result Analysis?

Genome preparation and resistance-result analysis are different tasks.

The preparation pipeline collects genomes, validates their FASTA files, records metadata and creates RGI-ready inputs.

The analysis script processes CARD website RGI results that have already been obtained.

Keeping these stages separate allows the analysis to be repeated without having to download and validate the genomes again. It also prevents the project from implying that preparing an input FASTA automatically produces a resistance-gene detection result.

### Why Make the Pipeline Independent of a Fixed Genome Count?

The original collection contained 20 genomes. Additional NCBI genomes were subsequently introduced to test whether the workflow could handle a changing dataset size.

The pipeline discovers available FASTA files and builds its reports from the inputs it finds. This makes the workflow more reusable than one designed specifically around 20 genomes.

### Why Preserve Original FASTA Files?

Original genome files are kept separate from generated RGI-ready copies and batch copies.

This preserves the source data and makes it possible to trace a prepared input back to its original file. Generated filenames also include organism, strain and accession information to make files easier to identify.

### Why Use Upload Batches?

The CARD website's upload limit was a practical constraint during the original analysis.

The project therefore organises prepared genomes into small batches. The default is two genomes per batch, and the batch size can be changed.

This makes manual uploads easier to organise, track and troubleshoot. It also creates a manifest showing which genomes belong to each batch.

Batching is based on the number of files, not their combined size. File sizes should still be checked against the website's upload limit before submitting a batch.

### Why Generate a Pipeline Summary?

The `pipeline_summary.json` file provides a compact snapshot of a pipeline run.

Instead of opening several CSV files to determine how many genomes were accepted, approved, flagged, declined or prepared, a user can inspect one summary file.

It also records the batch size, number of batches, time of the run and the fact that no minimum genome-length threshold or mandatory assembly-level check is enforced.

The summary describes the latest run; it is not a historical archive of every previous run.

### Why Maintain Separate Metadata and Manifests?

Different files answer different questions:

- Genome metadata records where genomes came from and identifies them.
- Genome statistics describe sequence properties.
- Validation reports explain input checks and their outcomes.
- Review decisions preserve manual decisions.
- RGI manifests identify the FASTA files prepared for downstream analysis.
- Batch manifests record how prepared files were grouped.

Keeping these records separate makes the workflow easier to inspect and audit.

