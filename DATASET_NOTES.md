# Dataset Notes

## 1. Overview

AMR-Gene-Explorer uses bacterial genome assemblies to prepare a dataset for antimicrobial resistance (AMR) gene detection and comparative analysis.

The project initially assembled a collection of 20 local genome FASTA files across four bacterial species. The collection was subsequently expanded with four additional genomes obtained from the NCBI RefSeq resource.

The current genome catalogue contains 24 genome entries:

| Species | Local genomes | NCBI genomes | Total |
|---|---:|---:|---:|
| Escherichia coli | 5 | 1 | 6 |
| Klebsiella pneumoniae | 5 | 1 | 6 |
| Pseudomonas aeruginosa | 5 | 1 | 6 |
| Salmonella enterica | 5 | 1 | 6 |
| **Total** | **20** | **4** | **24** |

The expanded collection was used to exercise the genome discovery, metadata collection, validation, review and input-preparation workflow with a variable dataset size.

## 2. Genome Sources

### 2.1 Local genome collection

The initial dataset consists of 20 genome FASTA files, with five genomes representing each of the four target species.

These files are retained locally under:

`data/raw/`

The original FASTA files are kept separate from generated and processed copies.

### 2.2 NCBI RefSeq collection

Four additional genome assemblies were collected through the NCBI Datasets API, with one genome added for each target species.

The downloaded FASTA files are stored locally under:

`data/ncbi_collected/`

The collection workflow requests RefSeq assemblies classified as complete genomes and records available assembly and organism metadata.

The collection process records information such as:

- Assembly accession
- Organism and strain
- Assembly name and assembly level
- Genome size
- BioSample accession
- Isolation source
- Host
- Geographic location
- Collection date, where available

Metadata availability varies between assemblies. Missing metadata fields should not be interpreted as negative biological findings.

## 3. Genome Catalogue and Metadata

The consolidated catalogue is:

`data/genome_catalogue/genome_catalogue.csv`

It contains 24 entries and combines source information, genome identifiers, metadata, file locations, validation information, duplicate checks and RGI preparation decisions.

Additional metadata and quality-control records are stored in:

`data/metadata/`

Important files include:

| File | Description |
|---|---|
| `genome_metadata.csv` | Consolidated genome identifiers, source and assembly metadata |
| `genome_statistics.csv` | FASTA record counts, sequence lengths, GC content and ambiguity statistics |
| `validation_report.csv` | Genome-level structural and sequence validation results |
| `review_decisions.csv` | Persisted manual approval or decline decisions |
| `pipeline_summary.json` | Summary of the most recent pipeline run |

## 4. Validation and Review

Genome FASTA files are checked before being prepared for RGI input.

The validation workflow examines:

- FASTA readability and structure
- Presence of sequence records
- Empty records
- Duplicate record identifiers
- Unexpected sequence characters
- Valid nucleotide alphabet
- Ambiguous IUPAC nucleotide symbols
- Sequence length and GC content
- Species identity where metadata is available
- Duplicate genome files or sequence collections

The accepted nucleotide alphabet includes:

`A, C, G, T, R, Y, S, W, K, M, B, D, H, V, N`

The ambiguous IUPAC symbols are:

`R, Y, S, W, K, M, B, D, H, V, N`

Ambiguous nucleotide symbols are not automatically treated as invalid characters. Their presence is flagged for review.

GC content is calculated using only unambiguous A, C, G and T bases. Ambiguous bases are excluded from the GC percentage denominator.

The pipeline does not enforce a minimum genome-length threshold. Assembly level is recorded as metadata but is not enforced as a mandatory validation condition by the current implementation.

### 4.1 Current validation summary

The latest pipeline summary records:

| Validation status | Genomes |
|---|---:|
| ACCEPTED | 19 |
| APPROVED | 1 |
| PENDING_REVIEW | 3 |
| DECLINED | 1 |
| **Total** | **24** |

The corresponding RGI suitability categories are:

| RGI suitability | Genomes |
|---|---:|
| SUITABLE | 19 |
| APPROVED_FOR_RGI | 1 |
| REVIEW | 3 |
| EXCLUDED_BY_USER | 1 |
| **Total** | **24** |

There were no rejected genomes and no duplicate genomes in the latest catalogue.

### 4.2 Manual review decisions

The pipeline supports manual review of genomes flagged during validation.

A reviewer can:

- Approve a flagged genome.
- Decline a flagged genome.
- Skip the decision and leave it pending review.

The current catalogue contains one recorded approval and one recorded decline.

One Klebsiella pneumoniae genome, HS11286, was manually approved. One Klebsiella pneumoniae genome, KCTC 2242, was manually declined.

The review-decision record stores validation flags in its reason field. These flags should not be interpreted as a separately supplied explanation from the reviewer.

Three genomes remain pending review in the latest catalogue.

A pending-review genome is not automatically included in the RGI-ready collection.

## 5. RGI-Ready Dataset

Following validation and review, the pipeline prepares eligible FASTA files for downstream RGI analysis.

The latest pipeline summary reports:

- Total catalogue entries: 24
- Accepted or approved genomes: 20
- RGI-ready FASTA files: 20
- Review-required genomes: 3
- Declined genomes: 1
- Rejected genomes: 0
- Duplicate genomes: 0

The accepted and approved FASTA copies are stored under:

`data/rgi_accepted/`

The corresponding manifest is:

`data/processed/rgi_accepted_manifest.csv`

The pipeline also divides the prepared files into batches. The current configuration uses a batch size of two, producing ten batches for the 20 eligible genomes.

Batch files are stored under:

`data/rgi_batches/`

Their manifest is:

`data/rgi_batches/batch_manifest.csv`

These generated copies do not replace or modify the original FASTA files.

## 6. Distinction Between the Prepared Dataset and CARD Analysis

An important distinction must be maintained between the expanded genome collection and the genomes with completed CARD analysis results.

The project currently contains three different dataset counts:

| Dataset stage | Number of genomes | Meaning |
|---|---:|---|
| Current genome catalogue | 24 | All local and NCBI-collected genomes recorded by the pipeline |
| RGI-ready collection | 20 | Genomes accepted or manually approved and prepared as RGI input |
| Completed CARD website analysis | 15 | Original genomes for which CARD website RGI results were obtained and analysed |

The CARD website analysis results currently available in this repository apply to the original 15 analysed genomes only.

The four additional NCBI-collected genomes were included in the expanded pipeline dataset. They were not included in the completed CARD website analysis.

Therefore, the 20 RGI-ready files must not be described as 20 completed CARD analyses.

The analysis tables and figures generated by `scripts/analyse_results.py` are based on the 15 available CARD result datasets, not all 24 catalogue entries.

## 7. Data Provenance and Reproducibility

The project maintains separate locations for:

- Original local genome FASTA files
- NCBI-collected genome FASTA files
- Generated RGI-ready FASTA copies
- Generated RGI batches
- Genome metadata and validation reports
- CARD website analysis results
- Derived analysis tables and figures

The genome catalogue records source paths, accessions and file fingerprints where available.

SHA-256 file hashes and sequence fingerprints support file tracking and duplicate detection.

The pipeline can discover FASTA files recursively and is not designed around a fixed total of 20 or 24 genomes. The actual number of processed genomes depends on the files discovered, NCBI collection results, validation outcomes and review decisions.

## 8. Data Availability and Repository Contents

The original and generated genome FASTA collections and local CARD database are retained in the working project environment but excluded from the public Git repository because of their size and generated-data nature.

The repository is intended to retain the source code, documentation, metadata summaries, validation records, completed CARD result files, analysis tables and figures.

Users wishing to reproduce the workflow should obtain appropriate genome assemblies from NCBI RefSeq and follow the documented pipeline instructions.

## 9. Interpretation and Limitations

Genome collection and validation establish the suitability of input files for downstream analysis; they do not establish antimicrobial resistance phenotypes.

CARD/RGI detections represent computational identification of resistance-associated genetic determinants based on the selected reference database and detection criteria.

The results do not independently establish:

- Clinical antimicrobial susceptibility
- Actual resistance expression
- Treatment outcomes
- Complete resistance phenotypes
- Regulatory activity or promoter function

Experimental antimicrobial susceptibility testing and other appropriate laboratory investigations would be needed to evaluate phenotypic resistance.

The current analysis is restricted to gene-level detection and comparison. Promoter and other regulatory-region analyses are outside the scope of this project.

## 10. Rationale Behind Dataset and File-Management Decisions

### 10.1 Why Begin with 20 Genomes?

The initial collection contained five genomes for each of the four selected bacterial species.

This gave the project a balanced starting dataset, with equal numbers of genomes represented per species. It provided a manageable collection for the initial genome preparation and CARD website analysis workflow.

The original 20 genomes should be distinguished from the later expanded collection.

### 10.2 Why Expand the Dataset to 24?

Four additional genomes were collected from NCBI RefSeq, one for each target species.

The expansion was intended to test the pipeline with additional inputs and demonstrate that it was not restricted to the original 20-genome collection.

These four additional genomes were not included in the completed CARD website analysis.

### 10.3 Why Use NCBI RefSeq?

NCBI RefSeq provides reference genome assembly records with associated metadata.

The collection workflow requests assemblies classified as complete genomes because complete assemblies are preferable when the objective is to inspect genome-wide sequence content without the additional fragmentation associated with less-complete assembly levels.

However, the current pipeline records assembly level rather than enforcing it as a mandatory validation condition. This distinction is important when interpreting the validation results.

### 10.4 Why Keep Local and NCBI Genomes in Separate Directories?

The original local FASTA files and newly collected NCBI FASTA files have different provenance.

Keeping them under separate directories makes their origins clear and makes it easier to trace the source of each input.

The consolidated genome catalogue brings their metadata together without requiring the original files to be moved into one directory.

### 10.5 Why Maintain a Genome Catalogue?

The genome catalogue provides one consolidated record for every genome entry.

It combines organism identity, strain, accession, source, assembly information, file locations, validation outcomes, duplicate information and RGI preparation decisions.

This is useful because the project has several input sources and processing stages. The catalogue provides a central reference for connecting those stages.

### 10.6 Why Maintain Separate Metadata Files?

| File | Why it exists |
|---|---|
| `genome_metadata.csv` | Maintains genome identity, provenance, accession and file relationships. |
| `genome_statistics.csv` | Separates sequence measurements from descriptive metadata. |
| `validation_report.csv` | Provides an auditable record of the checks performed and their outcomes. |
| `review_decisions.csv` | Preserves manual decisions between pipeline runs. |
| `pipeline_summary.json` | Provides a compact snapshot of the latest pipeline run. |

Separating these records makes it easier to inspect a specific aspect of the workflow without searching through one oversized file.

### 10.7 Why Keep Both File Hashes and Sequence Fingerprints?

A file hash identifies the exact file contents, while a sequence fingerprint represents the collection of sequences within a FASTA file.

This distinction helps identify duplicate inputs even when headers or record ordering differ.

It also supports traceability when the same sequence collection is encountered under a different filename.

### 10.8 Why Preserve Manual Review Decisions?

Review decisions should not need to be repeated every time the pipeline is run.

The project associates decisions with sequence fingerprints, allowing previous approval or decline decisions to be recognised when the corresponding sequence collection is encountered again.

The recorded reason field contains validation flags; it should not be interpreted as a separate detailed explanation written by the reviewer.

### 10.9 Why Generate RGI-Ready Copies?

The original source files are retained unchanged.

Separate named copies are created for downstream RGI preparation so that the files are easier to identify during manual uploads. Their filenames include species, strain and accession information where available.

The accepted manifest records which files were prepared and provides a link back to their genome identifiers.

### 10.10 Why Generate Batch Manifests?

The CARD website upload process had a 20 MB limit. Dividing prepared files into small groups made manual submission easier to organise.

The batch manifest records the assigned batch, genome identity, accession, source type, FASTA path and file size.

This helps the user identify which files belong together and check their sizes before uploading.

The current default is two genomes per batch. The program groups by file count, not combined file size, so the manifest's size information remains important.

### 10.11 Why Generate `pipeline_summary.json`?

The pipeline creates several reports, and manually counting their entries after every run would be inconvenient.

The summary file provides the main run-level metrics in one machine-readable location, including:

- Total inputs.
- Accepted or approved genomes.
- RGI-ready files.
- Genomes requiring review.
- Declined and rejected genomes.
- Duplicate genomes.
- Number of batches and batch size.
- Run timestamp.

It also records that no minimum length threshold or mandatory assembly-level requirement is applied.

This is a summary of the latest run, not a permanent history of previous runs.

### 10.12 Why Keep the Three Dataset Counts Separate?

The 24 catalogue entries, 20 RGI-ready FASTA files and 15 completed CARD analyses represent different stages.

They must remain separate because a genome can be collected without being accepted for RGI preparation, and an RGI-ready genome does not automatically have a completed CARD result.

This distinction prevents the analysis from claiming that all collected or prepared genomes have already undergone resistance-gene detection.

