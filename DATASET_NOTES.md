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
