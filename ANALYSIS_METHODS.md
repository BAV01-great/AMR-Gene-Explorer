# Analysis Methods

## 1. Introduction

This document describes the computational methods used in AMR-Gene-Explorer, covering genome preparation and the downstream analysis of CARD website RGI results.

The analysis focuses on the identification, organisation and comparison of antimicrobial resistance-associated genetic determinants across bacterial genomes.

The completed CARD analysis uses 15 genome result datasets representing four bacterial species.

The expanded genome catalogue contains 24 entries, but the additional NCBI-collected genomes were not included in the completed CARD analysis.

## 2. Genome Collection

The original genome collection consisted of 20 locally available genome FASTA files:

- 5 Escherichia coli genomes
- 5 Klebsiella pneumoniae genomes
- 5 Pseudomonas aeruginosa genomes
- 5 Salmonella enterica genomes

Four additional genome assemblies were subsequently collected from NCBI RefSeq, one for each target species.

NCBI assembly metadata was retrieved through the NCBI Datasets API.

The collection workflow requests assemblies classified as complete genomes and records available organism, accession, assembly and BioSample metadata.

The pipeline checks existing accessions before downloading selected genomes to avoid adding the same accession again.

## 3. FASTA Validation

Biopython is used to parse genome FASTA files and inspect their sequence records.

Validation includes:

- File readability.
- FASTA header and sequence structure.
- Empty sequences.
- Duplicate record identifiers.
- Unexpected sequence characters.
- Nucleotide alphabet validity.
- Ambiguous nucleotide symbols.
- Sequence length.
- GC content.
- Species identity where metadata is available.
- Duplicate genome detection.

The accepted nucleotide alphabet is:

`ACGTRYSWKMBDHVN`

The ambiguous nucleotide symbols are:

`RYSWKMBDHVN`

Ambiguous symbols are flagged for review rather than automatically treated as invalid characters.

GC content is calculated using only A, C, G and T bases. Ambiguous symbols are excluded from the denominator.

The current implementation does not enforce a minimum genome-length threshold. Assembly level is recorded but is not a mandatory validation condition.

## 4. Review and RGI Input Preparation

Genomes that pass validation are eligible for RGI input preparation.

Flagged genomes can be manually approved, declined or left pending review.

Manual decisions are stored using sequence fingerprints so that previous decisions can be associated with the corresponding genome.

Approved and accepted genomes are copied into named FASTA files under `data/rgi_accepted/`.

The original source FASTA files remain unchanged.

The pipeline then organises eligible files into batches. The current default batch size is two, producing ten batches for the 20 eligible genomes.

The pipeline stage performs collection, validation and input preparation. It does not itself complete CARD website analysis.

## 5. CARD Website RGI Results

The primary analysis dataset consists of result files obtained through the CARD website RGI workflow.

The completed result collection contains 15 genome-specific folders under:

`results/RGI results/`

Each analysed genome folder contains:

- One tab-delimited RGI result file (`.txt`).
- One corresponding JSON result file (`.json`).

The analysis script reads the tab-delimited result files.

The JSON files are retained as original result outputs but are not the primary tabular input to the analysis script.

The available CARD result files were generated on 22 December 2026.

The four additional NCBI-collected genomes were not analysed in this CARD result collection.

## 6. Result Discovery and Validation

The analysis script recursively discovers genome result folders.

For each genome folder, it expects one `.txt` result file.

The script checks:

- Whether the result file exists.
- Whether the tabular file can be read.
- Whether required columns are present.
- Whether required fields contain usable values.
- Whether the Cut_Off values belong to the recognised categories.

The recognised RGI categories are:

- Perfect
- Strict
- Loose

Unexpected columns are retained where possible and reported through warnings.

Genome identity is obtained from the result folder name, with genome catalogue metadata used as an additional source where matching information is available.

The script does not infer an organism identity when it cannot establish one from the available information.

A valid header-only result file can be retained as a genome with zero detections.

## 7. Counting Units

Different tables use different counting units. These must not be treated as interchangeable.

### 7.1 Original RGI records

An original record is one row in the imported CARD website RGI tabular result.

The 15 result files contained 703 original records.

### 7.2 Unique genome-ARO detections

A genome-ARO detection represents a unique combination of:

- Genome
- Species
- ARO identifier

Multiple original records associated with the same genome and ARO are grouped into one genome-ARO detection.

The analysis produced 683 unique genome-ARO detections.

### 7.3 Unique ARO identifiers

An ARO identifier represents a CARD Antibiotic Resistance Ontology entry.

The analysis identified 172 unique ARO identifiers across the 15 analysed genomes.

### 7.4 Unique ORFs

Unique ORFs are counted using the combination of genome and ORF identifier.

This is distinct from counting original RGI records or genome-ARO detections.

### 7.5 Unique ORF-ARO hits

A unique ORF-ARO hit is defined using the combination of genome, ORF identifier and ARO identifier.

These different counting units are preserved in the relevant analysis outputs.

## 8. Genome-Level Analysis

Genome-level summaries describe the resistance-associated determinants detected in each analysed genome.

The analysis groups records by genome and calculates:

- Number of original RGI records.
- Number of unique ORFs.
- Number of unique ARO identifiers.
- Number of unique genome-ARO detections.
- Detection-category information.
- Associated drug-class annotations.
- Associated resistance-mechanism annotations.

The genome summary provides a comparative view of the detected determinants across the 15 analysed genomes.

## 9. Species-Level Analysis

Species-level summaries aggregate the genome-level detections according to the four target bacterial species.

The analysis reports the number of analysed genomes and the corresponding resistance-associated determinant detections for each species.

Species-level comparisons are based only on genomes represented in the CARD result dataset.

They do not use all 24 catalogue entries as the denominator.

## 10. ARO Prevalence

ARO prevalence describes how frequently an ARO identifier occurs among the analysed genomes.

The overall prevalence calculation is:

`ARO prevalence (%) = (Number of analysed genomes containing the ARO / Total analysed genomes) × 100`

For the current dataset, the overall denominator is 15 genomes.

Species-level prevalence uses the number of analysed genomes belonging to the relevant species:

`Species ARO prevalence (%) = (Number of analysed genomes of that species containing the ARO / Total analysed genomes of that species) × 100`

Prevalence describes detection frequency within the available computational dataset. It does not represent clinical resistance prevalence in a bacterial population.

## 11. Drug Classes and Resistance Mechanisms

The analysis summarises drug-class and resistance-mechanism annotations supplied in the CARD/RGI result files.

Semicolon-separated annotations are split before aggregation.

Counts represent distinct genomes associated with an annotation rather than simply the number of original result rows.

These annotations describe the CARD/RGI interpretation of detected determinants. They do not demonstrate that a genome has a confirmed phenotypic resistance profile.

## 12. Model-Type Review

The analysis creates `non_homolog_model_records.csv` to identify records whose model type does not contain the text `protein homolog`.

This is a review-oriented output intended to make other model categories available for inspection.

It is not a separate confirmation of resistance and does not mean that every listed record is invalid.

## 13. Cross-Species Comparison

Cross-species analysis compares ARO detections across the species represented in the CARD result dataset.

The analysis generates:

- A table of AROs detected across all represented species.
- A cross-species prevalence table.
- A species-specific top ARO table.

These comparisons are restricted to the four represented species and the 15 analysed genomes.

They should not be generalised to all members of the corresponding bacterial species.

## 14. Figures

Six figures are generated:

1. Unique AROs per genome.
2. RGI match categories per genome.
3. ARO detections by species.
4. Heatmap of the most prevalent AROs across genomes.
5. Top ARO determinants.
6. Heatmap of top ARO species prevalence.

The figures provide visual summaries of the corresponding analysis tables.

## 15. Reproducibility

The analysis is performed using:

- Python
- Pandas
- Matplotlib

The script discovers available result folders dynamically rather than relying on a fixed number of genomes.

The source CARD result files are not modified by the analysis process.

Generated tables are saved under `results/tables/`, figures under `results/figures/`, and the execution log under `results/analysis.log`.

Run the analysis with:

```bash
python scripts/analyse_results.py
```

## 16. Limitations

The analysis is subject to several limitations:

1. The completed CARD result dataset contains only 15 genomes.
2. The four additional NCBI-collected genomes were not included in the completed CARD analysis.
3. The results depend on the CARD reference database and RGI detection criteria used to produce the original result files.
4. Genome assembly and annotation quality can affect detection.
5. Computational gene detection does not establish gene expression.
6. Detection does not independently establish phenotypic antimicrobial resistance.
7. No clinical antimicrobial susceptibility data were integrated.
8. No promoter or regulatory-region analysis was performed.
9. No experimental validation of detected determinants was performed.

Local RGI command-line processing was explored but not completed because of local computational resource limitations. The completed analysis described here is based on the CARD website result files.

## 17. Interpretation

The results should be interpreted as computational detections of resistance-associated genetic determinants.

A detected ARO or resistance-associated gene does not automatically establish that the organism is clinically resistant to the corresponding antimicrobial agent.

Phenotypic antimicrobial susceptibility testing and other appropriate laboratory investigations are necessary to evaluate actual resistance characteristics.

The project is therefore a gene-level computational analysis and not a clinical diagnostic or phenotypic resistance prediction system.

## 18. Rationale Behind the Methodological Choices

### 18.1 Why Validate Before RGI Analysis?

FASTA files are the input to downstream sequence analysis. A file that is unreadable, incorrectly structured, empty or contains unexpected sequence characters may cause processing errors or produce unreliable results.

Validation is therefore performed before input preparation. It provides an opportunity to identify structural problems, possible non-nucleotide sequences, ambiguous bases and metadata inconsistencies before the files are used downstream.

### 18.2 Why Use Biopython?

FASTA files contain biological sequence records rather than ordinary unstructured text.

Biopython's `SeqIO` module provides a sequence-aware way to parse records, inspect their identifiers and calculate sequence statistics. This is more appropriate for biological sequence handling than relying only on general text-processing operations.

### 18.3 Why Flag Ambiguous Bases Instead of Automatically Rejecting Them?

IUPAC symbols such as R, Y, S, W, K, M, B, D, H, V and N are valid representations of nucleotide ambiguity.

Their presence does not automatically mean that a FASTA file is malformed. However, they indicate that the nucleotide identity is not fully specified at those positions.

The pipeline therefore records these symbols and flags their presence for review rather than treating every ambiguous base as an invalid character.

### 18.4 Why Calculate GC Content Using Only A, C, G and T?

Ambiguous nucleotide symbols do not identify a definite A, C, G or T base.

The pipeline therefore calculates GC percentage using only unambiguous A, C, G and T positions. This avoids treating ambiguous positions as if their exact nucleotide identity were known.

### 18.5 Why Record Genome Length Without Enforcing a Minimum?

Genome length is useful descriptive information for reviewing an assembly.

However, the current implementation does not apply a minimum genome-length threshold. The project records the observed length without automatically rejecting a genome based on an arbitrary cutoff.

Likewise, assembly level is recorded, but the current validation function does not enforce it as a mandatory acceptance condition. These are important implementation limitations and should not be confused with checks that the pipeline actually performs.

### 18.6 Why Use Both File Hashes and Sequence Fingerprints?

The two identifiers serve different purposes.

- SHA-256 file hashes identify identical file contents at the byte level.
- Sequence fingerprints are calculated from hashes of the individual sequences, sorted before being combined.

The sequence fingerprint can therefore identify matching sequence collections even when FASTA headers or record ordering differ.

Using both provides stronger duplicate tracking than relying only on filenames or accessions.

Duplicate detection helps prevent the same genome sequence from being included more than once and artificially increasing downstream counts.

### 18.7 Why Allow Manual Review?

Not every validation flag represents a fatal input error.

For example, ambiguous nucleotide bases are valid IUPAC symbols, but their presence warrants inspection. Automatically rejecting every flagged genome would discard potentially usable inputs.

The review process allows a genome to be approved, declined or left pending. Decisions are associated with sequence fingerprints so they can be recognised in later pipeline runs.

### 18.8 Why Generate Named RGI Copies?

Accession-based filenames can be difficult to interpret when several genomes are being handled manually.

The pipeline creates copies with species, strain and accession information in their filenames. This improves identification during manual CARD website uploads and makes the relationship between a file and its genome metadata easier to follow.

The original FASTA files remain unchanged.

### 18.9 Why Use Two-Genome Batches?

The CARD website had a 20 MB upload limit during the project's manual analysis workflow.

Small batches made the upload process easier to manage and troubleshoot. Two genomes became the default batch size, while the command-line option allows users to change it.

The script groups files by count rather than calculating a maximum combined byte size. Therefore, the actual size of each batch must still be checked before uploading.

### 18.10 Why Use a Pipeline Summary and Separate Reports?

A pipeline run produces several types of information.

The validation report explains the outcome for each genome. The statistics report records sequence measurements. The metadata file maintains genome identity and provenance. The review-decision file preserves manual decisions.

The JSON summary provides a quick overview of the run without requiring the user to calculate counts from all those files.

The manifests serve a different purpose: they identify the exact prepared FASTA files and their assigned batches.

### 18.11 Why Keep Different RGI Counting Units?

An original RGI record, an ORF, an ORF-ARO hit and a genome-ARO detection are not interchangeable.

Multiple original records may refer to the same genome and ARO identifier. Grouping them prevents repeated records from being interpreted as separate genome-level detections.

This explains why the original dataset contains 703 records but 683 unique genome-ARO detections.

The separate counting units are retained so that the analysis does not hide the structure of the original CARD results.

### 18.12 Why Calculate Prevalence Using Analysed Genomes?

The completed CARD dataset contains 15 analysed genomes, not all 24 genomes in the expanded catalogue.

Using 15 as the overall denominator ensures that prevalence reflects the genomes with available analysis results.

Species-specific prevalence uses only the analysed genomes belonging to the relevant species. Using the full catalogue would incorrectly treat genomes without completed CARD results as though they had been analysed.

### 18.13 Why Generate a Non-Homolog Model Review Table?

The `non_homolog_model_records.csv` table separates records whose model type does not contain the text `protein homolog`.

This makes other model categories easier to inspect without automatically treating them as invalid or confirmed resistance determinants.

It is a supplementary review output, not an independent validation of resistance.

### 18.14 Why Generate Multiple Tables and Figures?

The analysis uses separate outputs because different questions require different levels of detail.

Original records preserve the imported results. Genome-level summaries support comparisons between individual genomes. Species-level summaries aggregate detections by organism. ARO matrices and prevalence tables describe how detected identifiers are distributed.

Figures provide visual summaries of these patterns, making similarities and differences easier to inspect.

No single table or figure can adequately represent all these levels of analysis.

