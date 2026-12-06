# Alternative Transcription Start Site Usage of DHX30 at Single-Cell Resolution

## Overview

This repository contains the computational workflows developed during my Master's thesis in Quantitative and Computational Biology at the University of Trento.

The project investigates alternative transcription start site (TSS) usage from single-cell 5′ RNA sequencing data, using DHX30 as a proof-of-concept gene. Particular attention is given to its upstream and internal promoters, which are associated with distinct cytoplasmic and mitochondrial protein isoforms.

The analysis combines single-cell transcriptomics, TSS identification and quantification, and downstream biological interpretation across different cellular and pathological contexts.

## Research objectives

- Adapt and apply a computational workflow for identifying and quantifying alternative TSS usage at single-cell resolution.
- Evaluate the workflow using an existing single-cell RNA-sequencing dataset.
- Investigate the heterogeneity of DHX30 alternative promoter usage in cancer-associated datasets.

## Datasets

| Dataset | Description | Main analysis |
|---|---|---|
| E-MTAB-10378 | Resting and stimulated human peripheral blood mononuclear cells (PBMCs) | Alternative TSS usage following immune cell activation |
| GSE197461 | Eight cervical cancer samples representing different histological and HPV-associated groups | DHX30 TSS and promoter usage across cell populations |
| Ovarian cancer | PBMC samples collected at baseline and after chemotherapy | Reference-guided DHX30 regional coverage and mitochondrial-related gene expression |

## Repository structure

```text
DHX30-single-cell-TSS/
├── README.md
├── scripts/
│   ├── 01_SCAFE/
│   ├── E-MTAB-10378/
│   ├── GSE197461/
│   └── ovarian_cancer/
```

Each dataset directory contains its corresponding analysis scripts and documentation describing the computational workflow, required inputs, analysis parameters and expected outputs.

## Computational workflow

The main computational steps include:

1. Processing aligned single-cell RNA-sequencing BAM files.
2. Identification of candidate transcription start sites using SCAFE.
3. Merging and quantification of TSS clusters using scTSS.
4. Single-cell RNA-sequencing analysis using Seurat.
5. Integration and cell-type annotation.
6. Integration of TSS measurements with single-cell expression data.
7. Analysis of DHX30 alternative promoter usage.
8. Statistical analysis and visualization.

Dataset-specific adaptations were introduced according to the sequencing characteristics and biological context of each dataset.

### E-MTAB-10378: Immune cell activation

This analysis investigates DHX30 alternative TSS usage in resting and stimulated PBMCs. TSS quantification is combined with single-cell gene expression and cell-type annotations to investigate changes associated with immune cell activation.

### GSE197461: Cervical cancer

The cervical cancer workflow includes Harmony-based integration of eight samples, cell-type annotation, DHX30-specific TSS quantification, alternative promoter usage analysis, sample-level pseudobulk analysis and CopyKAT-based inference of malignant cell populations.

### Ovarian cancer

The ovarian cancer workflow focuses on PBMCs collected at baseline and after chemotherapy. A reference-guided approach was applied to investigate regional DHX30 barcode–UMI coverage, complemented by PBMC-only Harmony integration and mitochondrial-related gene-expression analysis.

The exploratory single-end scTSS workflow is maintained separately from the reference-guided analysis.

## Software and tools

The main software and R packages used throughout the project include:

| Tool | Application |
|---|---|
| Cell Ranger | Single-cell sequencing data processing |
| SCAFE | Candidate TSS identification |
| scTSS | TSS merging and quantification |
| Seurat | Single-cell transcriptomic analysis |
| Harmony | Sample integration |
| CellMarkerAccordion | Cell-type annotation |
| CopyKAT | Inference of copy-number alterations |
| GenomicRanges | Genomic interval analysis |
| Rsamtools | BAM file processing |
| MSigDB / msigdbr | Gene-set retrieval |
| ggplot2 | Data visualization |
| dplyr and tidyr | Data manipulation |
| lme4 and glmmTMB | Statistical modelling |

## Data availability

The analyses were performed using publicly available single-cell RNA-sequencing datasets.

- E-MTAB-10378: https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-10378
- GSE197461: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197461
- Ovarian cancer PBMC baseline: SRR21545395
- Ovarian cancer PBMC after chemotherapy: SRR21545392

Raw sequencing files, BAM files and large intermediate R objects are not included in this repository.

## Reproducibility

To reproduce the analyses, obtain the corresponding datasets, prepare the required reference genome and gene annotation files, install the necessary software dependencies, and configure the input and output paths.

The scripts should be executed according to the order described in each dataset-specific README file.

Some analyses require previously generated intermediate files. Exploratory analyses and statistical limitations are documented separately where applicable.

## References and software documentation

- SCAFE: https://github.com/chung-lab/SCAFE
- scTSS: https://github.com/ShweiSTAT/scTSS
- Seurat: https://satijalab.org/seurat/
- Harmony: https://github.com/immunogenomics/harmony
- CellMarkerAccordion: https://github.com/TebaldiLab/cellmarkeraccordion
- CopyKAT: https://github.com/navinlabcode/copykat
- MSigDB: https://www.gsea-msigdb.org/

## Author

**Hala Alshaar**

Master's Degree in Quantitative and Computational Biology  
University of Trento, Italy  
2026

This repository was developed as part of my Master's thesis research.
