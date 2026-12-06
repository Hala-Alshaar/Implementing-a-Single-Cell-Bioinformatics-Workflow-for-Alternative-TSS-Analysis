# E-MTAB-10378: single-cell and alternative TSS analysis

Organized draft based on the two supplied scripts. Run from this directory after editing `config.R`.

## Requirements

R, Seurat v5, cellmarkeraccordion, scTSS, data.table, dplyr, tidyr, ggplot2, biomaRt.
Use the original package versions and marker database where available; record `sessionInfo()` after running. BioMart requires internet access; the mapping is saved for provenance.

## Run order

```bash
Rscript single_cell/01_integration.R
Rscript single_cell/02_annotation.R
Rscript single_cell/03_expression.R
Rscript scTSS/01_quantification.R
Rscript scTSS/02_integration.R
Rscript scTSS/03_DHX30_usage.R
Rscript scTSS/04_visualization.R
```

## Inputs

Four filtered Cell Ranger matrices with barcodes.tsv.gz, four BAM files and indexes, four SCAFE cluster BED files, and matching GTF. Edit paths and filename capitalization in config.R. Large data and results are excluded from Git.

## Parameters retained

CCA integration split by condition; 30 dimensions; clustering resolution 0.5. Accordion Human/blood, cluster resolution, maximum 30 markers. scTSS paired reads, merge ncore 1, quantification ncore 4, read_number 20, reads_percentage 0.01, exp_level 0. Genome-wide quantification (gene_of_interest NULL).

## Validation before publication

- No extra QC filters occur in the supplied RNA script. Verify the input matrices and final cell counts.
- CCA is split by biological condition, not library, as supplied. Verify this was the final approach.
- Annotation uses the package database; the original also downloaded a separate marker file. Verify database version and whether that download affected annotation.
- Sample-aware barcode matching and preservation of Accordion labels are intentional corrections. Check counts and labels against final objects.
- Confirm scTSS output matrix column names match the sample-prefixed RNA cells; check overlap by sample.
- The second file begins with an unmatched brace and lacks its setup. Libraries and metadata construction were reconstructed.
- The original TSS ratio uses RNA gene counts as denominator and stores ratios as assay counts, then normalizes them. FetchData retrieves normalized values by default. This is not equivalent to promoter fractions computed from raw TSS counts. Retained for audit, not recommended as a validated promoter-fraction analysis.
- Nonzero ties are classified TSS2_high in the original; retained for comparison. Confirm final tie rule.
- Cell-level Wilcoxon/BH and differential expression are exploratory; cells from one donor are not independent biological replicates.
- Confirm which scripts generated thesis figures, and verify exact genome, TSS IDs, and software versions.
- Not run or syntax-tested in R in this environment. No claim of numerical reproduction.
