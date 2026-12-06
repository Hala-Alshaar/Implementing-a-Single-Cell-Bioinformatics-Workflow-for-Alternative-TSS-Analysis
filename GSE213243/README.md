# Ovarian cancer-associated PBMCs: DHX30 analysis

Reference-guided analysis of DHX30 in two 5′ PBMC libraries: SRR21545395 (PBMC_baseline) and SRR21545392 (PBMC_later, after chemotherapy). Tumour and ascites are excluded from the final PBMC analysis.

## Inputs and setup

Run from this directory. Edit config.R or set its environment variables. Required inputs: annotated four-sample Harmony Seurat RDS and `DHX30_region_cell_UMIs.tsv` in the reference output directory (columns sample, region, barcode, UMI). The BAM-to-region TSV extraction commands and original four-sample annotation/integration scripts were not supplied here. The exact reference-region BED and coordinate convention for the overlap TSV must be confirmed. No raw or patient-level data are bundled.

## Main workflow

```bash
Rscript reference_guided/01_regional_counts.R
Rscript reference_guided/02_original_umap.R # optional earlier visualization
Rscript reference_guided/03_relative_region_signal.R
Rscript single_cell/01_harmony_reference_analysis.R
Rscript mitochondrial/01_module_scores.R
```

The main single-cell script also produces the final exact McNemar and Fisher tests, detection plots, composition and integration QC. It preserves LogNormalize (10,000), 2,000 variable genes, 30 PCs, Harmony grouped by PBMC_sample, seed 123, RNA-derived umap_pbmc, and existing cell-type labels. It does not use CCA. The standalone statistics variant reproduces the inline code's cell-type plot and filtered table; the main pipeline retains all strata and marks ineligible tests as missing. Sample-level and timepoint tests are already included in the main pipeline. The inline sample-level test used p=1 for no discordance, whereas the main pipeline uses NA; verify which convention produced the thesis tables.

## Separate analyses

- `sensitivity/01_gene_assigned_region_signal.R`: requires DHX30_gene_assigned_region_CB_UMIs.tsv; uses a filtered gene-assigned count definition and a PBMC UMAP based on the existing Harmony embedding (up to 25 dimensions, seed 42). It is not the final rebuilt Harmony workflow.
- `exploratory/01_single_end_scTSS.R`: separate R2 single-end discovery/quantification; requires both BAMs, indexes, matching GTF, and a PBMC-only Seurat RDS (default produced by sensitivity script). Its RNA PCA/UMAP is unintegrated, intentionally preserved from source. Reference intervals in this exploratory script: chr3:47803118–47803199 and chr3:47824966–47825049; flank 100 bp. These are not verified as the overlap TSV intervals. Fallback near-site clustering is not TSSr. No confirmatory timepoint DU test.
- `exploratory/02_accordion_gene_impact.R`: original experimental Accordion workflow including namespace patch; review compatibility and do not run as a prerequisite for module scoring.
- `archive/scTSS_interactive_followup.R`: session-dependent follow-up, not standalone.

## Statistical interpretation

Detection is the fraction of cells with at least one regional CB-UMI observation. Regional signal fractions are not direct estimates of transcript isoform abundance. Exact McNemar compares paired detection within cells; Fisher compares detection across timepoints. The 30-cell threshold and BH adjustment are retained. The mitochondrial module scores use MSigDB Hallmark oxidative phosphorylation and GO biological process mitochondrial translation, exclude DHX30, and use AddModuleScore seed 123. Wilcoxon comparisons are exploratory. There is only one biological sample per timepoint; cell-level p-values cannot establish a replicated chemotherapy effect. Sample and timepoint are confounded in Harmony; inspect unintegrated results as well.

## Changes and validation

Paths centralized; annotated object explicitly loaded; lowercase region names and barcode checks added; repeated inline plots consolidated; exploratory Accordion separated from module scores. Main statistical methods retained. Package dependencies include Seurat, harmony, data.table, dplyr, tidyr, ggplot2, patchwork, msigdbr, cellmarkeraccordion, scTSS, Matrix, GenomicRanges, IRanges, Rsamtools. Record exact package versions via sessionInfo on the server. Scripts have not been executed or syntax-checked with R in this environment. Validate input files, count definitions, cell totals, sample matching, package compatibility and figure agreement before publication.
