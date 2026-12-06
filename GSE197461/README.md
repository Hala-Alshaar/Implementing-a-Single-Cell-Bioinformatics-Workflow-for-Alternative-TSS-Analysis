# GSE197461 — Cervical cancer single-cell DHX30 analysis

Organized draft of the four supplied analysis scripts. Not a validated release. Run R from this directory. The original source is retained in `archive/` (local paths replaced). No data or results are included.

## Samples
ADC_1–ADC_3: HPVA; ADC_4–ADC_5: NHPVA; SCC_1–SCC_3: HPV-positive SCC. The example sample sheet uses ADC/SCC as histology labels; verify against the original metadata and replace paths. Copy it to `sample_sheet.csv` and edit `config.R` or set the indicated environment variables. Input layout for scTSS remains `data/bam/<sample>/outs/possorted_genome_bam.bam` (with .bai) and `data/SCAFE/<sample>/cluster/<sample>/bed/<sample>.tssCluster.bed.gz`.

## Execution order
1. Source `single_cell/01_harmony_integration.R`, then `02_cell_type_annotation.R` and `03_expression_and_figures.R` in the same R session. The annotation step may stop pending manual review of the exported CSV; complete the reviewed labels and rerun. The supplied QC thresholds (200–7500 features, mitochondrial percentage <20) were explicitly tentative; verify against the final thesis run. The script starts from eight existing Seurat RDS objects, not raw FASTQ.
2. In a fresh R session, source `scTSS/01_quantification.R`, `02_differential_usage.R`, `03_seurat_integration.R`, `04_TSS_preference.R` in sequence. Preserve the original broad `celltype` metadata from the verified object; the reviewed `celltype_final` is a different field. Check barcode matching, including sample prefixes, before quantification and integration. A full matched count matrix is required for assay insertion.
3. Source `promoter/01_promoter_usage_and_pseudobulk.R`. Verify that the actual genomic mapping table identifies TSS1/TSS2 as upstream and TSS3 as internal before interpreting promoter fractions. The source assigns names by row order; do not assume the order is stable. Pseudobulk uses sums of raw TSS counts by sample and cell type, not averages of cell-level fractions.
4. CopyKAT is optional pending verification. Use original saved per-sample predictions where possible. `copykat/01_run_copykat.R` is a clean rerun draft without the original namespace patches; those attempts remain in the archive and must not be blindly applied. `02_malignancy_analysis.R` is a draft adaptation of the downstream original code. Check saved predictions and cell/sample alignment against the thesis; aneuploid/diploid are inferred candidate statuses, not definitive malignancy. The source had an unclosed local block and a mismatched epithelial summary filter; the organized version separates the rerun and skips that erroneous summary in favor of the later corrected version. Tiny diploid strata need cautious interpretation.

## Preserved parameters
Harmony by sample_id; 3000 variable genes, 50 PCs, dimensions 1–30, resolution 0.5, clustering/UMAP seed 1234. scTSS: DHX30 ENSG00000132153, BED region ±2000, merge_type disjoin, paired TRUE, reads_percentage 0.05, read_number 10, gene_extension 500, filtering_level sample, exp_level 0, remove_oneTSS_gene TRUE. Original DUtest and GLMM code retained for review. CopyKAT: hg20, ngene.chr 5, min.gene.per.cell 200, euclidean, original per-sample core settings.

## Changes and limitations
- Paths centralized; original analytical parameters retained. Source code is split by workflow, not independently executable at every stage.
- Corrected `seurat_obj <- obj` to `all_samples_anno`; added an explicit dependency on broad celltype metadata; transferred Accordion metadata only if the return object contains it and cell order matches.
- Assay integration now stores raw counts instead of relative fractions in the counts layer; usage metadata remains relative. This is a deliberate correction, not a claim of identical plots. Review any plots that depend on the assay rather than metadata.
- Removed one duplicate single-cell export block in favor of the later version containing actual TSS read totals. Added a missing long-format promoter table and an explicit saved count matrix for pseudobulk.
- Review remaining interactive checks, package API compatibility, zero/NA treatment, tie handling, sample-aware inference, and manual annotations. No R runtime or actual input data were available for testing; syntax and results are not certified. Do not publish as the definitive analysis until compared with the final thesis outputs.

## Packages
Seurat, SeuratObject, harmony, cellmarkeraccordion, scTSS, GenomicRanges, GenomicFeatures, rtracklayer, Matrix, dplyr, tidyr, tibble, ggplot2, patchwork, stringr, lme4, broom.mixed, scales, pheatmap, copykat. Record the exact versions from the original analysis using `sessionInfo()`.
