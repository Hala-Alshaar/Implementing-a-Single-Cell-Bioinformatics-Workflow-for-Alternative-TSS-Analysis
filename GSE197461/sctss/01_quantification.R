library(scTSS)
library(data.table)
library(Seurat)
source("config.R")
unmerged_TSS_clusters <- lapply(tss_paths, function(path) fix_tss(fread(path, header = FALSE)))
mergedTSS_clusters <- mergeTSS(
  unmerged_TSS_cluster_list = unmerged_TSS_clusters,
  if_paired = TRUE,
  ncore = 1
)

saveRDS(mergedTSS_clusters, "results/merged_TSS_clusters.rds")
combined <- readRDS("results/annotated.rds")
seurat_meta <- combined[[]]
seurat_meta$barcode <- sub("^[^_]+_", "", rownames(seurat_meta))
stopifnot(!anyDuplicated(seurat_meta[, c("sampleID", "barcode")]))
quantified_TSS_clusters_all <- setNames(lapply(samples, function(sample) {
  barcodes <- fread(file.path(matrix_paths[[sample]], "barcodes.tsv.gz"), header = FALSE)
  cell_meta <- data.frame(barcode = barcodes$V1, sampleID = sample)
  q <- quantifyTSS(
    anno_path = anno_path,
    bam_path = bam_paths[[sample]],
    tss_clusters = mergedTSS_clusters,
    cell_meta = cell_meta,
    gene_of_interest = NULL,
    read_number = 20,
    reads_percentage = 0.01,
    if_paired = TRUE,
    ncore = 4
  )
  # Match within each library without reordering matrix metadata.
  m <- seurat_meta[seurat_meta$sampleID == sample, , drop = FALSE]
  q$Column_meta$celltype <- m$celltype[match(q$Column_meta$barcode, m$barcode)]
  q
}), samples)
saveRDS(quantified_TSS_clusters_all, "results/quantified_TSS_clusters.rds")
DU_input_all <- SetMatrixNameSame(
  Quantified_TSS_list = quantified_TSS_clusters_all,
  exp_level = 0
)

input_mat_all <- DU_input_all$TSS_count_matrix
input_colMeta_all <- DU_input_all$col_meta

input_colMeta_all$condition <- ifelse(
  grepl("Control", input_colMeta_all$sampleID),
  "Control",
  "Treatment"
)

saveRDS(DU_input_all, "results/TSS_matrix.rds")
