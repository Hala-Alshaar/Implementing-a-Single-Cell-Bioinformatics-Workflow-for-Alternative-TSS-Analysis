library(Seurat)
library(biomaRt)
source("config.R")
combined <- readRDS("results/annotated.rds")
DU_input_all <- readRDS("results/TSS_matrix.rds")
input_mat_all <- DU_input_all$TSS_count_matrix
new_names <- paste(combined$sampleID, sub("^[^_]+_", "", colnames(combined)), sep = "_")
stopifnot(!anyDuplicated(new_names))
combined <- RenameCells(combined, new.names = new_names)
gene_ids_ensembl <- sub("^[^:]+:(ENSG[^:]+):.*", "\\1", rownames(input_mat_all))

mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

mapping <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = unique(gene_ids_ensembl),
  mart = mart
)

ensembl_to_symbol <- setNames(mapping$hgnc_symbol, mapping$ensembl_gene_id)
gene_ids_symbol <- ensembl_to_symbol[gene_ids_ensembl]

valid_idx <- !is.na(gene_ids_symbol) & gene_ids_symbol != ""

tss_mat_filtered <- input_mat_all[valid_idx, ]
gene_ids_symbol <- gene_ids_symbol[valid_idx]

write.csv(mapping, "results/ensembl_symbol_mapping.csv", row.names = FALSE)
# Original denominator: RNA gene counts, not summed TSS counts.
rna_counts <- GetAssayData(combined, assay = "RNA", layer = "counts")

common_genes <- intersect(gene_ids_symbol, rownames(rna_counts))

tss_mat_filtered <- tss_mat_filtered[gene_ids_symbol %in% common_genes, , drop = FALSE]
gene_ids_symbol <- gene_ids_symbol[gene_ids_symbol %in% common_genes]

common_cells <- intersect(colnames(tss_mat_filtered), colnames(combined))

tss_mat_filtered <- tss_mat_filtered[, common_cells, drop = FALSE]
stopifnot(length(common_cells) > 0)\ncombined <- subset(combined, cells = common_cells)\ntss_mat_filtered <- tss_mat_filtered[, colnames(combined), drop = FALSE]\ncommon_cells <- colnames(combined)

rna_counts <- GetAssayData(combined, assay = "RNA", layer = "counts")
gene_counts <- rna_counts[gene_ids_symbol, common_cells, drop = FALSE]

tss_usage_mat <- tss_mat_filtered / gene_counts
tss_usage_mat[is.na(tss_usage_mat)] <- 0
tss_usage_mat[is.infinite(tss_usage_mat)] <- 0

combined[["TSS"]] <- CreateAssayObject(counts = tss_usage_mat)

saveRDS(tss_usage_mat, "results/TSS_RNA_ratio.rds")
# Retain original normalization for reproduction of the supplied exploratory analysis.
DefaultAssay(combined) <- "TSS"

combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined)
combined <- ScaleData(combined)

combined <- RunPCA(
  combined,
  reduction.name = "tss.pca"
)

combined <- RunUMAP(
  combined,
  dims = 1:30,
  reduction = "tss.pca",
  reduction.name = "tss.umap"
)

saveRDS(combined, "results/TSS_integrated.rds")
