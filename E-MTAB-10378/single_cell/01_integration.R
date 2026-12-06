library(Seurat)
source("config.R")

# Read filtered Cell Ranger matrices; no additional QC thresholds were supplied.
objs <- lapply(seq_along(samples), function(i) {
  obj <- CreateSeuratObject(Read10X(matrix_paths[[i]]), project = prefixes[i])
  obj$condition <- conditions[i]
  obj$sampleID <- samples[i]
  obj
})
combined <- merge(objs[[1]], y = objs[-1], add.cell.ids = prefixes,
                  project = "Control_vs_Treatment")
combined[["RNA"]] <- JoinLayers(combined[["RNA"]])
combined[["RNA"]] <- split(combined[["RNA"]], f = combined$condition)

# =========================
# 6. STANDARD PREPROCESSING (PER LAYER)
# =========================
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined)
combined <- ScaleData(combined)

combined <- RunPCA(combined)

# =========================
# 7. INTEGRATION (CCA)
# =========================
combined <- IntegrateLayers(
  object = combined,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca"
)

# =========================
# 8. CLUSTERING ON INTEGRATED SPACE
# =========================
combined <- FindNeighbors(combined, reduction = "integrated.cca", dims = 1:30)
combined <- FindClusters(combined, resolution = 0.5)
combined <- RunUMAP(combined, reduction = "integrated.cca", dims = 1:30)

save_png("RNA_umap_condition.png", DimPlot(combined, group.by = "condition"))
save_png("RNA_umap_clusters.png", DimPlot(combined, label = TRUE))
combined <- JoinLayers(combined)
saveRDS(combined, "results/integrated.rds")
