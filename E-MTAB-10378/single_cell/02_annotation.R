library(Seurat)
library(cellmarkeraccordion)
source("config.R")
combined <- readRDS("results/integrated.rds")
Idents(combined) <- "seurat_clusters"
DefaultAssay(combined) <- "RNA"
combined[["RNA"]] <- as(combined[["RNA"]], Class = "Assay")

combined_anno <- cellmarkeraccordion::accordion(
  combined,
  species = "Human",
  tissue = "blood",
  annotation_resolution = "cluster",
  max_n_marker = 30,
  include_detailed_annotation_info = TRUE,
  plot = FALSE
)

combined <- combined_anno
combined$celltype <- combined$accordion_per_cluster
save_png("RNA_umap_celltype.png", DimPlot(combined, group.by = "celltype", label = TRUE, repel = TRUE))
write.csv(as.data.frame(table(combined$celltype, combined$condition)),
          "results/celltype_counts.csv", row.names = FALSE)
saveRDS(combined, "results/annotated.rds")
