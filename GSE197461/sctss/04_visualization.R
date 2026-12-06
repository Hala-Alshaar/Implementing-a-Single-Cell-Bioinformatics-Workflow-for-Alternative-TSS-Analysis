library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
source("config.R")
analysis <- readRDS("results/DHX30_analysis.rds")
combined <- analysis$combined
features_use <- analysis$features_use
final_table <- analysis$final_table
## A. Original RNA/standard UMAP colored by celltype
save_png(
  "01_umap_celltype.png",
  DimPlot(
    combined,
    reduction = "umap",
    group.by = "celltype",
    label = TRUE
  )
)

## B. Original UMAP colored by condition
save_png(
  "02_umap_condition.png",
  DimPlot(
    combined,
    reduction = "umap",
    group.by = "condition"
  )
)

## C. TSS preference directly on UMAP
save_png(
  "03_umap_TSS_preference.png",
  DimPlot(
    combined,
    reduction = "umap",
    group.by = "TSS_preference"
  )
)

## D. TSS1 usage on same UMAP
save_png(
  "04_umap_TSS1_usage.png",
  FeaturePlot(
    combined,
    features = "TSS1_usage",
    reduction = "umap",
    order = TRUE
  )
)

## E. TSS2 usage on same UMAP
save_png(
  "05_umap_TSS2_usage.png",
  FeaturePlot(
    combined,
    features = "TSS2_usage",
    reduction = "umap",
    order = TRUE
  )
)

## F. TSS1 by condition on UMAP
save_png(
  "06_umap_TSS1_usage_by_condition.png",
  FeaturePlot(
    combined,
    features = "TSS1_usage",
    reduction = "umap",
    split.by = "condition",
    order = TRUE
  ) +
    theme(legend.position = "right"),
  width = 1800,
  height = 900
)

## G. TSS2 by condition on UMAP
save_png(
  "07_umap_TSS2_usage_by_condition.png",
  FeaturePlot(
    combined,
    features = "TSS2_usage",
    reduction = "umap",
    split.by = "condition",
    order = TRUE
  ) +
    theme(legend.position = "right"),
  width = 1800,
  height = 900
)

## H. TSS-derived UMAP colored by celltype
save_png(
  "08_tss_umap_celltype.png",
  DimPlot(
    combined,
    reduction = "tss.umap",
    group.by = "celltype",
    label = TRUE
  )
)

## I. TSS-derived UMAP colored by condition
save_png(
  "09_tss_umap_condition.png",
  DimPlot(
    combined,
    reduction = "tss.umap",
    group.by = "condition"
  )
)

## J. DotPlot: TSS usage by celltype and condition
p <- DotPlot(
  combined,
  features = features_use,
  group.by = "accordion_per_cluster",
  split.by = "condition",
  assay = "TSS",
  cols = c("grey90", "darkred")
) +
  RotatedAxis() +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12),
    axis.title = element_blank(),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 16, face = "bold")
  ) +
  ggtitle("TSS usage by cell type and condition")

ggsave(
  "results/figures/10_dotplot_TSS_by_celltype_condition.png",
  p,
  width = 12,
  height = 8,
  dpi = 300
)
# K. Heatmap-style final result: log2FC per celltype

final_long <- final_table %>%
  dplyr::select(celltype, log2FC_TSS1, log2FC_TSS2) %>%
  tidyr::pivot_longer(
    cols = dplyr::starts_with("log2FC"),
    names_to = "TSS",
    values_to = "log2FC"
  )
save_png(
  "11_heatmap_log2FC_TSS_by_celltype.png",
  ggplot(final_long, aes(x = TSS, y = celltype, fill = log2FC)) +
    geom_tile() +
    theme_bw() +
    labs(
      title = "Treatment vs Control TSS usage change by cell type",
      x = "TSS",
      y = "cell_type",
      fill = "log2FC"
    ),
  width = 1000,
  height = 1200
)
