library(Seurat)
library(dplyr)
library(ggplot2)
source("config.R")
# Cell-level differential expression is exploratory.
combined <- readRDS("results/integrated.rds")
Idents(combined) <- "condition"

markers_condition <- FindMarkers(
  combined,
  ident.1 = "Treatment",
  ident.2 = "Control"
)
deg <- markers_condition %>%
  mutate(
    gene = rownames(markers_condition),
    significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.25  ~ "Upregulated",
      p_val_adj < 0.05 & avg_log2FC < -0.25 ~ "Downregulated",
      TRUE ~ "Not significant"
    ),
    neg_log10_padj = -log10(p_val_adj)
  )

write.csv(markers_condition, "results/condition_markers.csv")
p <- ggplot(deg, aes(x = avg_log2FC, y = neg_log10_padj, color = significance)) +
  geom_point(alpha = 0.7, size = 1.5) +
  scale_color_manual(
    values = c(
      "Upregulated" = "red",
      "Downregulated" = "blue",
      "Not significant" = "grey"
    )
  ) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  theme_classic() +
  labs(
    title = "Volcano Plot of Differentially Expressed Genes",
    x = "Average log2 Fold Change",
    y = "-log10 adjusted p-value",
    color = "Gene regulation"
  )

save_png("DEG_volcano_plot.png", p)
Idents(combined) <- "seurat_clusters"
markers_clusters <- FindAllMarkers(combined)
write.csv(markers_clusters, "results/cluster_markers.csv", row.names = FALSE)
combined <- readRDS("results/annotated.rds")
tab <- table(combined$accordion_per_cluster, combined$condition)
prop_tab <- prop.table(tab, margin = 2)  # normalize per condition
p <- DimPlot(
  combined,
  group.by = "accordion_per_cluster",
  split.by = "condition",
  label = TRUE,
  repel = TRUE,
  label.size = 6,
  pt.size = 0.15,
  raster = FALSE
) +
  theme(
    text = element_text(size = 16),
    strip.text = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

ggsave(
  "results/figures/UMAP_accordion_split_condition_highres.png",
  plot = p,
  width = 18,
  height = 8,
  dpi = 600
)
df <- as.data.frame(prop_tab)
colnames(df) <- c("accordion_per_cluster", "Condition", "Proportion")
p <- ggplot(df, aes(x = Condition, y = Proportion, fill = accordion_per_cluster )) +
  geom_bar(stat = "identity") +
  theme_minimal()

save_png("celltype_proportions.png", p)
write.csv(df, "results/celltype_proportions.csv", row.names = FALSE)
save_png("DHX30_feature.png", FeaturePlot(combined, features = "DHX30"))
save_png("DHX30_violin.png", VlnPlot(combined, features = "DHX30",
         group.by = "celltype", split.by = "condition", pt.size = 0))
save_png("DHX30_dotplot.png", DotPlot(combined, features = "DHX30",
         group.by = "celltype") + RotatedAxis())
expr <- GetAssayData(combined, assay = "RNA", layer = "data")["DHX30", ]
write.csv(data.frame(n_expressing = sum(expr > 0)), "results/DHX30_detection.csv", row.names = FALSE)
