# Requires reviewed annotation in the same session.
# 23. FINAL CELL TYPE UMAP
# ------------------------------------------------------------

p_final <- DimPlot(
  all_samples_anno,
  reduction = "umap_harmony",
  group.by = "celltype_final",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("Final cell type annotation") +
  theme_classic() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.title = element_blank()
  )

ggsave(
  file.path(plot_dir, "UMAP_FINAL_celltypes.png"),
  p_final,
  width = 12,
  height = 9,
  dpi = 300
)

ggsave(
  file.path(plot_dir, "UMAP_FINAL_celltypes.pdf"),
  p_final,
  width = 12,
  height = 9
)


# ------------------------------------------------------------
# 24. FINAL CELL TYPES SPLIT BY SAMPLE
# ------------------------------------------------------------

p_split <- DimPlot(
  all_samples_anno,
  reduction = "umap_harmony",
  group.by = "celltype_final",
  split.by = "sample_id",
  ncol = 2,
  raster = FALSE
) +
  theme_classic() +
  theme(legend.title = element_blank())

ggsave(
  file.path(plot_dir, "FINAL_celltypes_split_by_sample.png"),
  p_split,
  width = 16,
  height = 12,
  dpi = 300
)


# ------------------------------------------------------------
# 25. CELL COUNTS BY FINAL CELL TYPE
# ------------------------------------------------------------

celltype_counts <- all_samples_anno@meta.data %>%
  count(celltype_final, name = "n_cells") %>%
  arrange(desc(n_cells))

write.csv(
  celltype_counts,
  file.path(table_dir, "FINAL_celltype_counts.csv"),
  row.names = FALSE
)

p_counts <- ggplot(
  celltype_counts,
  aes(
    x = reorder(celltype_final, n_cells),
    y = n_cells
  )
) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Cell numbers by final cell type",
    x = "Cell type",
    y = "Number of cells"
  ) +
  theme_classic()

ggsave(
  file.path(plot_dir, "FINAL_celltype_counts.png"),
  p_counts,
  width = 10,
  height = 8,
  dpi = 300
)


# ------------------------------------------------------------
# 26. CELL TYPE PROPORTIONS BY SAMPLE
# ------------------------------------------------------------

counts_by_sample <- all_samples_anno@meta.data %>%
  count(sample_id, celltype_final, name = "n_cells") %>%
  group_by(sample_id) %>%
  mutate(
    total_cells = sum(n_cells),
    proportion = n_cells / total_cells,
    percentage = proportion * 100
  ) %>%
  ungroup()

write.csv(
  counts_by_sample,
  file.path(table_dir, "FINAL_celltype_proportions_by_sample.csv"),
  row.names = FALSE
)

p_sample_prop <- ggplot(
  counts_by_sample,
  aes(
    x = sample_id,
    y = proportion,
    fill = celltype_final
  )
) +
  geom_col(position = "fill") +
  labs(
    title = "Final cell type proportions by sample",
    x = "Sample",
    y = "Cell proportion",
    fill = "Cell type"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(plot_dir, "FINAL_proportions_by_sample.png"),
  p_sample_prop,
  width = 12,
  height = 8,
  dpi = 300
)


# ------------------------------------------------------------
# 27. CELL TYPE PROPORTIONS BY HISTOLOGY
# ------------------------------------------------------------

counts_by_histology <- all_samples_anno@meta.data %>%
  count(histology, celltype_final, name = "n_cells") %>%
  group_by(histology) %>%
  mutate(
    total_cells = sum(n_cells),
    proportion = n_cells / total_cells,
    percentage = proportion * 100
  ) %>%
  ungroup()

write.csv(
  counts_by_histology,
  file.path(table_dir, "FINAL_celltype_proportions_by_histology.csv"),
  row.names = FALSE
)

p_histology_prop <- ggplot(
  counts_by_histology,
  aes(
    x = histology,
    y = proportion,
    fill = celltype_final
  )
) +
  geom_col(position = "fill") +
  labs(
    title = "Final cell type proportions by histology",
    x = "Histology",
    y = "Cell proportion",
    fill = "Cell type"
  ) +
  theme_classic()

ggsave(
  file.path(plot_dir, "FINAL_proportions_by_histology.png"),
  p_histology_prop,
  width = 11,
  height = 8,
  dpi = 300
)


# ------------------------------------------------------------
# 28. CELL TYPE PROPORTIONS BY HPV GROUP
# ------------------------------------------------------------

counts_by_hpv <- all_samples_anno@meta.data %>%
  count(hpv_group, celltype_final, name = "n_cells") %>%
  group_by(hpv_group) %>%
  mutate(
    total_cells = sum(n_cells),
    proportion = n_cells / total_cells,
    percentage = proportion * 100
  ) %>%
  ungroup()

write.csv(
  counts_by_hpv,
  file.path(table_dir, "FINAL_celltype_proportions_by_HPV.csv"),
  row.names = FALSE
)

p_hpv_prop <- ggplot(
  counts_by_hpv,
  aes(
    x = hpv_group,
    y = proportion,
    fill = celltype_final
  )
) +
  geom_col(position = "fill") +
  labs(
    title = "Final cell type proportions by HPV group",
    x = "HPV group",
    y = "Cell proportion",
    fill = "Cell type"
  ) +
  theme_classic()

ggsave(
  file.path(plot_dir, "FINAL_proportions_by_HPV.png"),
  p_hpv_prop,
  width = 11,
  height = 8,
  dpi = 300
)


# ------------------------------------------------------------
# 29. DHX30 EXPRESSION ANALYSIS
# ------------------------------------------------------------

if ("DHX30" %in% rownames(all_samples_anno[["RNA"]])) {
  
  DefaultAssay(all_samples_anno) <- "RNA"
  
  # DHX30 on Harmony UMAP
  p_DHX30 <- FeaturePlot(
    all_samples_anno,
    features = "DHX30",
    reduction = "umap_harmony",
    raster = FALSE
  ) +
    ggtitle("DHX30 expression") +
    theme_classic()
  
  ggsave(
    file.path(plot_dir, "DHX30_Harmony_UMAP.png"),
    p_DHX30,
    width = 9,
    height = 7,
    dpi = 300
  )
  
  # DHX30 split by histology
  p_DHX30_histology <- FeaturePlot(
    all_samples_anno,
    features = "DHX30",
    reduction = "umap_harmony",
    split.by = "histology",
    raster = FALSE
  )
  
  ggsave(
    file.path(plot_dir, "DHX30_by_histology.png"),
    p_DHX30_histology,
    width = 14,
    height = 7,
    dpi = 300
  )
  
  # DHX30 split by HPV
  p_DHX30_hpv <- FeaturePlot(
    all_samples_anno,
    features = "DHX30",
    reduction = "umap_harmony",
    split.by = "hpv_group",
    raster = FALSE
  )
  
  ggsave(
    file.path(plot_dir, "DHX30_by_HPV_group.png"),
    p_DHX30_hpv,
    width = 14,
    height = 7,
    dpi = 300
  )
  
  # DHX30 expression by final cell type
  dhx30_data <- FetchData(
    all_samples_anno,
    vars = c("DHX30", "celltype_final")
  )
  
  dhx30_summary <- dhx30_data %>%
    group_by(celltype_final) %>%
    summarise(
      n_cells = n(),
      mean_expression = mean(DHX30, na.rm = TRUE),
      median_expression = median(DHX30, na.rm = TRUE),
      pct_expressing = mean(DHX30 > 0, na.rm = TRUE) * 100,
      .groups = "drop"
    ) %>%
    arrange(desc(mean_expression))
  
  write.csv(
    dhx30_summary,
    file.path(table_dir, "DHX30_by_final_celltype.csv"),
    row.names = FALSE
  )
  
  p_DHX30_celltype <- ggplot(
    dhx30_data,
    aes(
      x = celltype_final,
      y = DHX30
    )
  ) +
    geom_boxplot(outlier.shape = NA) +
    coord_flip() +
    labs(
      title = "DHX30 expression by final cell type",
      x = "Final cell type",
      y = "DHX30 normalized expression"
    ) +
    theme_classic()
  
  ggsave(
    file.path(plot_dir, "DHX30_by_final_celltype.png"),
    p_DHX30_celltype,
    width = 10,
    height = 8,
    dpi = 300
  )
  
} else {
  
  warning(
    "DHX30 was not found in the RNA assay. ",
    "DHX30 analysis was skipped."
  )
}


# ------------------------------------------------------------
# 30. EXPORT FINAL METADATA
# ------------------------------------------------------------

metadata_final <- all_samples_anno@meta.data %>%
  rownames_to_column("cell_id")

write.csv(
  metadata_final,
  file.path(table_dir, "FINAL_cell_metadata.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 31. SAVE FINAL SEURAT OBJECT
# ------------------------------------------------------------

saveRDS(
  all_samples_anno,
  file.path(
    object_dir,
    "GSE197461_FINAL_Harmony_annotated.rds"
  )
)


# ------------------------------------------------------------
# 32. FINAL SUMMARY
# ------------------------------------------------------------

cat("\n============================================\n")
cat("GSE197461 PIPELINE COMPLETED\n")
cat("============================================\n")

cat("\nFinal object: all_samples_anno\n")
cat("Final annotation: celltype_final\n")
cat("Harmony reduction: harmony\n")
cat("UMAP reduction: umap_harmony\n")

cat(
  "\nTotal cells:",
  ncol(all_samples_anno),
  "\n"
)

cat(
  "Number of clusters:",
  length(unique(all_samples_anno$seurat_clusters)),
  "\n"
)

cat(
  "Number of final cell types:",
  length(unique(all_samples_anno$celltype_final)),
  "\n"
)

cat("\nOutput directory:\n")
cat(output_dir, "\n")

cat("\nFinal Seurat object:\n")
cat(
  file.path(
    object_dir,
    "GSE197461_FINAL_Harmony_annotated.rds"
  ),
  "\n"
)

cat("\n============================================\n")
