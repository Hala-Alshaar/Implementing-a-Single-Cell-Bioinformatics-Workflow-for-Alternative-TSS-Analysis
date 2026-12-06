# Requires 03_seurat_integration.R in the same session.
# SECTION 23
# SINGLE-CELL DHX30 ALTERNATIVE TSS PREFERENCE ANALYSIS
# ============================================================

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(tibble)
library(scales)

# Create new output folders
dir.create(
  file.path(output_dir, "single_cell_TSS_analysis"),
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  file.path(output_dir, "single_cell_TSS_analysis", "plots"),
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  file.path(output_dir, "single_cell_TSS_analysis", "tables"),
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  file.path(output_dir, "single_cell_TSS_analysis", "objects"),
  showWarnings = FALSE,
  recursive = TRUE
)

# ------------------------------------------------------------
# 1A. Copy the original DHX30 TSS count matrix
# ------------------------------------------------------------

DHX30_pref_counts <- as.matrix(DHX30_TSS_counts)

# Use readable TSS names
DHX30_pref_names <- unname(DHX30_TSS_display_names)

rownames(DHX30_pref_counts) <- DHX30_pref_names

# Check dimensions
cat("Number of TSS clusters:",
    nrow(DHX30_pref_counts), "\n")

cat("Number of single cells:",
    ncol(DHX30_pref_counts), "\n")

# ------------------------------------------------------------
# 1B. Calculate total DHX30 TSS reads per cell
# ------------------------------------------------------------

DHX30_pref_total_reads <- colSums(
  DHX30_pref_counts,
  na.rm = TRUE
)

# ------------------------------------------------------------
# 1C. Calculate individual TSS usage per cell
# ------------------------------------------------------------

DHX30_pref_usage <- sweep(
  DHX30_pref_counts,
  2,
  DHX30_pref_total_reads,
  FUN = "/"
)

# Cells without DHX30 TSS reads are NA
DHX30_pref_usage[
  ,
  DHX30_pref_total_reads == 0
] <- NA_real_

rownames(DHX30_pref_usage) <- DHX30_pref_names

# Check that proportions sum to 1 in cells with detected reads
DHX30_pref_detected <- DHX30_pref_total_reads > 0

DHX30_pref_usage_sums <- colSums(
  DHX30_pref_usage[
    ,
    DHX30_pref_detected,
    drop = FALSE
  ],
  na.rm = TRUE
)

summary(DHX30_pref_usage_sums)

# Check the matrix
dim(DHX30_pref_usage)
head(DHX30_pref_usage[, 1:10, drop = FALSE])
# ------------------------------------------------------------
# 2A. Create a separate Seurat object
# ------------------------------------------------------------

seurat_obj_DHX30_preference <- seurat_obj

# Match cells
DHX30_pref_common_cells <- intersect(
  colnames(seurat_obj_DHX30_preference),
  colnames(DHX30_pref_usage)
)

cat("Matched cells:",
    length(DHX30_pref_common_cells), "\n")

# Reorder the usage matrix to Seurat cell order
DHX30_pref_usage_matched <- DHX30_pref_usage[
  ,
  DHX30_pref_common_cells,
  drop = FALSE
]

# ------------------------------------------------------------
# 2B. Add the individual usage values to Seurat metadata
# ------------------------------------------------------------

for (i in seq_len(nrow(DHX30_pref_usage_matched))) {
  
  feature_name <- paste0(
    DHX30_pref_names[i],
    "_preference_usage"
  )
  
  new_values <- setNames(
    as.numeric(DHX30_pref_usage_matched[i, ]),
    DHX30_pref_common_cells
  )
  
  seurat_obj_DHX30_preference[[feature_name]] <-
    new_values[colnames(seurat_obj_DHX30_preference)]
}

# Verify new columns
grep(
  "preference_usage",
  colnames(seurat_obj_DHX30_preference@meta.data),
  value = TRUE
)
# ============================================================
# 3. DOMINANT TSS CLASSIFICATION
# ============================================================

DHX30_pref_dominant <- data.frame(
  barcode = colnames(DHX30_pref_usage),
  t(DHX30_pref_usage),
  check.names = FALSE
)

# Rename the usage columns
colnames(DHX30_pref_dominant)[-1] <- DHX30_pref_names

# Identify the dominant TSS in each cell
DHX30_pref_dominant$dominant_TSS <- apply(
  DHX30_pref_usage,
  2,
  function(x) {
    
    if (all(is.na(x))) {
      return("No_DHX30_TSS_detected")
    }
    
    DHX30_pref_names[which.max(x)]
  }
)

# Add the maximum usage value
DHX30_pref_dominant$maximum_TSS_usage <- apply(
  DHX30_pref_usage,
  2,
  function(x) {
    
    if (all(is.na(x))) {
      return(NA_real_)
    }
    
    max(x, na.rm = TRUE)
  }
)

# Inspect
head(DHX30_pref_dominant)

table(
  DHX30_pref_dominant$dominant_TSS
)
# ============================================================
# 4. ADD SAMPLE AND CELL TYPE ANNOTATIONS
# ============================================================

DHX30_pref_metadata <- seurat_obj_DHX30_preference@meta.data %>%
  as.data.frame() %>%
  tibble::rownames_to_column("barcode") %>%
  dplyr::select(
    barcode,
    sample_id,
    celltype_final,
    DHX30_sample_group
  )

# Combine cell-level TSS usage and annotations
DHX30_pref_cell_table <- DHX30_pref_dominant %>%
  dplyr::left_join(
    DHX30_pref_metadata,
    by = "barcode"
  )

# Check
head(DHX30_pref_cell_table)

table(
  DHX30_pref_cell_table$DHX30_sample_group,
  DHX30_pref_cell_table$dominant_TSS
)
# ============================================================
# 5. DOMINANT TSS BY CANCER GROUP
# ============================================================

DHX30_pref_group_summary <- DHX30_pref_cell_table %>%
  dplyr::filter(
    dominant_TSS != "No_DHX30_TSS_detected"
  ) %>%
  dplyr::count(
    DHX30_sample_group,
    dominant_TSS,
    name = "number_of_cells"
  ) %>%
  dplyr::group_by(DHX30_sample_group) %>%
  dplyr::mutate(
    total_cells = sum(number_of_cells),
    percentage = 100 * number_of_cells / total_cells
  ) %>%
  dplyr::ungroup()

print(DHX30_pref_group_summary)
p_DHX30_pref_group <- ggplot(
  DHX30_pref_group_summary,
  aes(
    x = DHX30_sample_group,
    y = percentage,
    fill = dominant_TSS
  )
) +
  geom_col(
    position = "fill",
    width = 0.7
  ) +
  scale_y_continuous(
    labels = scales::percent_format()
  ) +
  labs(
    title = "DHX30 dominant TSS preference across cancer groups",
    x = "Cancer group",
    y = "Percentage of cells",
    fill = "Dominant TSS"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    ),
    plot.title = element_text(
      hjust = 0.5
    )
  )

p_DHX30_pref_group

ggsave(
  file.path(
    output_dir,
    "plots",
    "DHX30_dominant_TSS_by_cancer_group.png"
  ),
  p_DHX30_pref_group,
  width = 8,
  height = 6,
  dpi = 300
)
# ============================================================
# 10. SAMPLE-LEVEL TSS PREFERENCE
# ============================================================
DHX30_pref_usage_long <- DHX30_pref_usage_matched %>%
  as.data.frame() %>%
  tibble::rownames_to_column("TSS") %>%
  tidyr::pivot_longer(
    cols = -TSS,
    names_to = "barcode",
    values_to = "usage"
  ) %>%
  dplyr::left_join(
    DHX30_pref_metadata,
    by = "barcode"
  )
DHX30_pref_sample_summary <- DHX30_pref_usage_long %>%
  dplyr::filter(
    !is.na(usage),
    !is.na(sample_id)
  ) %>%
  dplyr::group_by(
    sample_id,
    DHX30_sample_group,
    TSS
  ) %>%
  dplyr::summarise(
    mean_usage = mean(usage, na.rm = TRUE),
    median_usage = median(usage, na.rm = TRUE),
    number_of_cells = dplyr::n(),
    .groups = "drop"
  )

print(DHX30_pref_sample_summary)
p_DHX30_sample_replicates <- ggplot(
  DHX30_pref_sample_summary,
  aes(
    x = DHX30_sample_group,
    y = mean_usage,
    color = DHX30_sample_group
  )
) +
  geom_point(
    size = 3,
    position = position_jitter(width = 0.08)
  ) +
  facet_wrap(~TSS, nrow = 1) +
  scale_y_continuous(
    labels = scales::percent_format()
  ) +
  labs(
    title = "DHX30 TSS usage across biological samples",
    x = "Cancer group",
    y = "Mean single-cell TSS usage per sample"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    )
  )

p_DHX30_sample_replicates

ggsave(
  file.path(
    output_dir,
    "plots",
    "DHX30_TSS_usage_sample_replicates.png"
  ),
  p_DHX30_sample_replicates,
  width = 12,
  height = 5,
  dpi = 300
)
# ============================================================
# 11. DOMINANT TSS PER SAMPLE
# ============================================================

DHX30_pref_sample_dominant <- DHX30_pref_cell_table %>%
  dplyr::filter(
    dominant_TSS != "No_DHX30_TSS_detected",
    !is.na(sample_id)
  ) %>%
  dplyr::count(
    sample_id,
    DHX30_sample_group,
    dominant_TSS,
    name = "number_of_cells"
  ) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(
    total_detected_cells = sum(number_of_cells),
    percentage = 100 * number_of_cells / total_detected_cells
  ) %>%
  dplyr::ungroup()

# Plot
p_DHX30_sample_dominant <- ggplot(
  DHX30_pref_sample_dominant,
  aes(
    x = sample_id,
    y = percentage,
    fill = dominant_TSS
  )
) +
  geom_col(
    width = 0.8
  ) +
  facet_grid(
    ~DHX30_sample_group,
    scales = "free_x",
    space = "free_x"
  ) +
  labs(
    title = "Dominant DHX30 TSS distribution in individual samples",
    x = "Sample",
    y = "Percentage of cells",
    fill = "Dominant TSS"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

p_DHX30_sample_dominant

ggsave(
  file.path(
    output_dir,
    "plots",
    "DHX30_dominant_TSS_per_sample.png"
  ),
  p_DHX30_sample_dominant,
  width = 12,
  height = 6,
  dpi = 300
)
# ============================================================
# 12. EXPORT TABLES
# ============================================================
DHX30_pref_celltype_summary <- DHX30_pref_cell_table %>%
  dplyr::filter(
    !is.na(celltype_final),
    !is.na(dominant_TSS)
  ) %>%
  dplyr::group_by(
    celltype_final,
    dominant_TSS
  ) %>%
  dplyr::summarise(
    number_of_cells = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::group_by(celltype_final) %>%
  dplyr::mutate(
    percentage = 100 * number_of_cells / sum(number_of_cells)
  ) %>%
  dplyr::ungroup()
DHX30_pref_table_dir <- file.path(output_dir, "tables")

write.csv(
  DHX30_pref_usage_long,
  file = file.path(
    DHX30_pref_table_dir,
    "DHX30_single_cell_TSS_usage_long.csv"
  ),
  row.names = FALSE
)
# Dominant TSS per cell
write.csv(
  DHX30_pref_cell_table,
  file.path(
    DHX30_pref_table_dir,
    "DHX30_dominant_TSS_per_cell.csv"
  ),
  row.names = FALSE
)

# Group-level dominant TSS
write.csv(
  DHX30_pref_group_summary,
  file.path(
    DHX30_pref_table_dir,
    "DHX30_dominant_TSS_by_cancer_group.csv"
  ),
  row.names = FALSE
)

# Cell-type dominant TSS
write.csv(
  DHX30_pref_celltype_summary,
  file.path(
    DHX30_pref_table_dir,
    "DHX30_dominant_TSS_by_celltype.csv"
  ),
  row.names = FALSE
)

# Sample-level usage
write.csv(
  DHX30_pref_sample_summary,
  file.path(
    DHX30_pref_table_dir,
    "DHX30_TSS_usage_per_sample.csv"
  ),
  row.names = FALSE
)

# Sample-level dominant TSS
write.csv(
  DHX30_pref_sample_dominant,
  file.path(
    DHX30_pref_table_dir,
    "DHX30_dominant_TSS_per_sample.csv"
  ),
  row.names = FALSE
)
# ============================================================
# 13. SAVE NEW OBJECTS
# ============================================================

DHX30_pref_object_dir <- file.path(
  output_dir,
  "objects"
)

saveRDS(
  DHX30_pref_usage,
  file.path(
    DHX30_pref_object_dir,
    "DHX30_single_cell_TSS_usage_matrix.rds"
  )
)

saveRDS(
  DHX30_pref_cell_table,
  file.path(
    DHX30_pref_object_dir,
    "DHX30_single_cell_TSS_preference_table.rds"
  )
)

saveRDS(
  seurat_obj_DHX30_preference,
  file.path(
    DHX30_pref_object_dir,
    "Seurat_DHX30_TSS_preference.rds"
  )
)

cat(
  "\nDHX30 single-cell TSS preference analysis completed.\n",
  "Results saved in:\n",
  file.path(output_dir, "single_cell_TSS_analysis"),
  "\n"
)


# ============================================================
# CREATE ONE ROW PER INDIVIDUAL CELL
# ============================================================

# Transpose usage matrix: cells become rows
DHX30_single_cell_table <- as.data.frame(
  t(DHX30_pref_usage_matched),
  check.names = FALSE
) %>%
  tibble::rownames_to_column("barcode")

# Add metadata using barcode matching
metadata_index <- match(
  DHX30_single_cell_table$barcode,
  DHX30_pref_metadata$barcode
)

DHX30_single_cell_table$sample_id <-
  DHX30_pref_metadata$sample_id[metadata_index]

DHX30_single_cell_table$celltype_final <-
  DHX30_pref_metadata$celltype_final[metadata_index]

DHX30_single_cell_table$DHX30_sample_group <-
  DHX30_pref_metadata$DHX30_sample_group[metadata_index]

# Add actual total TSS reads per cell
read_index <- match(
  DHX30_single_cell_table$barcode,
  names(DHX30_pref_total_reads)
)

DHX30_single_cell_table$total_DHX30_TSS_reads <-
  as.numeric(DHX30_pref_total_reads[read_index])

# Identify dominant TSS
usage_columns <- DHX30_pref_names

DHX30_single_cell_table$dominant_TSS <- apply(
  DHX30_single_cell_table[, usage_columns, drop = FALSE],
  1,
  function(x) {
    if (all(is.na(x))) {
      return("No_DHX30_TSS_detected")
    }
    usage_columns[which.max(x)]
  }
)

# Maximum relative TSS usage
DHX30_single_cell_table$maximum_TSS_usage <- apply(
  DHX30_single_cell_table[, usage_columns, drop = FALSE],
  1,
  function(x) {
    if (all(is.na(x))) {
      return(NA_real_)
    }
    max(x, na.rm = TRUE)
  }
)

# Check results
dim(DHX30_single_cell_table)
head(DHX30_single_cell_table)

table(DHX30_single_cell_table$dominant_TSS)

# ============================================================
# EXPORT TO YOUR TABLES FOLDER
# ============================================================

DHX30_pref_table_dir <-
  file.path(output_dir, "tables")

dir.create(
  DHX30_pref_table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  DHX30_single_cell_table,
  file.path(
    DHX30_pref_table_dir,
    "DHX30_USAGE_EVERY_INDIVIDUAL_CELL.csv"
  ),
  row.names = FALSE,
  na = "NA"
)

saveRDS(
  DHX30_single_cell_table,
  file.path(
    DHX30_pref_table_dir,
    "DHX30_USAGE_EVERY_INDIVIDUAL_CELL.rds"
  )
)

cat(
  "Individual-cell table saved successfully.\n",
  "Number of cells: ",
  nrow(DHX30_single_cell_table),
  "\n"
)

library(pheatmap)

# Extract individual-cell usage
DHX30_heatmap_matrix <- as.matrix(
  DHX30_single_cell_table[
    ,
    DHX30_pref_names,
    drop = FALSE
  ]
)

# Replace NA with zero for visualization only
DHX30_heatmap_matrix[is.na(DHX30_heatmap_matrix)] <- 0

# Cells with detected TSS reads only
detected_cells <- DHX30_single_cell_table$total_DHX30_TSS_reads > 0

DHX30_heatmap_detected <- DHX30_heatmap_matrix[
  detected_cells,
  ,
  drop = FALSE
]

# Transpose: TSS as rows, cells as columns
DHX30_heatmap_detected <- t(DHX30_heatmap_detected)

# Plot
pheatmap(
  DHX30_heatmap_detected,
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  show_colnames = FALSE,
  fontsize_row = 12,
  color = colorRampPalette(
    c("white", "orange", "red")
  )(100),
  main = "DHX30 alternative TSS usage in individual cells",
  filename = file.path(
    DHX30_pref_table_dir,
    "DHX30_individual_cell_TSS_heatmap.png"
  ),
  width = 12,
  height = 5
)

DHX30_TSS_by_celltype <- DHX30_single_cell_table %>%
  dplyr::count(
    celltype_final,
    dominant_TSS,
    name = "number_of_cells"
  ) %>%
  dplyr::group_by(celltype_final) %>%
  dplyr::mutate(
    percentage = 100 * number_of_cells / sum(number_of_cells)
  ) %>%
  dplyr::ungroup()

library(ggplot2)

ggplot(DHX30_TSS_by_celltype,
       aes(x = celltype_final, y = percentage, fill = dominant_TSS)) +
  geom_col() +
  labs(
    title = "Dominant DHX30 TSS usage by cell type",
    x = "Cell type",
    y = "Cells (%)",
    fill = "Dominant TSS"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
DHX30_TSS_celltype_plot <- ggplot(
  DHX30_TSS_by_celltype,
  aes(x = celltype_final, y = percentage, fill = dominant_TSS)
) +
  geom_col() +
  labs(
    title = "Dominant DHX30 TSS usage by cell type",
    x = "Cell type",
    y = "Cells (%)",
    fill = "Dominant TSS"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# Save plot
ggsave(
  filename = file.path(
    DHX30_pref_table_dir,
    "DHX30_TSS_preference_by_celltype.png"
  ),
  plot = DHX30_TSS_celltype_plot,
  width = 10,
  height = 7,
  dpi = 300
)
p_TSS1_UMAP <- FeaturePlot(
  seurat_obj_DHX30_preference,
  features = "DHX30_TSS_1_preference_usage",
  reduction = "umap_harmony",
  split.by = "DHX30_sample_group",
  order = TRUE,
  pt.size = 0.4,
  cols = c("grey90", "red"),
  keep.scale = "all"
) &
  scale_colour_gradient(
    low = "grey90",
    high = "red",
    na.value = "grey70"
  ) &
  theme_classic()

p_TSS1_UMAP
ggsave(
  file.path(
    output_dir,
    "plots",
    "DHX30_TSS1_UMAP_by_condition_all_cells.png"
  ),
  plot = p_TSS1_UMAP,
  width = 15,
  height = 6,
  dpi = 300
)
##tss2
p_TSS2_UMAP <- FeaturePlot(
  seurat_obj_DHX30_preference,
  features = "DHX30_TSS_2_preference_usage",
  reduction = "umap_harmony",
  split.by = "DHX30_sample_group",
  order = TRUE,
  pt.size = 0.4,
  cols = c("grey90", "red"),
  keep.scale = "all"
) &
  scale_colour_gradient(
    low = "grey90",
    high = "red",
    na.value = "grey70"
  ) &
  theme_classic()

p_TSS2_UMAP

ggsave(
  file.path(
    output_dir,
    "plots",
    "DHX30_TSS2_UMAP_by_condition_all_cells.png"
  ),
  plot = p_TSS2_UMAP,
  width = 15,
  height = 6,
  dpi = 300
)
##Tss3
p_TSS3_UMAP <- FeaturePlot(
  seurat_obj_DHX30_preference,
  features = "DHX30_TSS_3_preference_usage",
  reduction = "umap_harmony",
  split.by = "DHX30_sample_group",
  order = TRUE,
  pt.size = 0.4,
  cols = c("grey90", "red"),
  keep.scale = "all"
) &
  scale_colour_gradient(
    low = "grey90",
    high = "red",
    na.value = "grey70"
  ) &
  theme_classic()

p_TSS3_UMAP

ggsave(
  file.path(
    output_dir,
    "plots",
    "DHX30_TSS3_UMAP_by_condition_all_cells.png"
  ),
  plot = p_TSS3_UMAP,
  width = 15,
  height = 6,
  dpi = 300
)

## i need to check the iniatial naming of the tss
DHX30_TSS_mapping <- read.csv(
  file.path(
    output_dir,
    "tables",
    "DHX30_TSS_feature_name_mapping.csv"
  )
)

print(DHX30_TSS_mapping)

# Extract individual TSS usage from Seurat metadata
tss1 <- seurat_obj_DHX30_preference$DHX30_TSS_1_preference_usage
tss2 <- seurat_obj_DHX30_preference$DHX30_TSS_2_preference_usage
tss3 <- seurat_obj_DHX30_preference$DHX30_TSS_3_preference_usage

# Combine the two putative cytoplasmic TSS clusters
cytoplasmic_usage <- rowSums(
  cbind(tss1, tss2),
  na.rm = TRUE
)

# Preserve NA for cells with no DHX30 TSS detected
cytoplasmic_usage[is.na(tss1) & is.na(tss2)] <- NA_real_

# Mitochondrial promoter usage
mitochondrial_usage <- tss3

# Add both measurements to Seurat metadata
seurat_obj_DHX30_preference$DHX30_cytoplasmic_promoter_usage <-
  cytoplasmic_usage

seurat_obj_DHX30_preference$DHX30_mitochondrial_promoter_usage <-
  mitochondrial_usage

# Check
summary(seurat_obj_DHX30_preference$DHX30_cytoplasmic_promoter_usage)
summary(seurat_obj_DHX30_preference$DHX30_mitochondrial_promoter_usage)
p_cytoplasmic_UMAP <- FeaturePlot(
  seurat_obj_DHX30_preference,
  features = "DHX30_cytoplasmic_promoter_usage",
  reduction = "umap_harmony",
  split.by = "DHX30_sample_group",
  order = TRUE,
  pt.size = 0.4,
  cols = c("grey90", "red"),
  keep.scale = "all"
) &
  scale_colour_gradient(
    low = "grey90",
    high = "red",
    na.value = "grey70"
  ) &
  theme_classic()

p_cytoplasmic_UMAP

ggsave(
  file.path(
    output_dir,
    "plots",
    "DHX30_putative_cytoplasmic_promoter_UMAP.png"
  ),
  p_cytoplasmic_UMAP,
  width = 15,
  height = 6,
  dpi = 300
)


p_mitochondrial_UMAP <- FeaturePlot(
  seurat_obj_DHX30_preference,
  features = "DHX30_mitochondrial_promoter_usage",
  reduction = "umap_harmony",
  split.by = "DHX30_sample_group",
  order = TRUE,
  pt.size = 0.4,
  cols = c("grey90", "red"),
  keep.scale = "all"
) &
  scale_colour_gradient(
    low = "grey90",
    high = "red",
    na.value = "grey70"
  ) &
  theme_classic()

p_mitochondrial_UMAP

ggsave(
  file.path(
    output_dir,
    "plots",
    "DHX30_putative_mitochondrial_promoter_UMAP.png"
  ),
  p_mitochondrial_UMAP,
  width = 15,
  height = 6,
  dpi = 300
)

saveRDS(DHX30_pref_counts, file.path(output_dir, "objects", "DHX30_pref_counts.rds"))
