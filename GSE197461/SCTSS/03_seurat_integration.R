# Requires quantification and differential usage in the same session.
# Raw counts are stored in the assay; relative usage remains in metadata.
############################ 18. CALCULATE PER-CELL TSS USAGE ###################
# Extract the combined TSS count matrix
DHX30_TSS_counts <- Quantified_DHX30_TSS_combined$TSS_count_matrix

# Check that it was created
class(DHX30_TSS_counts)
dim(DHX30_TSS_counts)
head(rownames(DHX30_TSS_counts))
head(colnames(DHX30_TSS_counts))
DHX30_TSS_usage <- sweep(
  TSS_DHX30_counts,
  2,
  pmax(colSums(TSS_DHX30_counts), 1),
  FUN = "/"
)

# Cells with no DHX30 TSS counts should have NA usage rather than
# incorrectly being assigned zero usage for every TSS.

zero_count_cells <- colSums(TSS_DHX30_counts) == 0

DHX30_TSS_usage[, zero_count_cells] <- NA_real_

# Verify that nonzero cells sum to 1.
usage_sums <- colSums(
  DHX30_TSS_usage,
  na.rm = TRUE
)

if (any(
  abs(usage_sums[!zero_count_cells] - 1) > 1e-6
)) {
  stop("Per-cell TSS proportions do not sum to 1.")
}

saveRDS(
  DHX30_TSS_usage,
  file.path(
    output_dir,
    "objects",
    "DHX30_TSS_usage_matrix.rds"
  )
)


############################ 19. RENAME FEATURES FOR VISUALIZATION #############

# Preserve the original genomic feature names for statistical analyses.
# Create separate readable names for Seurat visualization.

DHX30_TSS_display_names <- paste0(
  "DHX30_TSS_",
  seq_len(nrow(DHX30_TSS_counts))
)

names(DHX30_TSS_display_names) <- rownames(DHX30_TSS_counts)

TSS_counts_display <- TSS_DHX30_counts
TSS_usage_display <- DHX30_TSS_usage

rownames(TSS_counts_display) <- DHX30_TSS_display_names
rownames(TSS_usage_display) <- DHX30_TSS_display_names

write.csv(
  data.frame(
    original_feature = names(DHX30_TSS_display_names),
    display_name = unname(DHX30_TSS_display_names)
  ),
  file.path(
    output_dir,
    "tables",
    "DHX30_TSS_feature_name_mapping.csv"
  ),
  row.names = FALSE
)


############################ 20. ALIGN TSS MATRIX TO SEURAT CELLS ################

# Build the mapping between standardized scTSS barcodes and original
# Seurat cell names using sampleID + barcode.

# ============================================================
# MATCH scTSS CELLS WITH SEURAT CELLS
# ============================================================

seurat_cells <- colnames(all_samples_anno)
scTSS_cells <- colnames(DHX30_TSS_counts)

# Find matching cells
common_cells <- intersect(seurat_cells, scTSS_cells)

cat("Seurat cells:", length(seurat_cells), "\n")
cat("scTSS cells:", length(scTSS_cells), "\n")
cat("Matching cells:", length(common_cells), "\n")

if (length(common_cells) == 0) {
  stop("No matching cells found.")
}

# Match usage matrix to Seurat cells
TSS_usage_matched <- DHX30_TSS_usage[
  ,
  common_cells,
  drop = FALSE
]

# Reorder cells to exactly match Seurat order
TSS_usage_matched <- TSS_usage_matched[
  ,
  seurat_cells[seurat_cells %in% common_cells],
  drop = FALSE
]

# Verify matching
stopifnot(
  identical(
    colnames(TSS_usage_matched),
    seurat_cells[seurat_cells %in% common_cells]
  )
)

cat("Successfully matched", ncol(TSS_usage_matched), "cells.\n")

############################ 21. ADD TSS ASSAY TO SEURAT #########################

# Preserve the original Seurat object and its existing Harmony UMAP.
# Add a new assay containing the DHX30 TSS count matrix.

stopifnot(all(colnames(seurat_obj) %in% colnames(TSS_counts_display)))
seurat_obj[["DHX30_TSS"]] <- CreateAssayObject(
  counts = TSS_counts_display[, colnames(seurat_obj), drop = FALSE]
)

# Add per-cell usage as metadata.
# These are relative proportions, not normalized RNA expression.

usage_metadata <- as.data.frame(
  t(TSS_usage_matched)
)

usage_metadata <- usage_metadata[
  ,
  ,
  drop = FALSE
]

colnames(usage_metadata) <- paste0(
  colnames(usage_metadata),
  "_usage"
)

seurat_obj <- AddMetaData(
  seurat_obj,
  metadata = usage_metadata
)

# Add the sample group metadata.
seurat_obj$DHX30_sample_group <- unname(
  group_map[as.character(seurat_obj$sample_id)]
)

saveRDS(
  seurat_obj,
  file.path(
    output_dir,
    "objects",
    "Seurat_with_DHX30_TSS.rds"
  )
)


############################ 22. FEATURE PLOTS ON ORIGINAL HARMONY UMAP #########

# The reduction is explicitly set to umap_harmony.
# No new UMAP is calculated.

for (feature in rownames(TSS_usage_matched)) {
  
  p <- FeaturePlot(
    seurat_obj,
    features = feature,
    reduction = "umap_harmony",
    order = TRUE,
    pt.size = 0.3
  ) +
    ggtitle(
      paste(
        feature,
        "usage on original Harmony UMAP"
      )
    ) +
    theme_classic()
  
  ggsave(
    file.path(
      output_dir,
      "plots",
      paste0(
        feature,
        "_Harmony_UMAP.png"
      )
    ),
    p,
    width = 8,
    height = 6,
    dpi = 300
  )
}


############################ 23. COMBINED TSS USAGE UMAP #########################

for (feature in rownames(TSS_usage_matched)) {
  
  metadata_feature <- paste0(
    feature,
    "_usage"
  )
  
  p <- FeaturePlot(
    seurat_obj,
    features = metadata_feature,
    reduction = "umap_harmony",
    order = TRUE,
    pt.size = 0.3
  ) +
    ggtitle(
      paste(
        feature,
        "relative usage on Harmony UMAP"
      )
    ) +
    theme_classic()
  
  ggsave(
    file.path(
      output_dir,
      "plots",
      paste0(
        feature,
        "_relative_usage_Harmony_UMAP.png"
      )
    ),
    p,
    width = 8,
    height = 6,
    dpi = 300
  )
}


############################ 24. TSS USAGE BY CELL TYPE ##########################

# Use the existing celltype metadata.

for (feature in rownames(TSS_usage_matched)) {
  
  metadata_feature <- paste0(
    feature,
    "_usage"
  )
  
  p <- VlnPlot(
    seurat_obj,
    features = metadata_feature,
    group.by = "celltype",
    pt.size = 0
  ) +
    ggtitle(
      paste(
        feature,
        "usage by cell type"
      )
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )
  
  ggsave(
    file.path(
      output_dir,
      "plots",
      paste0(
        feature,
        "_usage_by_celltype.png"
      )
    ),
    p,
    width = 10,
    height = 6,
    dpi = 300
  )
}


############################ 25. TSS USAGE BY DISEASE GROUP ######################

for (feature in rownames(TSS_usage_matched)) {
  
  metadata_feature <- paste0(
    feature,
    "_usage"
  )
  
  p <- VlnPlot(
    seurat_obj,
    features = metadata_feature,
    group.by = "DHX30_sample_group",
    pt.size = 0
  ) +
    ggtitle(
      paste(
        feature,
        "usage by disease group"
      )
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        angle = 30,
        hjust = 1
      )
    )
  
  ggsave(
    file.path(
      output_dir,
      "plots",
      paste0(
        feature,
        "_usage_by_disease_group.png"
      )
    ),
    p,
    width = 9,
    height = 6,
    dpi = 300
  )
}


############################ 26. SAMPLE-LEVEL TSS USAGE ##########################

sample_level_usage <- as.data.frame(
  t(TSS_usage_display)
)

sample_level_usage$barcode <- rownames(
  sample_level_usage
)

sample_level_usage$sampleID <- DHX30_col_meta$sampleID[
  match(
    rownames(sample_level_usage),
    colnames(TSS_usage_display)
  )
]

sample_level_usage$condition <- DHX30_col_meta$condition[
  match(
    rownames(sample_level_usage),
    colnames(TSS_usage_display)
  )
]

sample_level_summary <- sample_level_usage %>%
  group_by(
    sampleID,
    condition
  ) %>%
  summarise(
    across(
      all_of(DHX30_TSS_display_names),
      ~ mean(.x, na.rm = TRUE)
    ),
    cells_with_TSS = sum(
      rowSums(
        TSS_DHX30_counts[
          ,
          match(
            barcode,
            colnames(TSS_DHX30_counts)
          ),
          drop = FALSE
        ]
      ) > 0
    ),
    .groups = "drop"
  )

write.csv(
  sample_level_summary,
  file.path(
    output_dir,
    "tables",
    "DHX30_TSS_sample_level_usage.csv"
  ),
  row.names = FALSE
)


############################ 27. PLOT SAMPLE-LEVEL USAGE #########################

sample_usage_long <- sample_level_summary %>%
  pivot_longer(
    cols = all_of(DHX30_TSS_display_names),
    names_to = "TSS",
    values_to = "mean_usage"
  )

p_sample_usage <- ggplot(
  sample_usage_long,
  aes(
    x = sampleID,
    y = mean_usage,
    fill = TSS
  )
) +
  geom_col() +
  facet_wrap(
    ~ condition,
    scales = "free_x"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  ) +
  labs(
    title = "Mean DHX30 TSS usage by sample",
    x = "Sample",
    y = "Mean per-cell relative TSS usage",
    fill = "TSS"
  )

ggsave(
  file.path(
    output_dir,
    "plots",
    "DHX30_TSS_sample_level_usage.png"
  ),
  p_sample_usage,
  width = 11,
  height = 6,
  dpi = 300
)


############################ 28. CELL-TYPE SAMPLE SUMMARY #######################
# Check that cell names are aligned
stopifnot(
  identical(
    colnames(TSS_usage_matched),
    colnames(seurat_obj)
  )
)

# Add TSS usage proportions to Seurat metadata
for (i in seq_len(nrow(TSS_usage_matched))) {
  
  metadata_name <- paste0(
    DHX30_TSS_display_names[i],
    "_usage"
  )
  
  seurat_obj[[metadata_name]] <- as.numeric(
    TSS_usage_matched[i, ]
  )
}

# Verify
grep(
  "DHX30_TSS",
  colnames(seurat_obj@meta.data),
  value = TRUE
)

DHX30_usage_table <- seurat_obj@meta.data %>%
  as.data.frame() %>%
  dplyr::mutate(
    barcode = rownames(seurat_obj@meta.data)
  ) %>%
  dplyr::select(
    barcode,
    sample_id,
    celltype_final,
    DHX30_sample_group,
    dplyr::all_of(
      paste0(DHX30_TSS_display_names, "_usage")
    )
  )

head(DHX30_usage_table)

write.csv(
  DHX30_usage_table,
  file = file.path(
    output_dir,
    "tables",
    "DHX30_TSS_usage_per_cell.csv"
  ),
  row.names = FALSE
)


############################ 29. SAVE FINAL OBJECTS #############################

saveRDS(
  TSS_DHX30_counts,
  file.path(
    output_dir,
    "objects",
    "DHX30_TSS_counts_original_feature_names.rds"
  )
)

saveRDS(
  DHX30_TSS_usage,
  file.path(
    output_dir,
    "objects",
    "DHX30_TSS_usage_original_feature_names.rds"
  )
)

saveRDS(
  DHX30_DU_overall,
  file.path(
    output_dir,
    "objects",
    "DHX30_DU_overall.rds"
  )
)

saveRDS(
  DHX30_DU_pairwise,
  file.path(
    output_dir,
    "objects",
    "DHX30_DU_pairwise.rds"
  )
)

saveRDS(
  DHX30_single_cell_GLMM,
  file.path(
    output_dir,
    "objects",
    "DHX30_single_cell_GLMM.rds"
  )
)

saveRDS(
  seurat_obj,
  file.path(
    output_dir,
    "objects",
    "Seurat_with_DHX30_TSS_final.rds"
  )
)


############################ 30. FINISHED #######################################

message("--------------------------------------------------")
message("DHX30 TSS WORKFLOW COMPLETED")
message("--------------------------------------------------")

message(
  "Results saved in: ",
  output_dir
)

message(
  "Number of TSS clusters: ",
  nrow(TSS_DHX30_counts)
)

message(
  "Number of quantified cells: ",
  ncol(TSS_DHX30_counts)
)

message(
  "Original Harmony UMAP preserved: ",
  "umap_harmony"
)

message("--------------------------------------------------")
# ============================================================
