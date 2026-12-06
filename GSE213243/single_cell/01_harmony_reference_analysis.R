# ============================================================
# DHX30 REFERENCE-GUIDED ANALYSIS
# Ovarian cancer-associated PBMCs
# Baseline vs After chemotherapy
# ============================================================

library(Seurat)
library(harmony)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

set.seed(123)

# ============================================================
# 1. DIRECTORIES
# ============================================================

source("config.R")

OUT_DIR <- file.path(BASE_DIR, "FINAL_PBMC_ANALYSIS")

FIG_DIR <- file.path(OUT_DIR, "Figures")
TAB_DIR <- file.path(OUT_DIR, "Tables")
OBJ_DIR <- file.path(OUT_DIR, "Objects")

for (d in c(OUT_DIR, FIG_DIR, TAB_DIR, OBJ_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

MIN_CELLS <- 30

# Function to save figures

save_figure <- function(plot, filename, width, height) {
  
  ggsave(
    file.path(FIG_DIR, paste0(filename, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )
  
  ggsave(
    file.path(FIG_DIR, paste0(filename, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
}

# ============================================================
# 2. LOAD REFERENCE-GUIDED DHX30 COUNTS
# ============================================================

COUNT_FILE <- file.path(
  BASE_DIR,
  "02_OVCA_PBMC_cell_level_region_counts.csv"
)

stopifnot(file.exists(COUNT_FILE))

region_counts <- read.csv(
  COUNT_FILE,
  stringsAsFactors = FALSE
)

required_columns <- c(
  "sample",
  "barcode",
  "seurat_cell",
  "celltype",
  "upstream",
  "internal"
)

stopifnot(
  all(required_columns %in% colnames(region_counts))
)

# ============================================================
# 3. SELECT ONLY THE TWO PBMC SAMPLES
# ============================================================

# Exclude tumour and ascites.
# Retain all cell types belonging to the PBMC samples.

pbmc_counts <- region_counts %>%
  filter(
    sample %in% c(
      "PBMC_baseline",
      "PBMC_later"
    )
  ) %>%
  mutate(
    condition = factor(
      sample,
      levels = c(
        "PBMC_baseline",
        "PBMC_later"
      ),
      labels = c(
        "Baseline",
        "After chemotherapy"
      )
    )
  )

# Quality control

stopifnot(
  nrow(pbmc_counts) > 0,
  anyDuplicated(pbmc_counts$seurat_cell) == 0,
  !anyNA(pbmc_counts$upstream),
  !anyNA(pbmc_counts$internal),
  !anyNA(pbmc_counts$celltype),
  all(pbmc_counts$upstream >= 0),
  all(pbmc_counts$internal >= 0)
)

cat("\nPBMC sample composition:\n")

print(table(pbmc_counts$condition))

cat(
  "\nTotal number of PBMC cells:",
  nrow(pbmc_counts), "\n"
)

print(table(
  pbmc_counts$celltype,
  pbmc_counts$condition
))

write.csv(
  pbmc_counts,
  file.path(TAB_DIR, "01_PBMC_regional_counts.csv"),
  row.names = FALSE
)

# ============================================================
# 4. SUBSET THE ORIGINAL SEURAT OBJECT
# ============================================================

# Assumes the original Seurat object is loaded as pbmc.
# It may contain all four samples or only the PBMC samples.

pbmc <- readRDS(ANNOTATED_RDS)
stopifnot(inherits(pbmc, "Seurat"))

matched_cells <- intersect(
  pbmc_counts$seurat_cell,
  colnames(pbmc)
)

cat(
  "\nExpected PBMC cells:",
  nrow(pbmc_counts), "\n"
)

cat(
  "Matched Seurat cells:",
  length(matched_cells), "\n"
)

stopifnot(
  length(matched_cells) == nrow(pbmc_counts)
)

pbmc_only <- subset(
  pbmc,
  cells = matched_cells
)

# Match cells to regional counts

idx <- match(
  colnames(pbmc_only),
  pbmc_counts$seurat_cell
)

stopifnot(!anyNA(idx))

# Add metadata

pbmc_only$PBMC_sample <- pbmc_counts$sample[idx]

pbmc_only$PBMC_celltype <- pbmc_counts$celltype[idx]

pbmc_only$condition <- pbmc_counts$condition[idx]

pbmc_only$TSS1_reference <- pbmc_counts$upstream[idx]

pbmc_only$TSS2_reference <- pbmc_counts$internal[idx]

pbmc_only$DHX30_any_region <- (
  pbmc_only$TSS1_reference > 0 |
    pbmc_only$TSS2_reference > 0
)

print(table(pbmc_only$condition))

print(table(pbmc_only$PBMC_celltype))

print(dim(pbmc_only))

# ============================================================
# 5. REBUILD PCA, HARMONY AND UMAP
# ============================================================

DefaultAssay(pbmc_only) <- "RNA"

# Join RNA layers for Seurat v5

if (inherits(pbmc_only[["RNA"]], "Assay5")) {
  
  pbmc_only <- JoinLayers(
    pbmc_only,
    assay = "RNA"
  )
}

# Normalisation

pbmc_only <- NormalizeData(
  pbmc_only,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

# Highly variable genes

pbmc_only <- FindVariableFeatures(
  pbmc_only,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)

# Scaling

pbmc_only <- ScaleData(
  pbmc_only,
  features = VariableFeatures(pbmc_only),
  verbose = FALSE
)

# PCA

pbmc_only <- RunPCA(
  pbmc_only,
  features = VariableFeatures(pbmc_only),
  npcs = 30,
  seed.use = 123,
  verbose = FALSE
)

N_DIMS <- min(
  30,
  ncol(Embeddings(pbmc_only, "pca"))
)

# Unintegrated UMAP

pbmc_only <- RunUMAP(
  pbmc_only,
  reduction = "pca",
  dims = seq_len(N_DIMS),
  reduction.name = "umap_pca_pbmc",
  reduction.key = "UMAPPCA_",
  seed.use = 123
)

# Harmony integration using only the two PBMC samples

pbmc_only <- harmony::RunHarmony(
  pbmc_only,
  group.by.vars = "PBMC_sample",
  reduction.use = "pca",
  dims.use = seq_len(N_DIMS),
  reduction.save = "harmony_pbmc"
)

# PBMC-only integrated UMAP

pbmc_only <- RunUMAP(
  pbmc_only,
  reduction = "harmony_pbmc",
  dims = seq_len(N_DIMS),
  reduction.name = "umap_pbmc",
  reduction.key = "UMAPPBMC_",
  seed.use = 123
)

# Save the rebuilt object

saveRDS(
  pbmc_only,
  file.path(OBJ_DIR, "OVCA_PBMC_only_DHX30.rds")
)

# ============================================================
# 6. ORIGINAL CELL-TYPE ANNOTATION UMAP
# ============================================================

p_annotation <- DimPlot(
  pbmc_only,
  reduction = "umap_pbmc",
  group.by = "PBMC_celltype",
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  pt.size = 0.4
) +
  ggtitle("Cell-type annotation of ovarian PBMCs") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.title = element_blank()
  )

print(p_annotation)

save_figure(
  p_annotation,
  "01_PBMC_celltype_annotation",
  width = 13,
  height = 9
)

# ============================================================
# 7. UMAP COLOURED BY SAMPLING CONDITION
# ============================================================

condition_colours <- c(
  "Baseline" = "#4DBBD5",
  "After chemotherapy" = "#E64B35"
)

p_sample <- DimPlot(
  pbmc_only,
  reduction = "umap_pbmc",
  group.by = "condition",
  pt.size = 0.4,
  shuffle = TRUE,
  cols = condition_colours
) +
  ggtitle("Distribution of ovarian PBMC samples") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.title = element_blank()
  )

print(p_sample)

save_figure(
  p_sample,
  "02_PBMC_sample_distribution",
  width = 9,
  height = 7
)

# ============================================================
# 8. ANNOTATED UMAP SPLIT BY CONDITION
# ============================================================

p_annotation_split <- DimPlot(
  pbmc_only,
  reduction = "umap_pbmc",
  group.by = "PBMC_celltype",
  split.by = "condition",
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  pt.size = 0.4,
  ncol = 2
) &
  theme_classic(base_size = 12) &
  theme(
    legend.title = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    )
  )

print(p_annotation_split)

save_figure(
  p_annotation_split,
  "03_PBMC_celltype_annotation_split",
  width = 17,
  height = 8
)

# ============================================================
# 9. DHX30 UPSTREAM AND INTERNAL REFERENCE-REGION UMAP
# ============================================================

emb <- as.data.frame(
  Embeddings(pbmc_only, "umap_pbmc")
)

colnames(emb) <- c("UMAP_1", "UMAP_2")

emb$seurat_cell <- rownames(emb)

umap_data <- emb %>%
  left_join(
    pbmc_counts,
    by = "seurat_cell"
  ) %>%
  pivot_longer(
    cols = c(upstream, internal),
    names_to = "region",
    values_to = "regional_UMI"
  ) %>%
  mutate(
    region = factor(
      region,
      levels = c("upstream", "internal"),
      labels = c(
        "TSS1 - Upstream reference",
        "TSS2 - Internal reference"
      )
    )
  )

stopifnot(
  nrow(umap_data) == 2 * ncol(pbmc_only),
  !anyNA(umap_data$regional_UMI)
)

p_umap <- ggplot(
  umap_data,
  aes(x = UMAP_1, y = UMAP_2)
) +
  
  geom_point(
    colour = "grey85",
    size = 0.35
  ) +
  
  geom_point(
    data = umap_data %>%
      filter(regional_UMI > 0) %>%
      arrange(regional_UMI),
    
    aes(colour = regional_UMI),
    size = 0.9
  ) +
  
  facet_grid(region ~ condition) +
  
  scale_colour_gradient(
    low = "#FDB863",
    high = "#B2182B",
    name = "Regional\nCB-UMIs"
  ) +
  
  coord_equal() +
  
  theme_classic(base_size = 13) +
  
  labs(
    title = "DHX30 reference-region coverage",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    
    strip.background = element_rect(
      fill = "grey95",
      colour = NA
    ),
    
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    
    legend.position = "right"
  )

print(p_umap)

save_figure(
  p_umap,
  "04_DHX30_reference_region_UMAP",
  width = 12,
  height = 10
)

# ============================================================
# 10. OVERALL DHX30 REGIONAL DETECTION
# ============================================================

sample_summary <- pbmc_counts %>%
  group_by(condition) %>%
  summarise(
    
    total_cells = n(),
    
    upstream_counts = sum(upstream),
    
    internal_counts = sum(internal),
    
    upstream_positive = sum(upstream > 0),
    
    internal_positive = sum(internal > 0),
    
    upstream_only = sum(
      upstream > 0 & internal == 0
    ),
    
    internal_only = sum(
      internal > 0 & upstream == 0
    ),
    
    both_positive = sum(
      upstream > 0 & internal > 0
    ),
    
    any_positive = sum(
      upstream > 0 | internal > 0
    ),
    
    upstream_pct = 100 * mean(upstream > 0),
    
    internal_pct = 100 * mean(internal > 0),
    
    any_region_pct = 100 * mean(
      upstream > 0 | internal > 0
    ),
    
    difference_pct = internal_pct - upstream_pct,
    
    .groups = "drop"
  )

print(sample_summary, width = Inf)

write.csv(
  sample_summary,
  file.path(TAB_DIR, "02_DHX30_sample_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 11. EXACT MCNEMAR TEST FUNCTION
# ============================================================

mcnemar_exact <- function(upstream, internal) {
  
  keep <- complete.cases(upstream, internal)
  
  u <- upstream[keep] > 0
  i <- internal[keep] > 0
  
  upstream_only <- sum(u & !i)
  internal_only <- sum(i & !u)
  
  discordant <- upstream_only + internal_only
  
  p_value <- if (discordant > 0) {
    
    binom.test(
      internal_only,
      discordant,
      p = 0.5
    )$p.value
    
  } else {
    NA_real_
  }
  
  data.frame(
    
    total_cells = length(u),
    
    upstream_positive = sum(u),
    
    internal_positive = sum(i),
    
    upstream_only = upstream_only,
    
    internal_only = internal_only,
    
    both_positive = sum(u & i),
    
    discordant_cells = discordant,
    
    upstream_pct = 100 * mean(u),
    
    internal_pct = 100 * mean(i),
    
    difference_pct = 100 * (mean(i) - mean(u)),
    
    p_value = p_value
  )
}

# ============================================================
# 12. SAMPLE-LEVEL STATISTICAL ANALYSIS
# ============================================================

sample_results <- pbmc_counts %>%
  group_by(condition) %>%
  group_modify(
    ~ mcnemar_exact(
      .x$upstream,
      .x$internal
    )
  ) %>%
  ungroup() %>%
  mutate(
    p_adjusted = p.adjust(
      p_value,
      method = "BH"
    )
  )

print(sample_results, width = Inf)

write.csv(
  sample_results,
  file.path(TAB_DIR, "03_DHX30_sample_statistics.csv"),
  row.names = FALSE
)

# ============================================================
# 13. CELL-TYPE-SPECIFIC STATISTICAL ANALYSIS
# ============================================================

celltype_results <- pbmc_counts %>%
  group_by(condition, celltype) %>%
  summarise(
    
    total_cells = n(),
    
    upstream_positive = sum(upstream > 0),
    
    internal_positive = sum(internal > 0),
    
    upstream_only = sum(
      upstream > 0 & internal == 0
    ),
    
    internal_only = sum(
      internal > 0 & upstream == 0
    ),
    
    both_positive = sum(
      upstream > 0 & internal > 0
    ),
    
    upstream_pct = 100 * mean(upstream > 0),
    
    internal_pct = 100 * mean(internal > 0),
    
    .groups = "drop"
    
  ) %>%
  rowwise() %>%
  mutate(
    
    discordant_cells = upstream_only + internal_only,
    
    p_value = if (
      total_cells >= MIN_CELLS &&
      discordant_cells > 0
    ) {
      
      binom.test(
        internal_only,
        discordant_cells,
        p = 0.5
      )$p.value
      
    } else {
      NA_real_
    },
    
    difference_pct = internal_pct - upstream_pct
    
  ) %>%
  ungroup() %>%
  mutate(
    
    p_adjusted = p.adjust(
      p_value,
      method = "BH"
    ),
    
    significance = case_when(
      is.na(p_adjusted) ~ "NT",
      p_adjusted < 0.001 ~ "***",
      p_adjusted < 0.01 ~ "**",
      p_adjusted < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

print(celltype_results, n = Inf, width = Inf)

write.csv(
  celltype_results,
  file.path(TAB_DIR, "04_DHX30_celltype_statistics.csv"),
  row.names = FALSE
)

# Extract statistically significant cell populations

significant_celltypes <- celltype_results %>%
  filter(
    !is.na(p_adjusted),
    p_adjusted < 0.05
  ) %>%
  arrange(condition, p_adjusted)

print(significant_celltypes, n = Inf, width = Inf)

write.csv(
  significant_celltypes,
  file.path(TAB_DIR, "05_DHX30_significant_celltypes.csv"),
  row.names = FALSE
)

# ============================================================
# 14. BAR PLOT WITH STATISTICAL SIGNIFICANCE
# ============================================================

plot_data <- celltype_results %>%
  filter(total_cells >= MIN_CELLS) %>%
  pivot_longer(
    cols = c(upstream_pct, internal_pct),
    names_to = "region",
    values_to = "percentage"
  ) %>%
  mutate(
    region = factor(
      region,
      levels = c(
        "upstream_pct",
        "internal_pct"
      ),
      labels = c(
        "Upstream",
        "Internal"
      )
    )
  )

annotations <- celltype_results %>%
  filter(
    !is.na(p_adjusted),
    p_adjusted < 0.05
  ) %>%
  mutate(
    position = pmax(
      upstream_pct,
      internal_pct
    ) + 0.2
  )

p_bar <- ggplot(
  plot_data,
  aes(
    x = percentage,
    y = celltype,
    fill = region
  )
) +
  
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  
  geom_text(
    data = annotations,
    
    aes(
      x = position,
      y = celltype,
      label = significance
    ),
    
    inherit.aes = FALSE,
    size = 4,
    hjust = 0
  ) +
  
  facet_wrap(
    ~condition,
    ncol = 1
  ) +
  
  scale_fill_manual(
    values = c(
      "Upstream" = "#F8766D",
      "Internal" = "#00BFC4"
    )
  ) +
  
  scale_x_continuous(
    expand = expansion(
      mult = c(0, 0.15)
    )
  ) +
  
  theme_bw(base_size = 12) +
  
  labs(
    title = "DHX30 reference-region coverage in ovarian PBMCs",
    
    x = "Cells with regional CB-UMI signal (%)",
    
    y = NULL,
    
    fill = "Reference region",
    
    caption = paste(
      "Exploratory exact McNemar test;",
      "BH-adjusted p-values.",
      "* p < 0.05; ** p < 0.01;",
      "*** p < 0.001."
    )
  ) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    
    legend.position = "right",
    
    panel.grid.major.y = element_blank(),
    
    panel.grid.minor = element_blank()
  )

print(p_bar)

save_figure(
  p_bar,
  "05_DHX30_celltype_detection_significance",
  width = 12,
  height = 11
)

# ============================================================
# 15. BASELINE VS AFTER CHEMOTHERAPY
# FISHER'S EXACT TEST
# ============================================================

time_results <- pbmc_counts %>%
  pivot_longer(
    cols = c(upstream, internal),
    names_to = "region",
    values_to = "counts"
  ) %>%
  group_by(celltype, region) %>%
  group_modify(~ {
    
    baseline <- .x$counts[
      .x$sample == "PBMC_baseline"
    ]
    
    later <- .x$counts[
      .x$sample == "PBMC_later"
    ]
    
    n_baseline <- length(baseline)
    n_later <- length(later)
    
    baseline_pct <- if (n_baseline > 0) {
      100 * mean(baseline > 0)
    } else {
      NA_real_
    }
    
    later_pct <- if (n_later > 0) {
      100 * mean(later > 0)
    } else {
      NA_real_
    }
    
    tab <- matrix(
      c(
        sum(later > 0),
        sum(later == 0),
        sum(baseline > 0),
        sum(baseline == 0)
      ),
      nrow = 2,
      byrow = TRUE
    )
    
    test <- if (
      n_baseline >= MIN_CELLS &&
      n_later >= MIN_CELLS &&
      all(colSums(tab) > 0)
    ) {
      fisher.test(tab)
    } else {
      NULL
    }
    
    data.frame(
      
      baseline_cells = n_baseline,
      
      later_cells = n_later,
      
      baseline_positive = sum(baseline > 0),
      
      later_positive = sum(later > 0),
      
      baseline_pct = baseline_pct,
      
      later_pct = later_pct,
      
      difference_pct = later_pct - baseline_pct,
      
      odds_ratio = if (is.null(test)) {
        NA_real_
      } else {
        unname(test$estimate)
      },
      
      p_value = if (is.null(test)) {
        NA_real_
      } else {
        test$p.value
      }
    )
  }) %>%
  ungroup() %>%
  mutate(
    
    p_adjusted = p.adjust(
      p_value,
      method = "BH"
    ),
    
    significance = case_when(
      is.na(p_adjusted) ~ "NT",
      p_adjusted < 0.001 ~ "***",
      p_adjusted < 0.01 ~ "**",
      p_adjusted < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

print(time_results, n = Inf, width = Inf)

write.csv(
  time_results,
  file.path(
    TAB_DIR,
    "06_DHX30_baseline_after_chemotherapy_statistics.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 16. CELL-TYPE COMPOSITION
# ============================================================

celltype_composition <- pbmc_counts %>%
  dplyr::count(condition, celltype, name = "cells") %>%
  dplyr::group_by(condition) %>%
  dplyr::mutate(
    percentage = 100 * cells / sum(cells)
  ) %>%
  dplyr::ungroup()

print(celltype_composition, n = Inf)

# Save the composition table

write.csv(
  celltype_composition,
  file.path(TAB_DIR, "07_PBMC_celltype_composition.csv"),
  row.names = FALSE
)

# Generate the composition plot

p_composition <- ggplot(
  celltype_composition,
  aes(
    x = condition,
    y = percentage,
    fill = celltype
  )
) +
  geom_col(width = 0.7) +
  theme_classic(base_size = 12) +
  labs(
    title = "Cell-type composition of ovarian PBMCs",
    x = NULL,
    y = "Cell proportion (%)",
    fill = "Cell type"
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

print(p_composition)

save_figure(
  p_composition,
  "06_PBMC_celltype_composition",
  width = 11,
  height = 8
)

# ============================================================
# 17. HARMONY INTEGRATION QUALITY CONTROL
# ============================================================

p_unintegrated <- DimPlot(
  pbmc_only,
  reduction = "umap_pca_pbmc",
  group.by = "condition",
  pt.size = 0.4,
  cols = condition_colours
) +
  ggtitle("Before Harmony integration") +
  theme_classic()

p_integrated <- DimPlot(
  pbmc_only,
  reduction = "umap_pbmc",
  group.by = "condition",
  pt.size = 0.4,
  cols = condition_colours
) +
  ggtitle("After Harmony integration") +
  theme_classic()

p_QC <- p_unintegrated | p_integrated

print(p_QC)

save_figure(
  p_QC,
  "07_PBMC_integration_QC",
  width = 14,
  height = 7
)

# ============================================================
# 18. SAVE FINAL RESULTS
# ============================================================

saveRDS(
  pbmc_only,
  file.path(
    OBJ_DIR,
    "OVCA_PBMC_only_DHX30.rds"
  )
)

saveRDS(
  list(
    regional_counts = pbmc_counts,
    sample_summary = sample_summary,
    sample_statistics = sample_results,
    celltype_statistics = celltype_results,
    significant_celltypes = significant_celltypes,
    time_statistics = time_results,
    celltype_composition = celltype_composition
  ),
  file.path(
    OBJ_DIR,
    "DHX30_PBMC_final_results.rds"
  )
)

saveRDS(
  list(
    annotation = p_annotation,
    sample_distribution = p_sample,
    annotation_split = p_annotation_split,
    DHX30_UMAP = p_umap,
    DHX30_barplot = p_bar,
    celltype_composition = p_composition,
    integration_QC = p_QC
  ),
  file.path(
    OBJ_DIR,
    "DHX30_final_plots.rds"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    OUT_DIR,
    "sessionInfo.txt"
  )
)

# ============================================================
# 19. FINAL SUMMARY
# ============================================================

cat("\n============================================\n")
cat("ANALYSIS COMPLETED\n")
cat("============================================\n")

cat("\nFinal PBMC cell numbers:\n")

print(table(pbmc_only$condition))

cat("\nOverall regional detection:\n")

print(sample_summary, width = Inf)

cat("\nSample-level statistical results:\n")

print(sample_results, width = Inf)

cat("\nSignificant cell populations:\n")

print(significant_celltypes, n = Inf, width = Inf)

cat("\nOutput directory:\n")

print(OUT_DIR)

cat("\nGenerated files:\n")

print(
  list.files(
    OUT_DIR,
    recursive = TRUE,
    full.names = TRUE
  )
)

# ============================================================
# END OF SCRIPT
# ============================================================

