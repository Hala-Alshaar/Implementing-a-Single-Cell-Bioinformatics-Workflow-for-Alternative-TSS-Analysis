source("config.R")
library(Seurat)
library(data.table)
library(ggplot2)

# =====================================================
# 1. File paths
# =====================================================

out_dir <- BASE_DIR

seurat_path <- ANNOTATED_RDS

# =====================================================
# 2. Load annotated Seurat object
# =====================================================

seu <- readRDS(seurat_path)

cat("Available reductions:\n")
print(Reductions(seu))

# Use existing Harmony-based UMAP, if available
possible_reductions <- c("umap_harmony", "harmony_umap", "umap")

reduction <- possible_reductions[
  possible_reductions %in% Reductions(seu)
][1]

if (is.na(reduction)) {
  stop("No UMAP reduction found. Check Reductions(seu).")
}

cat("Using reduction:", reduction, "\n")

# =====================================================
# 3. Load previously calculated per-cell regional counts
# =====================================================

pbmc <- fread(
  file.path(
    out_dir,
    "02_OVCA_PBMC_cell_level_region_counts.csv"
  )
)

required_cols <- c(
  "seurat_cell", "sample", "upstream", "internal"
)

stopifnot(all(required_cols %in% names(pbmc)))

if (anyDuplicated(pbmc$seurat_cell)) {
  stop("Duplicate Seurat cell identifiers in count table")
}

# =====================================================
# 4. Extract existing UMAP coordinates
# =====================================================

emb <- Embeddings(seu, reduction = reduction)

if (ncol(emb) < 2) {
  stop("UMAP needs at least two dimensions")
}

umap <- data.table(
  seurat_cell = rownames(emb),
  UMAP_1 = emb[, 1],
  UMAP_2 = emb[, 2]
)

# Match UMAP positions to regional counts
plot_data <- merge(
  pbmc,
  umap,
  by = "seurat_cell"
)

cat("PBMC cells in count table:", nrow(pbmc), "\n")
cat("Cells matched to UMAP:", nrow(plot_data), "\n")

if (nrow(plot_data) == 0) {
  stop("No cells matched. Check Seurat identifiers.")
}

if (nrow(plot_data) != nrow(pbmc)) {
  stop(
    "Some cells could not be matched to the UMAP. ",
    "Check cell identifiers before plotting."
  )
}

# =====================================================
# 5. Prepare TSS1 and TSS2 data
# =====================================================

plot_data <- plot_data[
  sample %in% c("PBMC_baseline", "PBMC_later")
]

plot_data[, upstream := as.numeric(upstream)]
plot_data[, internal := as.numeric(internal)]

if (anyNA(plot_data$upstream) ||
    anyNA(plot_data$internal)) {
  stop("Missing regional counts detected")
}

long <- melt(
  plot_data,
  id.vars = c(
    "seurat_cell", "sample", "UMAP_1", "UMAP_2"
  ),
  measure.vars = c("upstream", "internal"),
  variable.name = "TSS",
  value.name = "regional_UMIs"
)

long[, TSS := factor(
  TSS,
  levels = c("upstream", "internal"),
  labels = c(
    "TSS1 - Upstream reference",
    "TSS2 - Internal reference"
  )
)]

long[, sample := factor(
  sample,
  levels = c("PBMC_baseline", "PBMC_later"),
  labels = c("PBMC baseline", "PBMC later")
)]

# Plot low signal first, high signal on top
setorder(long, regional_UMIs)

# =====================================================
# 6. Create the UMAP figure
# =====================================================

p <- ggplot(
  long,
  aes(x = UMAP_1, y = UMAP_2)
) +
  
  # Cells with no overlapping regional signal
  geom_point(
    data = long[regional_UMIs == 0],
    color = "grey85",
    size = 0.35,
    alpha = 0.45
  ) +
  
  # Cells with overlapping regional CB-UMI signal
  geom_point(
    data = long[regional_UMIs > 0],
    aes(color = regional_UMIs),
    size = 0.8,
    alpha = 0.95
  ) +
  
  scale_color_gradient(
    low = "#FDB863",
    high = "#B2182B",
    name = "Regional\nCB-UMIs"
  ) +
  
  facet_grid(TSS ~ sample) +
  
  coord_equal() +
  
  theme_classic(base_size = 12) +
  
  theme(
    strip.background = element_rect(
      fill = "grey95",
      color = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  ) +
  
  labs(
    title = "DHX30 reference-region coverage in ovarian PBMCs",
    subtitle = "Regions defined from independent PBMC and cervical datasets",
    x = "UMAP 1",
    y = "UMAP 2"
  )

print(p)

# =====================================================
# 7. Save figure
# =====================================================

ggsave(
  filename = file.path(
    out_dir,
    "OVCA_DHX30_TSS1_TSS2_reference_UMAP.png"
  ),
  plot = p,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(
    out_dir,
    "OVCA_DHX30_TSS1_TSS2_reference_UMAP.pdf"
  ),
  plot = p,
  width = 12,
  height = 8,
  bg = "white"
)

cat("UMAP figures saved successfully.\n")


