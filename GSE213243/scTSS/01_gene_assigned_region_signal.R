source("config.R")
library(data.table)

out <- BASE_DIR

x <- fread(file.path(
  out,
  "DHX30_gene_assigned_region_CB_UMIs.tsv"
))

x <- unique(
  x,
  by = c("sample", "region", "barcode", "UMI")
)

summary <- x[, .(
  positive_cells = uniqueN(barcode),
  regional_CB_UMIs = .N
), by = .(sample, region)]

print(summary)

usage <- dcast(
  summary,
  sample ~ region,
  value.var = "regional_CB_UMIs",
  fill = 0
)

usage[, internal_fraction :=
        internal / (upstream + internal)
]

usage[, upstream_fraction := 1 - internal_fraction]

print(usage)

fwrite(
  usage,
  file.path(out, "DHX30_gene_assigned_relative_region_signal.csv")
)


library(Seurat)
library(data.table)
library(ggplot2)

out <- BASE_DIR

seu <- readRDS(
  ANNOTATED_RDS
)

# Existing validated cell-name/barcode mapping
meta <- fread(file.path(
  out, "02_OVCA_PBMC_cell_level_region_counts.csv"
))

meta <- unique(
  meta[, .(sample, barcode, seurat_cell, celltype)]
)

# NEW filtered, DHX30-assigned, aligned-base counts
x <- fread(file.path(
  out, "DHX30_gene_assigned_region_CB_UMIs.tsv"
))

x <- unique(
  x,
  by = c("sample", "region", "barcode", "UMI")
)

# Count unique UMIs for each cell and region
counts <- dcast(
  x,
  sample + barcode ~ region,
  value.var = "UMI",
  fun.aggregate = uniqueN,
  fill = 0
)

# Join with annotated PBMCs
dat <- merge(
  meta,
  counts,
  by = c("sample", "barcode"),
  all.x = TRUE
)

if (!"upstream" %in% names(dat)) dat[, upstream := 0L]
if (!"internal" %in% names(dat)) dat[, internal := 0L]
dat[is.na(upstream), upstream := 0L]
dat[is.na(internal), internal := 0L]

# Keep only the two PBMC samples
dat <- dat[
  sample %in% c("PBMC_baseline", "PBMC_later")
]

stopifnot(
  !anyDuplicated(dat$seurat_cell),
  all(dat$seurat_cell %in% colnames(seu))
)

# Subset the Seurat object to PBMC cells only
pbmc_seu <- subset(
  seu,
  cells = dat$seurat_cell
)

cat("PBMC cells:", ncol(pbmc_seu), "\n")
print(table(pbmc_seu$sample_id))

# Recompute UMAP using the existing Harmony embedding
# restricted to PBMC cells.
if (!"harmony" %in% Reductions(pbmc_seu)) {
  stop("Harmony reduction not found. Check Reductions(pbmc_seu).")
}

ndims <- min(
  25L,
  ncol(Embeddings(pbmc_seu, "harmony"))
)

set.seed(42)

pbmc_seu <- RunUMAP(
  pbmc_seu,
  reduction = "harmony",
  dims = seq_len(ndims),
  reduction.name = "umap_pbmc",
  seed.use = 42
)

# Extract the new UMAP coordinates
emb <- Embeddings(pbmc_seu, "umap_pbmc")

coords <- data.table(
  seurat_cell = rownames(emb),
  UMAP_1 = emb[, 1],
  UMAP_2 = emb[, 2]
)

plot_dat <- merge(
  dat,
  coords,
  by = "seurat_cell"
)

stopifnot(nrow(plot_dat) == nrow(dat))

# Change to long format for four panels
long <- melt(
  plot_dat,
  id.vars = c(
    "seurat_cell", "sample", "UMAP_1", "UMAP_2"
  ),
  measure.vars = c("upstream", "internal"),
  variable.name = "region",
  value.name = "regional_count"
)

long[, region := factor(
  region,
  levels = c("upstream", "internal"),
  labels = c("TSS1 - Upstream", "TSS2 - Internal")
)]

long[, sample := factor(
  sample,
  levels = c("PBMC_baseline", "PBMC_later"),
  labels = c("PBMC baseline", "PBMC later")
)]

# Plot all cells in grey and detected cells in red
p <- ggplot(
  long,
  aes(UMAP_1, UMAP_2)
) +
  geom_point(
    data = long[regional_count == 0],
    color = "grey85",
    size = 0.3,
    alpha = 0.45
  ) +
  geom_point(
    data = long[regional_count > 0],
    color = "#C44736",
    size = 1.1,
    alpha = 0.95
  ) +
  facet_grid(region ~ sample) +
  coord_equal() +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_rect(
      fill = "grey95", color = NA
    ),
    strip.text = element_text(face = "bold"),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  ) +
  labs(
    title = "DHX30 reference-region signal in ovarian PBMCs",
    subtitle = "Filtered, DHX30-assigned barcode-UMI observations",
    x = "UMAP 1",
    y = "UMAP 2"
  )

print(p)

ggsave(
  file.path(out, "OVCA_PBMC_only_DHX30_filtered_UMAP.png"),
  p, width = 11, height = 8, dpi = 300
)

saveRDS(
  pbmc_seu,
  file.path(out, "OVCA_PBMC_only_UMAP.rds")
)

