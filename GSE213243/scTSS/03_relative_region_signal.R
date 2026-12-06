source("config.R")
library(data.table)
library(ggplot2)

out_dir <- BASE_DIR

# Load the cell-level reference-region counts
pbmc <- fread(file.path(
  out_dir,
  "02_OVCA_PBMC_cell_level_region_counts.csv"
))

stopifnot(all(c(
  "sample", "seurat_cell", "celltype",
  "upstream", "internal"
) %in% names(pbmc)))

stopifnot(!anyDuplicated(pbmc$seurat_cell))

# Rename columns for consistency with the thesis
setnames(pbmc, "upstream", "TSS1")
setnames(pbmc, "internal", "TSS2")

pbmc[, TSS1 := as.numeric(TSS1)]
pbmc[, TSS2 := as.numeric(TSS2)]

stopifnot(
  !anyNA(pbmc$TSS1),
  !anyNA(pbmc$TSS2),
  all(pbmc$TSS1 >= 0),
  all(pbmc$TSS2 >= 0)
)

# Total regional signal in each cell
pbmc[, total := TSS1 + TSS2]

# Relative fraction in cells with detectable signal
pbmc[, TSS1_fraction := fifelse(
  total > 0, TSS1 / total, NA_real_
)]

pbmc[, TSS2_fraction := fifelse(
  total > 0, TSS2 / total, NA_real_
)]

# Summarise by sample
usage_sample <- pbmc[, .(
  total_cells = .N,
  positive_cells = sum(total > 0),
  TSS1_counts = sum(TSS1),
  TSS2_counts = sum(TSS2),
  
  TSS1_pct = if (sum(total) > 0)
    100 * sum(TSS1) / sum(total) else NA_real_,
  
  TSS2_pct = if (sum(total) > 0)
    100 * sum(TSS2) / sum(total) else NA_real_,
  
  mean_cell_TSS2_pct = if (any(total > 0))
    100 * mean(TSS2_fraction, na.rm = TRUE) else NA_real_
  
), by = sample]

print(usage_sample)

fwrite(
  usage_sample,
  file.path(out_dir, "05_relative_region_usage_by_sample.csv")
)

fwrite(
  pbmc,
  file.path(out_dir, "06_relative_region_usage_by_cell.csv")
)


usage_long <- melt(
  usage_sample,
  id.vars = "sample",
  measure.vars = c("TSS1_pct", "TSS2_pct"),
  variable.name = "region",
  value.name = "percentage"
)

usage_long[, region := factor(
  region,
  levels = c("TSS1_pct", "TSS2_pct"),
  labels = c("TSS1 - Upstream", "TSS2 - Internal")
)]

p <- ggplot(
  usage_long,
  aes(x = sample, y = percentage, fill = region)
) +
  geom_col(width = 0.6) +
  scale_y_continuous(
    limits = c(0, 100),
    expand = c(0, 0)
  ) +
  labs(
    title = "Relative DHX30 reference-region signal",
    subtitle = "Ovarian PBMCs: baseline versus later",
    x = "Sample",
    y = "Percentage of pooled regional CB-UMI counts",
    fill = "Region"
  ) +
  theme_classic(base_size = 13)

print(p)

ggsave(
  file.path(out_dir, "07_relative_region_usage.png"),
  p,
  width = 8,
  height = 5,
  dpi = 300
)

