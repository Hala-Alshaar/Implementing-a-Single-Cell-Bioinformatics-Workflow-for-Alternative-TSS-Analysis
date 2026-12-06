source("config.R")

library(data.table)
library(Seurat)
library(ggplot2)

out_dir <- BASE_DIR

file <- file.path(
  out_dir,
  "DHX30_region_cell_UMIs.tsv"
)

# Load the file
x <- fread(file, colClasses = "character")

print(head(x))
print(dim(x))
print(names(x))

# Confirm the expected columns exist
stopifnot(all(
  c("sample", "region", "barcode", "UMI") %in% names(x)
))

# Standardize reference-region names before counting
x[, region := tolower(region)]
stopifnot(all(x$region %in% c("upstream", "internal")))
x <- x[sample %in% c("PBMC_baseline", "PBMC_later")]
stopifnot(setequal(unique(x$sample), c("PBMC_baseline", "PBMC_later")))

# Remove duplicate records, if any
x <- unique(
  x,
  by = c("sample", "region", "barcode", "UMI")
)

# Check sample and region names
print(table(x$sample, x$region))


region_summary <- x[
  ,
  .(
    n_cells = uniqueN(barcode),
    n_barcode_UMI = .N
  ),
  by = .(sample, region)
]

setorder(region_summary, sample, region)

print(region_summary)

fwrite(
  region_summary,
  file.path(out_dir, "01_OVCA_region_summary.csv")
)

seurat_path <- ANNOTATED_RDS

seu <- readRDS(seurat_path)

cat("Total Seurat cells:", ncol(seu), "\n")
print(table(seu$sample_id))

# Extract cell metadata
meta <- as.data.table(
  seu@meta.data,
  keep.rownames = "seurat_cell"
)

# Keep the two 5-prime PBMC samples
meta <- meta[
  sample_id %in% c("PBMC_baseline", "PBMC_later")
]

meta[, sample := as.character(sample_id)]

# Recover raw cell barcodes from sample-prefixed names
meta[, barcode := NA_character_]

accessions <- c(
  PBMC_baseline = "SRR21545395",
  PBMC_later = "SRR21545392"
)

for (s in names(accessions)) {
  for (prefix in c(
    paste0(s, "_"),
    paste0(accessions[[s]], "_")
  )) {
    hit <- meta$sample == s &
      is.na(meta$barcode) &
      startsWith(meta$seurat_cell, prefix)
    
    meta$barcode[hit] <- substring(
      meta$seurat_cell[hit],
      nchar(prefix) + 1L
    )
  }
}

# Handle Seurat objects already using raw barcodes
raw_barcode <- grepl(
  "^[ACGT]+-[0-9]+$",
  meta$seurat_cell
)

meta$barcode[
  is.na(meta$barcode) & raw_barcode
] <- meta$seurat_cell[
  is.na(meta$barcode) & raw_barcode
]

cat(
  "PBMC cells with recovered barcodes:",
  sum(!is.na(meta$barcode)),
  "/", nrow(meta), "\n"
)

print(head(
  meta[, .(sample, seurat_cell, barcode, celltype)]
))

if (anyNA(meta$barcode)) stop("Unresolved PBMC barcodes; check cell identifiers.")

# Count distinct UMIs per cell and reference region
cell_counts <- dcast(
  x,
  sample + barcode ~ region,
  value.var = "UMI",
  fun.aggregate = uniqueN,
  fill = 0
)

# Include all annotated PBMCs, including those with no
# reads overlapping either reference interval
pbmc_meta <- meta[
  !is.na(barcode),
  .(sample, barcode, seurat_cell, celltype)
]

if (anyDuplicated(pbmc_meta[, .(sample, barcode)])) {
  stop("Duplicate sample-barcode identifiers in Seurat metadata")
}

# Check matching BEFORE interpreting missing values as zero
matched <- merge(
  cell_counts,
  pbmc_meta[, .(sample, barcode)],
  by = c("sample", "barcode")
)

cat(
  "Regional-signal cells matched to Seurat:",
  nrow(matched),
  "/", nrow(cell_counts), "\n"
)

if (!nrow(matched) || !all(c("PBMC_baseline", "PBMC_later") %in% matched$sample)) stop("Missing barcode matches for a PBMC sample; inspect inputs.")

# Join with all annotated PBMC cells
pbmc <- merge(
  pbmc_meta,
  cell_counts,
  by = c("sample", "barcode"),
  all.x = TRUE
)

# Cells without either region receive zero counts
if (!"upstream" %in% names(pbmc)) pbmc[, upstream := 0L]
if (!"internal" %in% names(pbmc)) pbmc[, internal := 0L]

pbmc[is.na(upstream), upstream := 0L]
pbmc[is.na(internal), internal := 0L]

pbmc[, any_region := upstream + internal > 0]

print(
  pbmc[
    ,
    .(
      total_cells = .N,
      upstream_positive = sum(upstream > 0),
      internal_positive = sum(internal > 0),
      any_region_positive = sum(any_region),
      upstream_CB_UMIs = sum(upstream),
      internal_CB_UMIs = sum(internal)
    ),
    by = sample
  ]
)

fwrite(
  pbmc,
  file.path(out_dir, "02_OVCA_PBMC_cell_level_region_counts.csv")
)

celltype_summary <- pbmc[
  ,
  .(
    total_cells = .N,
    upstream_positive = sum(upstream > 0),
    internal_positive = sum(internal > 0),
    upstream_CB_UMIs = sum(upstream),
    internal_CB_UMIs = sum(internal)
  ),
  by = .(sample, celltype)
]

celltype_summary[
  ,
  upstream_detection_pct :=
    100 * upstream_positive / total_cells
]

celltype_summary[
  ,
  internal_detection_pct :=
    100 * internal_positive / total_cells
]

print(
  celltype_summary[
    order(sample, -internal_positive)
  ]
)

fwrite(
  celltype_summary,
  file.path(out_dir, "03_OVCA_celltype_region_summary.csv")
)

plot_data <- melt(
  celltype_summary,
  id.vars = c("sample", "celltype"),
  measure.vars = c(
    "upstream_detection_pct",
    "internal_detection_pct"
  ),
  variable.name = "region",
  value.name = "detection_pct"
)

plot_data[
  ,
  region := factor(
    region,
    levels = c(
      "upstream_detection_pct",
      "internal_detection_pct"
    ),
    labels = c("Upstream", "Internal")
  )
]

p <- ggplot(
  plot_data,
  aes(
    x = celltype,
    y = detection_pct,
    fill = region
  )
) +
  geom_col(position = "dodge") +
  facet_wrap(~sample, ncol = 1) +
  coord_flip() +
  theme_bw() +
  labs(
    title = "DHX30 reference-region coverage in ovarian PBMCs",
    x = "Cell type",
    y = "Cells with overlapping regional CB-UMI signal (%)",
    fill = "Reference interval"
  )

print(p)

ggsave(
  file.path(
    out_dir,
    "04_OVCA_reference_region_detection_by_celltype.png"
  ),
  p,
  width = 11,
  height = 9,
  dpi = 300
)


