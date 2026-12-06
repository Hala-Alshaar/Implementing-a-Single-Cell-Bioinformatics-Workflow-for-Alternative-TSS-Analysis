source("config.R")

# ============================================================
# GSE197461 - CERVICAL CANCER scRNA-seq
# COMPLETE SEURAT + HARMONY + CELL TYPE ANNOTATION PIPELINE
#
# Input: 8 individual Seurat RDS objects
# Output: all_samples_anno
# Final annotation: celltype_final
#
# Workflow:
# 1. Load samples
# 2. QC and filtering
# 3. Merge samples
# 4. Normalization and variable features
# 5. PCA
# 6. Harmony batch correction
# 7. Neighbours, clustering and UMAP
# 8. CellMarkerAccordion
# 9. Final reviewed cell-type annotations
# 10. DHX30 analysis
# 11. Export plots, tables and final object
# ============================================================


# ------------------------------------------------------------
# 1. PACKAGES
# ------------------------------------------------------------

library(Seurat)
library(harmony)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(patchwork)
library(Matrix)
library(cellmarkeraccordion)


# ------------------------------------------------------------
# 2. PATHS AND OUTPUT DIRECTORIES
# ------------------------------------------------------------

output_dir <- rna_output_dir

plot_dir   <- file.path(output_dir, "plots")
table_dir  <- file.path(output_dir, "tables")
object_dir <- file.path(output_dir, "objects")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# 3. SAMPLE INFORMATION
# ------------------------------------------------------------
#
# Create a CSV file named sample_sheet.csv with columns:
#
# sample_id,histology,hpv_group,rds_path
#
# Example:
# Sample1,Normal,HPV_negative,/path/to/Sample1.rds
# Sample2,Tumor,HPV_positive,/path/to/Sample2.rds
#
# Replace the example values with your actual sample information.
# ------------------------------------------------------------

sample_sheet <- read.csv(
  sample_sheet_path,
  stringsAsFactors = FALSE
)

required_columns <- c(
  "sample_id",
  "histology",
  "hpv_group",
  "rds_path"
)

if (!all(required_columns %in% colnames(sample_sheet))) {
  stop("sample_sheet.csv must contain: ",
       paste(required_columns, collapse = ", "))
}

if (any(!file.exists(sample_sheet$rds_path))) {
  stop("One or more RDS files in sample_sheet.csv do not exist.")
}

if (anyDuplicated(sample_sheet$sample_id)) {
  stop("sample_id values must be unique.")
}

if (nrow(sample_sheet) != 8) {
  warning("The sample sheet does not contain exactly 8 samples.")
}


# ------------------------------------------------------------
# 4. LOAD INDIVIDUAL SEURAT OBJECTS
# ------------------------------------------------------------

sample_list <- list()

for (i in seq_len(nrow(sample_sheet))) {
  
  sample_id <- sample_sheet$sample_id[i]
  
  cat("\nLoading:", sample_id, "\n")
  
  obj <- readRDS(sample_sheet$rds_path[i])
  
  if (!inherits(obj, "Seurat")) {
    stop(sample_id, " is not a Seurat object.")
  }
  
  obj$sample_id <- sample_id
  obj$histology <- sample_sheet$histology[i]
  obj$hpv_group <- sample_sheet$hpv_group[i]
  
  sample_list[[sample_id]] <- obj
}

names(sample_list)


# ------------------------------------------------------------
# 5. QUALITY CONTROL
# ------------------------------------------------------------

for (i in seq_along(sample_list)) {
  
  obj <- sample_list[[i]]
  
  # Calculate mitochondrial percentage
  obj[["percent.mt"]] <- PercentageFeatureSet(
    obj,
    pattern = "^MT-"
  )
  
  # QC plots before filtering
  p1 <- VlnPlot(
    obj,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3,
    pt.size = 0
  )
  
  sample_id <- names(sample_list)[i]
  
  ggsave(
    file.path(
      plot_dir,
      paste0("QC_before_filtering_", sample_id, ".png")
    ),
    p1,
    width = 12,
    height = 5,
    dpi = 300
  )
  
  # Initial filtering thresholds.
  # Adjust these according to your original QC criteria
  # and the distributions of the individual samples.
  
  obj <- subset(
    obj,
    subset =
      nFeature_RNA >= 200 &
      nFeature_RNA <= 7500 &
      percent.mt < 20
  )
  
  sample_list[[i]] <- obj
  
  cat(
    sample_id,
    ": cells remaining = ",
    ncol(obj),
    "\n"
  )
}


# ------------------------------------------------------------
# 6. MERGE ALL EIGHT SAMPLES
# ------------------------------------------------------------

all_samples <- merge(
  x = sample_list[[1]],
  y = sample_list[-1],
  add.cell.ids = names(sample_list),
  project = "GSE197461"
)

DefaultAssay(all_samples) <- "RNA"

cat("\nMerged object:\n")
print(all_samples)

cat("\nCells per sample:\n")
print(table(all_samples$sample_id))

saveRDS(
  all_samples,
  file.path(object_dir, "GSE197461_merged_QC.rds")
)


# ------------------------------------------------------------
# 7. NORMALIZATION
# ------------------------------------------------------------

all_samples <- NormalizeData(
  all_samples,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)


# ------------------------------------------------------------
# 8. HIGHLY VARIABLE GENES
# ------------------------------------------------------------

all_samples <- FindVariableFeatures(
  all_samples,
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)

top10 <- head(
  VariableFeatures(all_samples),
  10
)

p_variable <- VariableFeaturePlot(all_samples)

p_variable <- LabelPoints(
  plot = p_variable,
  points = top10,
  repel = TRUE
)

ggsave(
  file.path(plot_dir, "Highly_variable_genes.png"),
  p_variable,
  width = 10,
  height = 7,
  dpi = 300
)


# ------------------------------------------------------------
# 9. SCALING
# ------------------------------------------------------------

all_samples <- ScaleData(
  all_samples,
  features = VariableFeatures(all_samples),
  verbose = FALSE
)


# ------------------------------------------------------------
# 10. PCA
# ------------------------------------------------------------

all_samples <- RunPCA(
  all_samples,
  features = VariableFeatures(all_samples),
  npcs = 50,
  verbose = FALSE
)

p_elbow <- ElbowPlot(
  all_samples,
  ndims = 50
)

ggsave(
  file.path(plot_dir, "PCA_ElbowPlot.png"),
  p_elbow,
  width = 8,
  height = 6,
  dpi = 300
)


# ------------------------------------------------------------
# 11. HARMONY BATCH CORRECTION
# ------------------------------------------------------------
#
# Correct for sample-to-sample technical variation using
# sample_id as the Harmony grouping variable.
#
# histology and hpv_group are NOT used as Harmony variables,
# because they are biological variables of interest.
# ------------------------------------------------------------

all_samples <- harmony::RunHarmony(
  object = all_samples,
  group.by.vars = "sample_id",
  reduction.use = "pca",
  dims.use = 1:30,
  assay.use = "RNA",
  verbose = TRUE
)

cat("\nHarmony reduction completed.\n")

print(Reductions(all_samples))


# ------------------------------------------------------------
# 12. NEIGHBOUR GRAPH
# ------------------------------------------------------------

all_samples <- FindNeighbors(
  all_samples,
  reduction = "harmony",
  dims = 1:30,
  verbose = FALSE
)


# ------------------------------------------------------------
# 13. CLUSTERING
# ------------------------------------------------------------

all_samples <- FindClusters(
  all_samples,
  resolution = 0.5,
  algorithm = 1,
  random.seed = 1234,
  verbose = FALSE
)

cat("\nCluster sizes:\n")
print(table(all_samples$seurat_clusters))


# ------------------------------------------------------------
# 14. UMAP USING HARMONY
# ------------------------------------------------------------

all_samples <- RunUMAP(
  all_samples,
  reduction = "harmony",
  dims = 1:30,
  reduction.name = "umap_harmony",
  reduction.key = "UMAPHarmony_",
  seed.use = 1234,
  verbose = FALSE
)


# ------------------------------------------------------------
# 15. HARMONY UMAP PLOTS
# ------------------------------------------------------------

p_clusters <- DimPlot(
  all_samples,
  reduction = "umap_harmony",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("Harmony clusters") +
  theme_classic()

ggsave(
  file.path(plot_dir, "Harmony_UMAP_clusters.png"),
  p_clusters,
  width = 10,
  height = 8,
  dpi = 300
)

p_sample <- DimPlot(
  all_samples,
  reduction = "umap_harmony",
  group.by = "sample_id",
  raster = FALSE
) +
  ggtitle("Harmony integration by sample") +
  theme_classic()

ggsave(
  file.path(plot_dir, "Harmony_UMAP_samples.png"),
  p_sample,
  width = 10,
  height = 8,
  dpi = 300
)

p_histology <- DimPlot(
  all_samples,
  reduction = "umap_harmony",
  group.by = "histology",
  raster = FALSE
) +
  ggtitle("Harmony UMAP by histology") +
  theme_classic()

ggsave(
  file.path(plot_dir, "Harmony_UMAP_histology.png"),
  p_histology,
  width = 10,
  height = 8,
  dpi = 300
)

p_hpv <- DimPlot(
  all_samples,
  reduction = "umap_harmony",
  group.by = "hpv_group",
  raster = FALSE
) +
  ggtitle("Harmony UMAP by HPV group") +
  theme_classic()

ggsave(
  file.path(plot_dir, "Harmony_UMAP_HPV.png"),
  p_hpv,
  width = 10,
  height = 8,
  dpi = 300
)



saveRDS(all_samples, file.path(object_dir, "GSE197461_Harmony.rds"))
