source("config.R")
if (!exists("all_samples_anno")) all_samples_anno <- readRDS(file.path(rna_output_dir, "objects", "GSE197461_FINAL_Harmony_annotated.rds"))

###############################################################################
# COMPLETE WORKFLOW: DHX30 ALTERNATIVE TSS USAGE IN CERVICAL CANCER
#
# Samples:
#   ADC_1, ADC_2, ADC_3 = HPVA
#   ADC_4, ADC_5         = NHPVA
#   SCC_1, SCC_2, SCC_3 = HPV_positive_SCC
#
# Main steps:
#   1. Load packages and existing Seurat objects
#   2. Extract DHX30 TSS clusters from SCAFE BED files
#   3. Merge TSS clusters across samples using scTSS
#   4. Quantify TSS usage in each sample's BAM file
#   5. Standardize and combine count matrices
#   6. Perform QC and prepare sample metadata
#   7. Perform scTSS differential TSS usage testing
#   8. Perform complementary single-cell GLMM
#   9. Calculate per-cell DHX30 TSS proportions
#  10. Add TSS measurements to the original Seurat object
#  11. Visualize TSS usage on the original Harmony UMAP
#  12. Save tables, plots, and R objects
#
# IMPORTANT:
#   - This workflow assumes the objects all_samples_anno and seurat_list
#     already exist in your R environment.
#   - The Seurat cell names have sample prefixes, whereas BAM barcodes do not.
#   - The scTSS SetMatrixNameSame() result is a combined object containing
#     $TSS_count_matrix and $col_meta, NOT a list indexed by sample.
###############################################################################


############################ 1. PACKAGES ######################################

required_packages <- c(
  "Seurat",
  "SeuratObject",
  "scTSS",
  "GenomicRanges",
  "GenomicFeatures",
  "rtracklayer",
  "dplyr",
  "tidyr",
  "ggplot2",
  "Matrix",
  "lme4",
  "broom.mixed",
  "stringr"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      "Package ", pkg, " is not installed. Install it before continuing."
    )
  }
}

library(Seurat)
library(SeuratObject)
library(scTSS)
library(GenomicRanges)
library(GenomicFeatures)
library(rtracklayer)
library(dplyr)
library(tidyr)
library(ggplot2)
library(Matrix)
library(lme4)
library(broom.mixed)
library(stringr)


############################ 2. PATHS #########################################

base_dir <- data_dir

output_dir <- tss_output_dir

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  file.path(output_dir, "plots"),
  showWarnings = FALSE
)

dir.create(
  file.path(output_dir, "tables"),
  showWarnings = FALSE
)

dir.create(
  file.path(output_dir, "objects"),
  showWarnings = FALSE
)

gtf_file <- gtf_path

samples <- c(
  "ADC_1",
  "ADC_2",
  "ADC_3",
  "ADC_4",
  "ADC_5",
  "SCC_1",
  "SCC_2",
  "SCC_3"
)

group_map <- c(
  ADC_1 = "HPVA",
  ADC_2 = "HPVA",
  ADC_3 = "HPVA",
  ADC_4 = "NHPVA",
  ADC_5 = "NHPVA",
  SCC_1 = "HPV_positive_SCC",
  SCC_2 = "HPV_positive_SCC",
  SCC_3 = "HPV_positive_SCC"
)

DHX30_gene_id <- "ENSG00000132153"

DHX30_gene_symbol <- "DHX30"


############################ 3. CHECK INPUT FILES #############################

bam_files <- setNames(
  file.path(
    base_dir,
    "bam",
    samples,
    "outs",
    "possorted_genome_bam.bam"
  ),
  samples
)

bed_files <- setNames(
  file.path(
    base_dir,
    "SCAFE",
    samples,
    "cluster",
    samples,
    "bed",
    paste0(samples, ".tssCluster.bed.gz")
  ),
  samples
)

bam_index_files <- paste0(bam_files, ".bai")

all_input_files <- c(
  bam_files,
  bam_index_files,
  bed_files,
  gtf_file
)

missing_files <- all_input_files[!file.exists(all_input_files)]

if (length(missing_files) > 0) {
  stop(
    "The following input files are missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

message("All BAM, BAM index, BED, and GTF files were found.")


############################ 4. CHECK SEURAT OBJECT ############################

if (!exists("all_samples_anno")) {
  stop(
    "The Seurat object all_samples_anno is not present in your R environment."
  )
}

seurat_obj <- all_samples_anno

if (!"umap_harmony" %in% Reductions(seurat_obj)) {
  stop("The original umap_harmony reduction was not found.")
}

if (!"sample_id" %in% colnames(seurat_obj@meta.data)) {
  stop("sample_id is missing from the Seurat metadata.")
}

if (!"celltype" %in% colnames(seurat_obj@meta.data)) {
  stop("Original broad celltype metadata is missing. Supply the verified annotation; do not infer it from final labels.")
}

if (!all(samples %in% unique(as.character(seurat_obj$sample_id)))) {
  stop("Not all expected samples are present in the Seurat object.")
}

message("Seurat object successfully loaded.")

message(
  "Number of cells in Seurat object: ",
  ncol(seurat_obj)
)


############################ 5. CHECK GTF ######################################

txdb <- makeTxDbFromGFF(
  gtf_file,
  format = "gtf"
)

gene_ranges <- genes(
  txdb,
  single.strand.genes.only = FALSE
)

if (!DHX30_gene_id %in% names(gene_ranges)) {
  stop("DHX30 gene ID was not found in the GTF.")
}

# Extract DHX30 genomic ranges
DHX30_range <- gene_ranges[DHX30_gene_id]

# Convert to a simple GRanges object if necessary
DHX30_range <- unlist(DHX30_range, use.names = FALSE)

# Extract numeric coordinates
DHX30_chr <- as.character(seqnames(DHX30_range))[1]

DHX30_start <- min(start(DHX30_range))

DHX30_end <- max(end(DHX30_range))

DHX30_strand <- as.character(strand(DHX30_range))[1]

# Ensure coordinates are numeric scalars
DHX30_start <- as.numeric(DHX30_start)
DHX30_end <- as.numeric(DHX30_end)

message(
  "DHX30 coordinates: ",
  DHX30_chr, ":",
  DHX30_start, "-",
  DHX30_end,
  " (", DHX30_strand, ")"
)

############################ 6. READ SCAFE BED FILES ###########################

read_DHX30_bed <- function(bed_file, sample_name) {
  
  bed <- read.delim(
    bed_file,
    header = FALSE,
    stringsAsFactors = FALSE
  )
  
  if (ncol(bed) < 6) {
    stop("BED file has fewer than 6 columns: ", bed_file)
  }
  
  colnames(bed)[1:6] <- c(
    "chromosome",
    "start",
    "end",
    "cluster_label",
    "score",
    "strand"
  )
  
  # Ensure BED coordinates are numeric
  bed$start <- as.numeric(bed$start)
  bed$end <- as.numeric(bed$end)
  
  # Filter DHX30-region clusters
  bed <- bed[
    bed$chromosome == DHX30_chr &
      bed$strand == DHX30_strand &
      bed$end >= (DHX30_start - 2000) &
      bed$start <= (DHX30_end + 2000),
    ,
    drop = FALSE
  ]
  
  bed$sampleID <- sample_name
  
  return(bed)
}

DHX30_bed_list <- setNames(
  lapply(
    samples,
    function(s) {
      read_DHX30_bed(
        bed_files[[s]],
        s
      )
    }
  ),
  samples
)

for (s in samples) {
  message(
    s,
    ": ",
    nrow(DHX30_bed_list[[s]]),
    " DHX30-region TSS clusters"
  )
}

DHX30_bed_all <- dplyr::bind_rows(DHX30_bed_list)

if (nrow(DHX30_bed_all) == 0) {
  stop("No DHX30-region TSS clusters were found.")
}



############################ 7. PREPARE TSS CLUSTER INPUTS #####################

# scTSS mergeTSS expects the original sample-specific cluster information.
# Use columns 1, 2, 3, and 6 from the SCAFE BED files.
# The fourth column is a sample-specific cluster label and is not a
# cross-sample TSS identifier.

unmerged_DHX30_TSS_list <- lapply(
  samples,
  function(s) {
    
    bed <- DHX30_bed_list[[s]]
    
    if (nrow(bed) == 0) {
      stop("No DHX30 TSS clusters in sample ", s)
    }
    
    bed_input <- bed[, c(
      "chromosome",
      "start",
      "end",
      "strand"
    )]
    
    bed_input
  }
)

names(unmerged_DHX30_TSS_list) <- samples


############################ 8. MERGE TSS CLUSTERS #############################

merged_DHX30_TSS <- mergeTSS(
  unmerged_TSS_cluster_list = unmerged_DHX30_TSS_list,
  merge_type = "disjoin",
  if_paired = TRUE,
  ncore = 1
)

saveRDS(
  merged_DHX30_TSS,
  file.path(output_dir, "objects", "DHX30_merged_TSS.rds")
)

message("TSS clusters successfully merged.")


############################ 9. PREPARE CELL METADATA ##########################

# The BAM barcode is expected to be the original 10x barcode without
# the sample prefix.
#
# Example:
# Seurat barcode: ADC_1_AAACCTGAGACCTAGG-1
# BAM barcode:    AAACCTGAGACCTAGG-1

prepare_cell_metadata <- function(sample_name, seurat_obj) {
  
  sample_cells <- colnames(seurat_obj)[
    as.character(seurat_obj$sample_id) == sample_name
  ]
  
  barcode <- sub(
    paste0("^", sample_name, "_"),
    "",
    sample_cells
  )
  
  if (any(barcode == sample_cells)) {
    warning(
      "Some cell names did not have the expected prefix in ",
      sample_name
    )
  }
  
  cell_meta <- data.frame(
    barcode = barcode,
    sampleID = sample_name,
    stringsAsFactors = FALSE
  )
  
  if (anyDuplicated(cell_meta$barcode)) {
    stop("Duplicated barcodes detected in sample ", sample_name)
  }
  
  cell_meta
}

cell_meta_list <- setNames(
  lapply(
    samples,
    function(s) {
      prepare_cell_metadata(
        s,
        seurat_obj
      )
    }
  ),
  samples
)


############################ 10. QUANTIFY TSS PER SAMPLE #######################

# Keep the original per-sample quantifyTSS output.
# Do not overwrite it with the standardized combined output.

Quantified_DHX30_TSS_per_sample <- setNames(
  vector("list", length(samples)),
  samples
)

for (s in samples) {
  
  message("Quantifying DHX30 TSS in ", s)
  
  Quantified_DHX30_TSS_per_sample[[s]] <- quantifyTSS(
    
    anno_path = gtf_file,
    
    tss_clusters = merged_DHX30_TSS,
    
    bam_path = bam_files[[s]],
    
    cell_meta = cell_meta_list[[s]],
    
    gene_of_interest = DHX30_gene_id,
    
    reads_percentage = 0.05,
    
    read_number = 10,
    
    gene_extension = 500,
    
    if_paired = TRUE,
    
    ncore = 1
  )
  
  saveRDS(
    Quantified_DHX30_TSS_per_sample[[s]],
    file.path(
      output_dir,
      "objects",
      paste0("DHX30_quantification_", s, ".rds")
    )
  )
}

message("Quantification completed for all samples.")


############################ 11. STANDARDIZE TSS MATRICES #######################

# IMPORTANT:
# SetMatrixNameSame() returns one combined object.
# Its output fields are:
#   $TSS_count_matrix
#   $col_meta
#
# Do NOT use:
# Quantified_DHX30_TSS_list[["ADC_1"]]
#
# because the standardized object is not a sample-indexed list.

Quantified_DHX30_TSS_combined <- SetMatrixNameSame(
  Quantified_TSS_list = Quantified_DHX30_TSS_per_sample,
  filtering_level = "sample",
  exp_level = 0,
  remove_oneTSS_gene = TRUE
)

TSS_DHX30_counts <- Quantified_DHX30_TSS_combined$TSS_count_matrix

DHX30_col_meta <- Quantified_DHX30_TSS_combined$col_meta

if (is.null(TSS_DHX30_counts)) {
  stop("TSS_count_matrix was not found after SetMatrixNameSame().")
}

if (is.null(DHX30_col_meta)) {
  stop("col_meta was not found after SetMatrixNameSame().")
}

message(
  "Combined TSS matrix dimensions: ",
  paste(dim(TSS_DHX30_counts), collapse = " x ")
)

message(
  "Combined cell metadata dimensions: ",
  paste(dim(DHX30_col_meta), collapse = " x ")
)

if (!"barcode" %in% colnames(DHX30_col_meta)) {
  stop("barcode column is missing from standardized col_meta.")
}

if (!"sampleID" %in% colnames(DHX30_col_meta)) {
  stop("sampleID column is missing from standardized col_meta.")
}

# Align metadata order to matrix columns.
meta_match <- match(
  colnames(TSS_DHX30_counts),
  DHX30_col_meta$barcode
)

if (anyNA(meta_match)) {
  
  stop(
    "TSS matrix columns could not all be matched to col_meta$barcode. ",
    "Inspect the matrix column names and metadata barcode format."
  )
  
}

DHX30_col_meta <- DHX30_col_meta[
  meta_match,
  ,
  drop = FALSE
]

if (!identical(
  as.character(colnames(TSS_DHX30_counts)),
  as.character(DHX30_col_meta$barcode)
)) {
  stop("TSS matrix and metadata barcodes are not aligned.")
}

saveRDS(
  TSS_DHX30_counts,
  file.path(output_dir, "objects", "DHX30_TSS_count_matrix.rds")
)

saveRDS(
  DHX30_col_meta,
  file.path(output_dir, "objects", "DHX30_TSS_col_meta.rds")
)


############################ 12. PREPARE GROUP INFORMATION #####################

DHX30_col_meta$condition <- unname(
  group_map[as.character(DHX30_col_meta$sampleID)]
)

if (anyNA(DHX30_col_meta$condition)) {
  stop("Some samples could not be assigned to a condition.")
}

DHX30_col_meta$sampleID <- factor(
  DHX30_col_meta$sampleID,
  levels = samples
)

DHX30_col_meta$condition <- factor(
  DHX30_col_meta$condition,
  levels = c(
    "HPVA",
    "NHPVA",
    "HPV_positive_SCC"
  )
)

write.csv(
  DHX30_col_meta,
  file.path(output_dir, "tables", "DHX30_TSS_cell_metadata.csv"),
  row.names = FALSE
)


############################ 13. QC ############################################

if (anyNA(TSS_DHX30_counts)) {
  stop("Missing values detected in the TSS count matrix.")
}

if (any(TSS_DHX30_counts < 0)) {
  stop("Negative values detected in the TSS count matrix.")
}

if (anyDuplicated(rownames(TSS_DHX30_counts))) {
  stop("Duplicated TSS feature names detected.")
}

if (anyDuplicated(colnames(TSS_DHX30_counts))) {
  stop("Duplicated cell barcodes detected.")
}

if (ncol(TSS_DHX30_counts) != nrow(DHX30_col_meta)) {
  stop("TSS matrix and metadata have different numbers of cells.")
}

tss_total_per_cell <- colSums(TSS_DHX30_counts)

qc_df <- data.frame(
  barcode = colnames(TSS_DHX30_counts),
  sampleID = DHX30_col_meta$sampleID,
  condition = DHX30_col_meta$condition,
  total_DHX30_TSS_counts = tss_total_per_cell
)

p_qc <- ggplot(
  qc_df,
  aes(
    x = sampleID,
    y = total_DHX30_TSS_counts
  )
) +
  geom_violin(fill = "lightblue") +
  geom_boxplot(width = 0.15, outlier.size = 0.2) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  ) +
  labs(
    title = "DHX30 TSS counts per cell",
    x = "Sample",
    y = "Total DHX30 TSS counts"
  )

ggsave(
  file.path(output_dir, "plots", "DHX30_TSS_QC_per_cell.png"),
  p_qc,
  width = 9,
  height = 5,
  dpi = 300
)


############################ 14. CHECK TSS FEATURE NAMES ########################

# DUtest expects the gene ID to appear as the second colon-separated
# field in the TSS feature name.
#
# Expected general pattern:
# chromosome:geneID:start:end:strand

original_TSS_feature_names <- rownames(TSS_DHX30_counts)

feature_parts <- strsplit(
  original_TSS_feature_names,
  ":",
  fixed = TRUE
)

feature_gene_ids <- vapply(
  feature_parts,
  function(x) {
    if (length(x) >= 2) x[2] else NA_character_
  },
  character(1)
)

if (!all(feature_gene_ids == DHX30_gene_id)) {
  
  stop(
    "TSS row names do not have the expected chromosome:geneID:start:end:strand ",
    "format. Inspect rownames(TSS_DHX30_counts) before running DUtest()."
  )
  
}


