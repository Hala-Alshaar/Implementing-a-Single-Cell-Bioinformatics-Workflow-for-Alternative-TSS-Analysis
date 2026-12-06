#!/usr/bin/env Rscript
# ============================================================================
# OVCA / DHX30: PBMC-ONLY 5' R2 SINGLE-END scTSS WORKFLOW
# Samples: SRR21545395 (baseline), SRR21545392 (later)
# No tumour, ascites, or 3' samples are ever analysed.
#
# Followed stages: scTSS makeMappedTSS -> near-site clustering -> adjustTSS ->
# mergeTSS -> quantifyTSS -> candidate assignment -> PBMC-only Seurat UMAP ->
# QC, counts, usage, sample and cell-type summaries, descriptive contrasts.
#
# IMPORTANT STATISTICS:
#   There is only ONE biological sample at each time point. This script does NOT
#   produce confirmatory baseline-vs-later DU P values or FDR. Cells are not
#   independent biological replicates. Descriptive effects are still useful.
#
# Official single-end reference:
# https://github.com/ShweiSTAT/scTSS/wiki/scTSS-Tutorial-(Single%E2%80%90end)
#
# Requires R + packages listed in section 0; execute on the server with BAMs.
# Edit configuration in section 1 before running.
# ============================================================================

options(stringsAsFactors = FALSE)
set.seed(20261129)

# -------- 0. PACKAGES --------------------------------------------------------
req <- c("scTSS", "Seurat", "SeuratObject", "Matrix", "data.table",
         "ggplot2", "GenomicRanges", "IRanges", "Rsamtools")
missing <- req[!vapply(req, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing)) {
  stop("Install these R packages first: ", paste(missing, collapse = ", "),
       "\nFor scTSS: remotes::install_github('ShweiSTAT/scTSS')\n",
       "For Bioconductor dependencies: BiocManager::install(...)")
}
suppressPackageStartupMessages({
  library(scTSS)
  library(Seurat)
  library(data.table)
  library(ggplot2)
})

# -------- 1. CONFIGURATION: CHANGE THESE TO YOUR REAL SERVER FILES ----------
source("config.R")
OUT_DIR <- SCTSS_DIR
# EXISTING PBMC-ONLY Seurat object from your prior analysis.
# No four-sample Seurat object is loaded by this script.
PBMC_SEURAT_RDS <- Sys.getenv("OVCA_PBMC_RDS", file.path(BASE_DIR, "OVCA_PBMC_only_UMAP.rds"))
# Candidate GTF found on your server; preflight checks below stop if the
# BAM chr3 assembly length or DHX30 gene coordinates disagree. Verify exact
# Cell Ranger reference provenance before interpreting final thesis results.
GTF <- GTF_PATH
BAMS <- c(
  SRR21545395 = file.path(BAM_DIR, "SRR21545395", "outs", "possorted_genome_bam.bam"),
  SRR21545392 = file.path(BAM_DIR, "SRR21545392", "outs", "possorted_genome_bam.bam")
)
# Names above MUST match scTSS sampleID and identify the correct BAM.
SAMPLE_IDS <- names(BAMS)
TIME_LABEL <- c(SRR21545395 = "Baseline", SRR21545392 = "Later")

# Metadata column in the Seurat object that identifies the sample.
SAMPLE_COLUMN <- "sample_id"
# If the values in SAMPLE_COLUMN differ from SRR accessions, adjust these.
SAMPLE_VALUES <- c(SRR21545395 = "PBMC_baseline", SRR21545392 = "PBMC_later")
# Existing PBMC cell-type annotations; if absent, cells are labelled
# "Unannotated" and the script will NOT invent immune cell-type labels.
CELLTYPE_COLUMN <- "celltype"
# NULL => automatically extract 10x barcode (16 DNA letters + -1) from Seurat
# cell names. If names were changed, set to an exact raw-barcode metadata column.
BARCODE_COLUMN <- NULL
RNA_ASSAY <- "RNA"
NCORES <- 1L

GENE <- "DHX30"
GENE_ID <- "ENSG00000132153"  # confirmed human DHX30 Ensembl ID
# Coordinates are from the supplied research conversation; use ONLY with a
# matching reference assembly (expected GRCh38/hg38) and annotation GTF.
GENOME_BUILD_EXPECTED <- "GRCh38/hg38"
REF <- data.frame(
  candidate = c("TSS1_upstream", "TSS2_internal"),
  seqnames = c("chr3", "chr3"),
  start = c(47803118L, 47824966L),
  end   = c(47803199L, 47825049L),
  stringsAsFactors = FALSE
)
# Maximum extra distance on EACH side of each reference region for matching
# adjusted scTSS clusters; nonzero values are sensitivity parameters.
REFERENCE_FLANK_BP <- 100L

# Prefer vetted near-site clusters from TSSr when available. Put TSSr TSV
# paths in this named vector; files need seqnames/chr, start, end, strand.
# Empty strings trigger the exploratory fallback clustering below.
TSSR_NEAR_SITE_TSV <- c(SRR21545395 = "", SRR21545392 = "")
# FALLBACK ONLY: group consecutive mapped R2 positions separated by <= GAP bp.
# This is a simple, auditable near-site discovery method, NOT TSSr clustering.
# Inspect robustness to these choices before scientific interpretation.
FALLBACK_MAX_GAP_BP <- 40L
FALLBACK_MIN_READ_SUPPORT <- 5L
FALLBACK_MAX_CLUSTER_WIDTH_BP <- 1000L

# Low thresholds for sparse DHX30 signal. Treat results as diagnostic until
# region counts, library depth and filtering are evaluated.
MIN_TSS_READS <- 1L
MIN_TSS_READ_PERCENT <- 0
MIN_CELL_TOTAL_FOR_USAGE <- 1L
MIN_CELL_TOTAL_FOR_SENSITIVITY <- 3L
MIN_CELLS_FOR_CELLTYPE_SUMMARY <- 10L

# Never run scTSS DUtest here for baseline vs later: n=1 per condition.
# The proper replicated DUtest template is written into the README companion.

# -------- 2. SAFETY / FILE CHECKS -------------------------------------------
stopifnot(identical(sort(names(SAMPLE_VALUES)), sort(SAMPLE_IDS)),
          identical(sort(names(TIME_LABEL)), sort(SAMPLE_IDS)))
need_file <- function(path, label) {
  if (!file.exists(path)) stop(label, " does not exist: ", path,
                               "\nUpdate section 1 of the script.")
}
need_file(PBMC_SEURAT_RDS, "PBMC_SEURAT_RDS")
need_file(GTF, "GTF")
# Verify the human GRCh38 primary chr3 length directly from BOTH BAM headers.
# Reference sequence length is a necessary sanity check, not proof that the
# same exact Cell Ranger transcriptome reference was used.
EXPECTED_GRCH38_CHR3_LENGTH <- 198295559L
for (s in SAMPLE_IDS) {
  bam_target_lengths <- Rsamtools::scanBamHeader(BAMS[[s]])[[1L]]$targets
  observed <- unname(bam_target_lengths["chr3"])
  if (length(observed) != 1L || is.na(observed) ||
      as.numeric(observed) != EXPECTED_GRCH38_CHR3_LENGTH) {
    stop("Reference mismatch or missing chr3 for ", s,
         ": observed chr3 length = ", paste(observed, collapse=","),
         "; expected GRCh38 chr3 length = ", EXPECTED_GRCH38_CHR3_LENGTH,
         ". Do NOT quantify until the BAM build is established.")
  }
  message("Verified ", s, " BAM chr3 length: ", observed, " (GRCh38 length)")
}
# Confirm the candidate annotation contains a GRCh38-compatible DHX30 gene
# record and that both reference-guided regions lie within that gene span.
find_dhx30_gene_row <- function(gtf_path) {
  con <- if (grepl("\\.gz$", gtf_path, ignore.case = TRUE))
    gzfile(gtf_path, open = "rt") else file(gtf_path, open = "rt")
  on.exit(close(con), add = TRUE)
  repeat {
    lines <- readLines(con, n = 50000L, warn = FALSE)
    if (!length(lines)) return(NULL)
    hits <- lines[grepl("\tgene\t", lines, fixed=TRUE) &
                    grepl("ENSG00000132153", lines, fixed=TRUE)]
    if (length(hits)) return(strsplit(hits[1L], "\t", fixed=TRUE)[[1L]])
  }
}
dhx30_gtf <- find_dhx30_gene_row(GTF)
if (is.null(dhx30_gtf) || length(dhx30_gtf) < 9L) {
  stop("The candidate GTF does not contain a recognizable DHX30 gene feature ",
       "for ENSG00000132153. Check the original Cell Ranger reference.")
}
if (dhx30_gtf[1L] != "chr3" ||
    any(REF$start < as.integer(dhx30_gtf[4L])) ||
    any(REF$end > as.integer(dhx30_gtf[5L]))) {
  stop("DHX30 genomic annotation differs from the reference-guided ",
       "chr3 coordinates; confirm genome build and GTF before analysis. ",
       "GTF: ", paste(dhx30_gtf[1:5], collapse=" / "))
}
message("DHX30 GTF gene feature: ",
        paste(dhx30_gtf[1:5], collapse=" / "),
        "; both reference-guided intervals fall inside this annotation.")
for (s in SAMPLE_IDS) {
  need_file(BAMS[[s]], paste0("BAM for ", s))
  idx <- c(paste0(BAMS[[s]], ".bai"),
           sub("\\.bam$", ".bai", BAMS[[s]], ignore.case = TRUE))
  if (!any(file.exists(idx))) stop("BAM index (.bai) missing for ", s)
  chrs <- tryCatch(Rsamtools::idxstatsBam(BAMS[[s]])$seqnames,
                   error = function(e) character())
  if (length(chrs) && !any(REF$seqnames %in% chrs)) {
    stop("BAM chromosome names do not contain ", paste(unique(REF$seqnames), collapse=","),
         " for ", s, ". Confirm reference genome and chr naming.")
  }
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
for (x in c("01_qc", "02_scTSS", "03_tables", "04_figures", "05_objects")) {
  dir.create(file.path(OUT_DIR, x), showWarnings = FALSE)
}
out <- function(subdir, file) file.path(OUT_DIR, subdir, file)
log_file <- out("01_qc", "pipeline_log.txt")
log_info <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(..., collapse = ""))
  cat(line, "\n")
  cat(line, "\n", file = log_file, append = TRUE)
}
log_info("START PBMC-only DHX30, expected genome build: ", GENOME_BUILD_EXPECTED)
write.csv(REF, out("01_qc", "reference_candidates.csv"), row.names = FALSE)
writeLines(c(
  "EXPECTED: GRCh38/hg38 reference coordinates in chr3 nomenclature.",
  "Confirm by inspecting BAM header / Cell Ranger reference and GTF.",
  "NO liftover is performed by this script.",
  "TSS1/2 names are reference-guided regions, not independently established promoters."
), out("01_qc", "genome_build_check_required.txt"))

# -------- 3. LOAD EXISTING PBMC-ONLY SEURAT OBJECT AND VERIFY ---------------
pbmc <- readRDS(PBMC_SEURAT_RDS)
if (!inherits(pbmc, "Seurat")) stop("PBMC_SEURAT_RDS must contain a Seurat object")
md0 <- pbmc[[]]
if (!SAMPLE_COLUMN %in% colnames(md0)) {
  stop("No Seurat metadata column named '", SAMPLE_COLUMN, "'. Found: ",
       paste(colnames(md0), collapse = ", "))
}
raw_s <- as.character(md0[[SAMPLE_COLUMN]])
keep <- raw_s %in% unname(SAMPLE_VALUES)
# You requested strict PBMC-only analysis: stop if the selected input unexpectedly
# contains any tumour, ascites, or unidentified sample. Do not silently include them.
if (anyNA(raw_s) || !all(keep)) {
  stop("This input RDS is NOT exclusively the two requested PBMC samples. ",
       "Sample values found: ", paste(unique(raw_s), collapse = ", "),
       ". Please inspect the RDS before quantification.")
}
if (!all(unname(SAMPLE_VALUES) %in% raw_s)) {
  stop("Both PBMC samples must be present. Found: ",
       paste(unique(raw_s), collapse = ", "))
}
# Safe to proceed: every input cell is from PBMC_baseline or PBMC_later.
pbmc <- subset(pbmc, cells = rownames(md0)[keep])
md <- pbmc[[]]
pbmc$sampleID <- names(SAMPLE_VALUES)[match(as.character(md[[SAMPLE_COLUMN]]),
                                            unname(SAMPLE_VALUES))]
if (anyNA(pbmc$sampleID)) stop("Sample mapping error")
if (!setequal(unique(pbmc$sampleID), SAMPLE_IDS)) {
  stop("Both PBMC samples must be represented in the Seurat object. Present: ",
       paste(unique(pbmc$sampleID), collapse = ", "))
}
pbmc$timepoint <- factor(unname(TIME_LABEL[as.character(pbmc$sampleID)]),
                         levels = c("Baseline", "Later"))
if (CELLTYPE_COLUMN %in% colnames(pbmc[[]])) {
  pbmc$cell_type <- as.character(pbmc[[]][[CELLTYPE_COLUMN]])
  pbmc$cell_type[is.na(pbmc$cell_type) | !nzchar(pbmc$cell_type)] <- "Unannotated"
} else {
  pbmc$cell_type <- "Unannotated"
  log_info("No cell-type annotation available; using 'Unannotated'.")
}

# Extract original barcodes using the same sample-prefix rules as your
# validated reference-guided script. Fall back only to a full terminal 10x
# barcode, never an arbitrary DNA-like substring in a cell name.
if (!is.null(BARCODE_COLUMN)) {
  if (!BARCODE_COLUMN %in% colnames(pbmc[[]])) stop("Missing BARCODE_COLUMN")
  raw_bc <- as.character(pbmc[[]][[BARCODE_COLUMN]])
} else {
  x <- colnames(pbmc)
  raw_bc <- rep(NA_character_, length(x))
  for (s in SAMPLE_IDS) {
    sample_label <- unname(SAMPLE_VALUES[[s]])
    is_sample <- as.character(pbmc$sampleID) == s
    for (prefix in c(paste0(sample_label, "_"), paste0(s, "_"))) {
      hit <- is_sample & is.na(raw_bc) & startsWith(x, prefix)
      raw_bc[hit] <- substring(x[hit], nchar(prefix) + 1L)
    }
  }
  full_bc <- grepl("^[ACGT]{16}-[0-9]+$", x)
  raw_bc[is.na(raw_bc) & full_bc] <- x[is.na(raw_bc) & full_bc]
}
if (any(!grepl("^[ACGT]{16}-[0-9]+$", raw_bc))) {
  stop("Some recovered barcodes do not match a canonical 10x pattern. ",
       "Inspect Seurat cell names and/or set BARCODE_COLUMN explicitly.")
}
if (length(raw_bc) != ncol(pbmc) || anyNA(raw_bc) || any(!nzchar(raw_bc))) {
  stop("Cannot recover a raw 10x barcode for every cell. Set BARCODE_COLUMN in section 1.")
}
pbmc$raw_barcode <- raw_bc
key <- paste(pbmc$sampleID, pbmc$raw_barcode, sep = "_")
if (anyDuplicated(key)) stop("Ambiguous duplicate (sampleID, raw_barcode) pairs in Seurat metadata")
pbmc$scTSS_barcode <- key
log_info("Retained PBMC cells: ", ncol(pbmc), ", baseline: ",
         sum(pbmc$sampleID == "SRR21545395"), ", later: ",
         sum(pbmc$sampleID == "SRR21545392"), ". No tumour/ascites included.")
write.csv(as.data.frame(table(sampleID = pbmc$sampleID, cell_type = pbmc$cell_type)),
          out("01_qc", "PBMC_celltype_composition.csv"), row.names = FALSE)

# -------- 4. NEW PBMC-ONLY RNA UMAP -----------------------------------------
# This rebuilds the RNA PCA/UMAP from only PBMC cells from your existing
# PBMC-only Seurat object. It does NOT reuse previous UMAP coordinates or the
# Harmony embeddings from the original four-sample analysis. We preserve your
# existing 'celltype' labels but refit the UMAP exclusively with PBMC RNA data.
# Do NOT calculate UMAP from 2 TSS features: insufficient features for robust
# biological cell-state reconstruction. Use the RNA assay of PBMCs ONLY.
if (!RNA_ASSAY %in% names(pbmc@assays)) stop("Missing RNA assay: ", RNA_ASSAY)
DefaultAssay(pbmc) <- RNA_ASSAY
# Join v5 RNA layers from samples where needed, before normalization.
if ("JoinLayers" %in% getNamespaceExports("SeuratObject")) {
  pbmc <- tryCatch(SeuratObject::JoinLayers(pbmc, assay = RNA_ASSAY),
                   error = function(e) {
                     log_info("JoinLayers skipped: ", conditionMessage(e)); pbmc
                   })
}
if (ncol(pbmc) < 30) stop("Too few PBMC cells for a reliable RNA UMAP")
pbmc <- Seurat::NormalizeData(pbmc, verbose = FALSE)
pbmc <- Seurat::FindVariableFeatures(pbmc, nfeatures = 2000, verbose = FALSE)
pbmc <- Seurat::ScaleData(pbmc, features = Seurat::VariableFeatures(pbmc), verbose = FALSE)
npcs <- min(30L, length(Seurat::VariableFeatures(pbmc)) - 1L, ncol(pbmc) - 1L)
if (npcs < 3L) stop("Insufficient RNA variation for PCA/UMAP")
pbmc <- Seurat::RunPCA(pbmc, npcs = npcs, verbose = FALSE)
dims <- seq_len(min(20L, npcs))
pbmc <- Seurat::FindNeighbors(pbmc, dims = dims, verbose = FALSE)
pbmc <- Seurat::FindClusters(pbmc, resolution = 0.4, verbose = FALSE)
pbmc <- Seurat::RunUMAP(pbmc, dims = dims, seed.use = 20261129, verbose = FALSE)
pbmc$RNA_cluster <- as.character(Seurat::Idents(pbmc))
log_info("PBMC-only RNA UMAP rebuilt using ", length(dims), " PCs.")

# -------- 5. BUILD SC TSS CELL META -----------------------------------------
cell_meta <- lapply(SAMPLE_IDS, function(s) {
  x <- pbmc[[]]
  x <- x[x$sampleID == s, , drop = FALSE]
  data.frame(barcode = x$raw_barcode, sampleID = s, condition =
               unname(TIME_LABEL[s]), cell_type = x$cell_type,
             seurat_cell = rownames(x), stringsAsFactors = FALSE)
})
names(cell_meta) <- SAMPLE_IDS
for (s in SAMPLE_IDS) {
  write.csv(cell_meta[[s]], out("01_qc", paste0(s, "_cell_meta.csv")),
            row.names = FALSE)
}

# -------- 6. MAPPED R2 TSS + NEAR-SITE CLUSTERS ------------------------------
# scTSS requires near-site clusters before adjustTSS. The recommended clustering
# tool is TSSr; a configurable fallback groups nearby R2 positions, intended
# only for diagnostic exploration. It is not algorithmically equivalent to TSSr.
fallback_near <- function(mapped) {
  dt <- data.table::as.data.table(mapped)
  required <- c("seqnames", "tss", "strand", "counts")
  if (!all(required %in% names(dt))) stop("makeMappedTSS output columns unexpected")
  dt[, `:=`(seqnames = as.character(seqnames), strand = as.character(strand),
            tss = as.integer(tss), counts = as.numeric(counts))]
  dt <- dt[!is.na(tss) & !is.na(counts) & counts > 0 & strand %in% c("+", "-")]
  if (!nrow(dt)) stop("Mapped TSS has no usable R2 positions")
  data.table::setorder(dt, seqnames, strand, tss)
  dt[, prev_pos := data.table::shift(tss)]
  dt[, prev_chr := data.table::shift(seqnames)]
  dt[, prev_strand := data.table::shift(strand)]
  dt[, new_cluster := is.na(prev_pos) | seqnames != prev_chr |
       strand != prev_strand | (tss - prev_pos) > FALLBACK_MAX_GAP_BP]
  dt[, cid := cumsum(new_cluster)]
  clusters <- dt[, .(start = min(tss), end = max(tss),
                     support = sum(counts)), by = .(cid, seqnames, strand)]
  clusters <- clusters[support >= FALLBACK_MIN_READ_SUPPORT &
                         (end - start + 1L) <= FALLBACK_MAX_CLUSTER_WIDTH_BP]
  clusters <- clusters[, .(seqnames, start, end, strand, support)]
  as.data.frame(clusters)
}
read_tssr_clusters <- function(path) {
  x <- data.table::fread(path)
  if ("chr" %in% names(x) && !"seqnames" %in% names(x))
    data.table::setnames(x, "chr", "seqnames")
  req <- c("seqnames", "start", "end", "strand")
  if (!all(req %in% names(x))) stop("TSSr file must contain: ", paste(req, collapse=", "))
  x <- as.data.frame(x[, ..req])
  x$seqnames <- as.character(x$seqnames)
  x$strand <- as.character(x$strand)
  x$start <- as.integer(x$start)
  x$end <- as.integer(x$end)
  x <- x[is.finite(x$start) & is.finite(x$end) &
           x$start <= x$end & x$strand %in% c("+", "-"), , drop = FALSE]
  x
}

adjusted <- list()
mapped_info <- list()
for (s in SAMPLE_IDS) {
  log_info("makeMappedTSS: ", s)
  mapped <- scTSS::makeMappedTSS(
    anno_path = GTF, bam_path = BAMS[[s]],
    gene_of_interest = NULL, if_paired = FALSE, ncore = NCORES)
  saveRDS(mapped, out("02_scTSS", paste0(s, "_mappedR2.rds")))
  if (nzchar(TSSR_NEAR_SITE_TSV[[s]])) {
    need_file(TSSR_NEAR_SITE_TSV[[s]], paste0("near-site TSSr clusters for ", s))
    near <- read_tssr_clusters(TSSR_NEAR_SITE_TSV[[s]])
    clustering_method <- "TSSr-supplied"
  } else {
    near <- fallback_near(mapped)
    clustering_method <- "fallback-gap-clustering (exploratory)"
  }
  if (nrow(near) < 10) stop("Too few genome-wide near-site clusters for ", s,
                            "; adjust the clustering method/thresholds")
  write.csv(near, out("02_scTSS", paste0(s, "_near_site_clusters.csv")),
            row.names = FALSE)
  log_info(s, ": near-site clusters: ", nrow(near), " (", clustering_method, ")")
  adj <- scTSS::adjustTSS(
    anno_path = GTF,
    clusters = near[, c("seqnames", "start", "end", "strand"), drop = FALSE],
    mappedTSS = as.data.frame(mapped)[, c("seqnames", "tss", "strand", "counts")],
    learning_methods = "weighted_mean", ncore = NCORES)
  if (is.null(adj$adj_TSS_clusters) || !nrow(adj$adj_TSS_clusters)) {
    stop("adjustTSS did not recover clusters for sample ", s)
  }
  adjusted[[s]] <- as.data.frame(adj$adj_TSS_clusters)
  saveRDS(adj, out("02_scTSS", paste0(s, "_adjustedTSS.rds")))
  mapped_info[[s]] <- data.frame(sampleID = s, near_clustering = clustering_method,
                                 mapped_positions = nrow(as.data.frame(mapped)),
                                 near_clusters = nrow(near),
                                 adjusted_clusters = nrow(adjusted[[s]]),
                                 adjustment_bp = as.numeric(adj$learnt_adj_dist)[1])
  rm(mapped, near, adj); invisible(gc(verbose = FALSE))
}
write.csv(data.table::rbindlist(mapped_info), out("01_qc", "scTSS_cluster_QC.csv"),
          row.names = FALSE)

# -------- 7. MERGE CLUSTERS, IDENTIFY TWO REFERENCE REGIONS ------------------
log_info("Merging adjusted TSS clusters between the TWO PBMC samples")
merged <- scTSS::mergeTSS(unmerged_TSS_cluster_list = adjusted,
                          if_paired = FALSE, ncore = NCORES)
saveRDS(merged, out("02_scTSS", "PBMC_mergedTSS.rds"))
mt <- as.data.frame(merged$merged_TSS_cluster_table)
need <- c("seqnames", "tss5prime", "width", "strand")
if (!all(need %in% colnames(mt))) stop("Unexpected mergeTSS columns")
mt$seqnames <- as.character(mt$seqnames)
mt$strand <- as.character(mt$strand)
mt$tss5prime <- as.integer(mt$tss5prime)
mt$width <- as.integer(mt$width)
mt$start <- ifelse(mt$strand == "-", mt$tss5prime - mt$width + 1L, mt$tss5prime)
mt$end <- ifelse(mt$strand == "-", mt$tss5prime, mt$tss5prime + mt$width - 1L)
mt$cluster_key <- paste(mt$seqnames, mt$tss5prime, mt$width, mt$strand, sep = "|")
if (anyDuplicated(mt$cluster_key)) stop("mergeTSS returned duplicate unified cluster identifiers")

# Explicit strand-independent match to supplied reference intervals. GTF will
# still restrict counted features to the DHX30 gene ID.
ref_gr <- GenomicRanges::GRanges(
  seqnames = REF$seqnames,
  ranges = IRanges::IRanges(pmax(1L, REF$start - REFERENCE_FLANK_BP),
                            REF$end + REFERENCE_FLANK_BP))
cluster_gr <- GenomicRanges::GRanges(
  seqnames = mt$seqnames,
  ranges = IRanges::IRanges(mt$start, mt$end), strand = mt$strand)
# Note: compare ranges ignoring strand because candidate strand has not been
# independently confirmed in the supplied reference regions.
h <- GenomicRanges::findOverlaps(cluster_gr, ref_gr, ignore.strand = TRUE)
assigned <- mt[0, , drop = FALSE]
if (length(h)) {
  assigned <- mt[S4Vectors::queryHits(h), , drop = FALSE]
  assigned$candidate <- REF$candidate[S4Vectors::subjectHits(h)]
}
if (anyDuplicated(assigned$cluster_key)) stop("A merged cluster maps to both reference regions")
write.csv(assigned, out("02_scTSS", "DHX30_candidate_cluster_matches.csv"), row.names = FALSE)
missing_c <- setdiff(REF$candidate, unique(assigned$candidate))
if (length(missing_c)) {
  stop("No adjusted scTSS cluster matched candidate(s): ",
       paste(missing_c, collapse = ", "), ".\n",
       "Inspect scTSS merged clusters and the genome build. Do not label ",
       "unmatched regions as quantified TSSs.")
}
log_info("Merged cluster match totals: ",
         paste(names(table(assigned$candidate)), table(assigned$candidate), collapse = "; "))

# -------- 8. QUANTIFY SELECTED DHX30 TSS CLUSTERS, SAMPLE BY SAMPLE ---------
# Exactly the same set of unified merged clusters is used for both PBMCs.
# For a specific sample, include only merged clusters that have valid original
# near-site coordinates in that sample (missing clusters imply zero evidence).
quantified <- list()
feature_meta <- list()
for (s in SAMPLE_IDS) {
  per <- as.data.frame(merged$cluster_to_region[[s]])
  if (!all(c(need, "org_start", "org_end") %in% colnames(per))) {
    stop("Unexpected cluster_to_region columns for ", s)
  }
  per$cluster_key <- paste(as.character(per$seqnames), as.integer(per$tss5prime),
                           as.integer(per$width), as.character(per$strand), sep = "|")
  per <- per[per$cluster_key %in% assigned$cluster_key &
               !is.na(per$org_start) & !is.na(per$org_end), , drop = FALSE]
  if (!nrow(per)) {
    stop("No valid original near-site intervals in ", s,
         " for selected DHX30 regions. This run cannot quantify this sample.")
  }
  if (anyDuplicated(per$cluster_key))
    stop("Repeated merged TSS cluster key in sample ", s, "; cannot safely count")
  per <- per[, c(need, "org_start", "org_end"), drop = FALSE]
  log_info("quantifyTSS: ", s, " with ", nrow(per), " matched merged clusters")
  q <- scTSS::quantifyTSS(
    anno_path = GTF, bam_path = BAMS[[s]], tss_clusters = per,
    cell_meta = cell_meta[[s]][, c("barcode", "sampleID", "condition", "cell_type")],
    gene_of_interest = GENE_ID, read_number = MIN_TSS_READS,
    reads_percentage = MIN_TSS_READ_PERCENT, if_paired = FALSE, ncore = NCORES)
  if (is.null(q$TSS_cluster_counts) || is.null(q$Column_meta))
    stop("Incomplete quantifyTSS output for ", s)
  quantified[[s]] <- q
  saveRDS(q, out("02_scTSS", paste0(s, "_quantified.rds")))
}

# -------- 9. COLLATE TRUE scTSS OUTPUT INTO 2-REGION COUNT MATRIX -----------
# scTSS TSS_cluster_counts is a data.table with feature ID column TSS_clusters
# and sample-prefixed barcode columns. Parse those official feature IDs.
parse_feature_id <- function(ids) {
  if (!length(ids)) {
    return(data.frame(seqnames = character(), gene_id = character(),
                      tss5prime = character(), width = character(),
                      strand = character(), cluster_key = character()))
  }
  pieces <- strsplit(as.character(ids), ":", fixed = TRUE)
  out <- do.call(rbind, lapply(pieces, function(x) {
    if (length(x) != 5) return(rep(NA_character_, 5))
    x
  }))
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  names(out) <- c("seqnames", "gene_id", "tss5prime", "width", "strand")
  out$gene_id <- sub("\\..*$", "", out$gene_id)
  out$cluster_key <- paste(out$seqnames, out$tss5prime, out$width,
                           out$strand, sep = "|")
  out
}
count_rows <- list()
quant_qc <- list()
for (s in SAMPLE_IDS) {
  q <- quantified[[s]]
  t <- as.data.frame(q$TSS_cluster_counts, check.names = FALSE)
  if (!"TSS_clusters" %in% names(t)) stop("TSS_clusters column not found for ", s)
  if (!all(as.character(q$Column_meta$barcode) %in% names(t)))
    stop("scTSS Column_meta barcodes disagree with count columns for ", s)
  ids <- as.character(t$TSS_clusters)
  f <- parse_feature_id(ids)
  f$TSS_clusters <- ids
  f$candidate <- assigned$candidate[match(f$cluster_key, assigned$cluster_key)]
  f <- f[f$gene_id == GENE_ID & !is.na(f$candidate), , drop = FALSE]
  write.csv(f, out("02_scTSS", paste0(s, "_quantified_feature_mapping.csv")),
            row.names = FALSE)
  feature_meta[[s]] <- f
  meta <- as.data.frame(q$Column_meta)
  if (!"barcode" %in% names(meta)) stop("scTSS Column_meta lacks barcode")
  sample_cells <- cell_meta[[s]]
  expected_cols <- paste(s, sample_cells$barcode, sep = "_")
  actual_cols <- setdiff(names(t), "TSS_clusters")
  matched <- intersect(expected_cols, actual_cols)
  match_frac <- length(matched) / length(expected_cols)
  if (match_frac < 0.95) {
    stop("Less than 95% of Seurat barcodes match scTSS count columns for ", s,
         ": ", round(100 * match_frac, 1), "%. Check barcode conventions.")
  }
  out_counts <- data.frame(scTSS_barcode = expected_cols,
                           TSS1_count = 0, TSS2_count = 0,
                           stringsAsFactors = FALSE)
  if (nrow(f)) {
    for (candidate in REF$candidate) {
      ii <- which(f$candidate == candidate)
      if (!length(ii)) next
      feature_row <- match(f$TSS_clusters[ii], ids)
      feature_vals <- as.matrix(t[feature_row, matched, drop = FALSE])
      suppressWarnings(storage.mode(feature_vals) <- "numeric")
      if (anyNA(feature_vals) || any(feature_vals < 0))
        stop("Non-numeric/negative scTSS count for ", s)
      summed <- colSums(feature_vals)
      target <- if (candidate == "TSS1_upstream") "TSS1_count" else "TSS2_count"
      out_counts[[target]][match(matched, expected_cols)] <- summed
    }
  }
  count_rows[[s]] <- out_counts
  quant_qc[[s]] <- data.frame(sampleID = s, seurat_cells = length(expected_cols),
                              scTSS_matched_cells = length(matched),
                              matched_fraction = match_frac,
                              selected_quant_features = nrow(f),
                              TSS1_count = sum(out_counts$TSS1_count),
                              TSS2_count = sum(out_counts$TSS2_count))
}
write.csv(data.table::rbindlist(quant_qc), out("01_qc", "scTSS_quantification_QC.csv"),
          row.names = FALSE)
count_df <- as.data.frame(data.table::rbindlist(count_rows))
idx <- match(pbmc$scTSS_barcode, count_df$scTSS_barcode)
if (anyNA(idx)) stop("One or more PBMC cells could not be found in count matrix")
pbmc$TSS1_count <- count_df$TSS1_count[idx]
pbmc$TSS2_count <- count_df$TSS2_count[idx]
pbmc$TSS_total <- pbmc$TSS1_count + pbmc$TSS2_count
pbmc$TSS1_detected <- as.integer(pbmc$TSS1_count > 0)
pbmc$TSS2_detected <- as.integer(pbmc$TSS2_count > 0)
pbmc$DHX30_TSS_detected <- as.integer(pbmc$TSS_total > 0)
pbmc$TSS_detection_class <- factor(ifelse(
  pbmc$TSS1_detected == 1 & pbmc$TSS2_detected == 1, "Both",
  ifelse(pbmc$TSS1_detected == 1, "TSS1 only",
         ifelse(pbmc$TSS2_detected == 1, "TSS2 only", "Neither"))),
  levels = c("Neither", "TSS1 only", "TSS2 only", "Both"))
pbmc$TSS1_usage <- ifelse(pbmc$TSS_total >= MIN_CELL_TOTAL_FOR_USAGE,
                          pbmc$TSS1_count / pbmc$TSS_total, NA_real_)
pbmc$TSS2_usage <- ifelse(pbmc$TSS_total >= MIN_CELL_TOTAL_FOR_USAGE,
                          pbmc$TSS2_count / pbmc$TSS_total, NA_real_)
pbmc$TSS2_usage_strict <- ifelse(pbmc$TSS_total >= MIN_CELL_TOTAL_FOR_SENSITIVITY,
                                 pbmc$TSS2_count / pbmc$TSS_total, NA_real_)

# Important QC: absence of either region must be displayed, not substituted with
# old regional-overlap estimates.
if (sum(pbmc$TSS1_count) == 0 || sum(pbmc$TSS2_count) == 0) {
  log_info("WARNING: at least one candidate has zero scTSS counts in both PBMC samples.")
}

# -------- 10. SAVE CELL-LEVEL AND PSEUDOBULK TABLES --------------------------
md <- pbmc[[]]
md$seurat_cell <- rownames(md)
cell_cols <- c("seurat_cell", "sampleID", "timepoint", "cell_type", "RNA_cluster",
               "raw_barcode", "scTSS_barcode", "TSS1_count", "TSS2_count", "TSS_total",
               "TSS1_detected", "TSS2_detected", "DHX30_TSS_detected", "TSS_detection_class",
               "TSS1_usage", "TSS2_usage", "TSS2_usage_strict")
write.csv(md[, cell_cols], out("03_tables", "DHX30_PBMC_per_cell_TSS_counts_usage.csv"),
          row.names = FALSE, na = "NA")
# Non-overlapping, complete 2-row count matrix for export.
full_mat <- rbind(TSS1_upstream = md$TSS1_count, TSS2_internal = md$TSS2_count)
colnames(full_mat) <- md$scTSS_barcode
saveRDS(full_mat, out("05_objects", "DHX30_two_region_by_cell_matrix.rds"))
write.csv(full_mat, out("03_tables", "DHX30_two_region_by_cell_matrix.csv"))

pb_summary <- function(df, by) {
  dat <- data.table::as.data.table(df)
  r <- dat[, .(
    n_cells = .N,
    n_TSS_positive_cells = sum(TSS_total > 0),
    n_TSS1_positive_cells = sum(TSS1_count > 0),
    n_TSS2_positive_cells = sum(TSS2_count > 0),
    TSS1_count = sum(TSS1_count),
    TSS2_count = sum(TSS2_count),
    TSS_total = sum(TSS_total),
    n_usable_strict = sum(TSS_total >= MIN_CELL_TOTAL_FOR_SENSITIVITY)
  ), by = by]
  r[, `:=`(
    TSS1_fraction = fifelse(TSS_total > 0, TSS1_count / TSS_total, NA_real_),
    TSS2_fraction = fifelse(TSS_total > 0, TSS2_count / TSS_total, NA_real_),
    fraction_cells_with_signal = n_TSS_positive_cells / n_cells
  )]
  as.data.frame(r)
}
by_sample <- pb_summary(md, "sampleID")
by_sample$timepoint <- factor(unname(TIME_LABEL[by_sample$sampleID]),
                              levels = c("Baseline", "Later"))
by_type <- pb_summary(md, c("sampleID", "cell_type"))
by_type$timepoint <- factor(unname(TIME_LABEL[by_type$sampleID]),
                            levels = c("Baseline", "Later"))
by_type$qc_low_cell_count <- by_type$n_cells < MIN_CELLS_FOR_CELLTYPE_SUMMARY
write.csv(by_sample, out("03_tables", "DHX30_PBMC_sample_pseudobulk_usage.csv"), row.names = FALSE)
write.csv(by_type, out("03_tables", "DHX30_PBMC_celltype_pseudobulk_usage.csv"), row.names = FALSE)

# Baseline-to-later contrasts by cell type, only when that type is observed in
# both samples. Values are descriptive changes in a pair of specimens.
wide <- merge(by_type[by_type$sampleID == "SRR21545395",
                      c("cell_type", "n_cells", "TSS1_count", "TSS2_count", "TSS2_fraction")],
              by_type[by_type$sampleID == "SRR21545392",
                      c("cell_type", "n_cells", "TSS1_count", "TSS2_count", "TSS2_fraction")],
              by = "cell_type", suffixes = c("_baseline", "_later"))
wide$delta_TSS2_fraction_later_minus_baseline <- wide$TSS2_fraction_later -
  wide$TSS2_fraction_baseline
wide$delta_TSS2_percentage_points <- 100 * wide$delta_TSS2_fraction_later_minus_baseline
wide$interpretation <- "descriptive only; n=1 biological sample per timepoint"
write.csv(wide, out("03_tables", "DHX30_celltype_baseline_vs_later_descriptive.csv"),
          row.names = FALSE)
bs <- by_sample[match(c("SRR21545395", "SRR21545392"), by_sample$sampleID), ]
if (all(is.finite(bs$TSS2_fraction))) {
  delta <- 100 * (bs$TSS2_fraction[2] - bs$TSS2_fraction[1])
  log_info("Observed later-baseline TSS2 fraction delta = ", round(delta, 2),
           " percentage points; NO inferential p-value.")
}

# -------- 11. PLOTS: ONLY CELLS IN THE TWO PBMC SAMPLES ---------------------
emb <- Seurat::Embeddings(pbmc, reduction = "umap")
plotdat <- md[match(rownames(emb), rownames(md)), , drop = FALSE]
plotdat$UMAP_1 <- emb[, 1]
plotdat$UMAP_2 <- emb[, 2]
plotdat$timepoint <- factor(plotdat$timepoint, levels = c("Baseline", "Later"))
p_theme <- theme_classic(base_size = 12) +
  theme(strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"))
p_base <- ggplot(plotdat, aes(UMAP_1, UMAP_2)) + coord_equal() + p_theme
save_plot <- function(p, filename, width = 8, height = 6) {
  ggsave(out("04_figures", paste0(filename, ".png")), p,
         width = width, height = height, dpi = 320, limitsize = FALSE)
  ggsave(out("04_figures", paste0(filename, ".pdf")), p,
         width = width, height = height, limitsize = FALSE)
}

save_plot(p_base + geom_point(aes(colour = timepoint), size = 0.35, alpha = 0.75) +
            labs(title = "PBMC-only RNA UMAP: baseline vs later", colour = "Sample"),
          "01_PBMC_UMAP_timepoint")
save_plot(p_base + geom_point(aes(colour = cell_type), size = 0.35, alpha = 0.8) +
            labs(title = "PBMC-only RNA UMAP: cell types", colour = "Cell type"),
          "02_PBMC_UMAP_celltypes", 10, 7)
save_plot(p_base + geom_point(aes(colour = RNA_cluster), size = 0.35) +
            labs(title = "PBMC-only RNA UMAP: RNA clusters", colour = "Cluster"),
          "03_PBMC_UMAP_RNA_clusters")
save_plot(p_base + geom_point(aes(colour = cell_type), size = 0.3) +
            facet_wrap(~timepoint) +
            labs(title = "PBMC-only UMAP split by sample: cell types"),
          "04_PBMC_UMAP_celltypes_split", 12, 6)
save_plot(p_base + geom_point(aes(colour = TSS_detection_class), size = .32) +
            labs(title = "DHX30 TSS detection categories on PBMC-only UMAP",
                 colour = "Observed") + facet_wrap(~timepoint),
          "04b_PBMC_UMAP_joint_TSS_detection", 12, 6)

for (x in c("TSS1_detected", "TSS2_detected", "TSS1_count", "TSS2_count",
            "TSS_total", "TSS1_usage", "TSS2_usage", "TSS2_usage_strict")) {
  is_frac <- grepl("usage", x, fixed = TRUE)
  d <- plotdat
  if (grepl("count", x)) d[[x]] <- log1p(d[[x]])
  # NA fractions are intentionally grey. Zero-coverage cells have undefined
  # usage and MUST NOT be displayed as zero usage.
  p <- ggplot(d, aes(UMAP_1, UMAP_2)) +
    geom_point(aes(colour = .data[[x]]), size = 0.38, alpha = 0.85) +
    coord_equal() + p_theme +
    scale_colour_viridis_c(na.value = "grey86", limits = if(is_frac) c(0, 1) else NULL) +
    labs(title = paste("PBMC-only:", x),
         subtitle = if (is_frac) "Grey = no qualifying TSS counts; RNA UMAP" else
           if (grepl("count", x)) "Colour displays log1p(count)" else "0 = absent, 1 = detected",
         colour = x)
  save_plot(p, paste0("05_PBMC_UMAP_", x))
  if (x %in% c("TSS1_count", "TSS2_count", "TSS1_usage", "TSS2_usage")) {
    save_plot(p + facet_wrap(~timepoint),
              paste0("06_PBMC_UMAP_split_", x), width = 12, height = 6)
  }
}

# Gene-level DHX30 RNA expression (optional): only if feature ID present.
all_rna_features <- rownames(pbmc[[RNA_ASSAY]])
rna_gene <- intersect(c("DHX30", GENE_ID), all_rna_features)
if (length(rna_gene)) {
  d <- plotdat
  genevals <- Seurat::FetchData(pbmc, vars = rna_gene[1], cells = d$seurat_cell)[, 1]
  d$DHX30_RNA <- as.numeric(genevals)
  save_plot(ggplot(d, aes(UMAP_1, UMAP_2, colour = DHX30_RNA)) +
              geom_point(size = 0.35) + coord_equal() + p_theme +
              scale_colour_viridis_c(na.value = "grey85") +
              labs(title = "PBMC-only: DHX30 gene expression (RNA assay)"),
            "07_PBMC_UMAP_DHX30_RNA")
} else {
  log_info("DHX30 gene feature not found in Seurat RNA assay; no RNA expression UMAP.")
}

# Pseudobulk fraction plots: use sums of counts, NOT averages of per-cell ratios.
if (any(is.finite(by_sample$TSS2_fraction))) {
  sample_p <- ggplot(by_sample, aes(x = timepoint, y = TSS2_fraction)) +
    geom_col(width = 0.65, fill = "#467C99") +
    geom_text(aes(label = ifelse(is.na(TSS2_fraction), "NA",
                                 paste0(round(100*TSS2_fraction, 1), "%"))),
              vjust = -0.5) +
    scale_y_continuous(limits = c(0, 1.05), labels = function(z) paste0(100*z, "%")) +
    labs(title = "DHX30 TSS2: PBMC sample pseudobulk usage",
         subtitle = "One sample per time point; descriptive only",
         x = NULL, y = "TSS2 / (TSS1 + TSS2)") + p_theme
  save_plot(sample_p, "08_sample_TSS2_fraction", 7, 5)
  stack <- rbind(
    data.frame(timepoint = by_sample$timepoint, TSS = "TSS1 upstream",
               fraction = by_sample$TSS1_fraction),
    data.frame(timepoint = by_sample$timepoint, TSS = "TSS2 internal",
               fraction = by_sample$TSS2_fraction))
  save_plot(ggplot(stack, aes(x = timepoint, y = fraction, fill = TSS)) +
              geom_col(width=.65) + p_theme +
              scale_y_continuous(labels=function(z) paste0(round(100*z), "%")) +
              labs(title="DHX30 TSS1/TSS2 sample pseudobulk composition",
                   subtitle="Only the two specified PBMC samples; descriptive",
                   x=NULL, y="Fraction of matched TSS1 + TSS2 counts"),
            "08b_sample_stacked_TSS_composition", 7, 5)
}
ct <- by_type[by_type$n_cells >= MIN_CELLS_FOR_CELLTYPE_SUMMARY &
                is.finite(by_type$TSS2_fraction), , drop=FALSE]
if (nrow(ct)) {
  ct$cell_type <- factor(ct$cell_type, levels = unique(ct$cell_type[order(ct$cell_type)]))
  save_plot(ggplot(ct, aes(x = cell_type, y = TSS2_fraction, fill = timepoint)) +
              geom_col(position = position_dodge(width = .8), width = .7) +
              coord_flip() + p_theme +
              scale_y_continuous(limits = c(0, 1), labels = function(z) paste0(100*z, "%")) +
              labs(title = "DHX30 TSS2 usage by PBMC cell type",
                   subtitle = "Counts pooled within each sample x cell-type group",
                   x = "PBMC cell type", y = "TSS2 regional fraction"),
            "09_celltype_TSS2_fraction", 10, max(5, 0.4*length(unique(ct$cell_type)) + 2))
}
if (nrow(by_type)) {
  save_plot(ggplot(by_type, aes(x = cell_type, y = fraction_cells_with_signal,
                                fill = timepoint)) +
              geom_col(position = position_dodge(width = .8)) +
              coord_flip() + p_theme +
              labs(title = "Fraction of PBMCs with detected DHX30 TSS signal",
                   x = "PBMC cell type", y = "Fraction with any TSS1 or TSS2 count"),
            "10_celltype_DHX30_TSS_detection", 10,
            max(5, 0.4*length(unique(by_type$cell_type)) + 2))
}
# Per-cell distributions show heterogeneity but cells are not independent
# biological replicates; they are descriptive and include only detectable cells.
if (sum(is.finite(md$TSS2_usage)) > 1) {
  dist <- md[is.finite(md$TSS2_usage), , drop = FALSE]
  save_plot(ggplot(dist, aes(x = timepoint, y = TSS2_usage, fill = timepoint)) +
              geom_boxplot(outlier.shape = NA, alpha = 0.55) +
              geom_jitter(width = .18, height = 0, size = 0.45, alpha = .3) +
              facet_wrap(~cell_type) + p_theme +
              labs(title = "DHX30 TSS2 usage among informative PBMCs",
                   subtitle = "Cell observations are descriptive; no per-cell p values",
                   x = NULL, y = "Per-cell TSS2 fraction"),
            "11_celltype_percell_TSS2_fraction", 12, 8)
}

# -------- 12. ANALYSIS REPORT AND REPRODUCIBILITY ---------------------------
saveRDS(pbmc, out("05_objects", "PBMC_ONLY_DHX30_scTSS_annotated_Seurat.rds"))
saveRDS(quantified, out("05_objects", "PBMC_ONLY_scTSS_quantification_list.rds"))
writeLines(c(
  "OVCA DHX30: PBMC-ONLY scTSS RESULTS",
  "================================",
  "Included ONLY SRR21545395 baseline and SRR21545392 later (5' R2).",
  paste0("Expected reference assembly: ", GENOME_BUILD_EXPECTED),
  paste0("Reference guidance flank: ", REFERENCE_FLANK_BP, " bp"),
  "", "What was tested / quantified:",
  "* scTSS near-site quantification of DHX30 clusters associated with two",
  "  reference-guided intervals; counts are not the older raw region overlaps.",
  "* Within-sample descriptive pseudobulk TSS1/TSS2 fractions and detection.",
  "* Descriptive later-minus-baseline usage differences by sample/cell type.",
  "* RNA-only PBMC UMAP, not a UMAP inferred from only two TSS features.",
  "", "What was NOT statistically tested:",
  "* No confirmatory baseline-versus-later differential TSS usage p-value:",
  "  there is one specimen per condition, so biological variance cannot be",
  "  estimated. Treating cells as independent replicates would be pseudoreplication.",
  "* No confirmatory sample-by-cell-type interaction or cell-type DU p-values.",
  "* No assumption of equal detection efficiency for the two TSS regions.",
  "", "Critical QC before interpretation:",
  "* Confirm same genome build/GTF as the Cell Ranger BAMs.",
  "* Inspect adjusted clusters and candidate matches for both PBMC samples.",
  "* If fallback near-site clustering was used, repeat with TSSr for robustness.",
  "* Confirm PBMC cell-type annotations, barcode matching, UMAP mixing,",
  "  detected-cell fraction, sparse signal and coverage-dependent artifacts.",
  "* Zero TSS counts => NA relative usage, not 0% usage.",
  "* Consider sensitivity results with MIN_CELL_TOTAL_FOR_SENSITIVITY=3.",
  "", "Future replicated scTSS DUtest (not valid for present 1+1 design):",
  "  Combine >=2 biologically independent samples per condition, ideally more.",
  "  DU_input <- scTSS::SetMatrixNameSame(",
  "     Quantified_TSS_list = replicated_quantification_list,",
  "     exp_level = 0, filtering_level = 'sample')",
  "  du <- scTSS::DUtest(mat = DU_input$TSS_count_matrix,",
  "     col_meta = DU_input$col_meta, agg_level = 'bulk',",
  "     full_model = cbind(TSS_counts,gene_counts - TSS_counts) ~",
  "         condition + (1|sampleID),",
  "     base_model = cbind(TSS_counts,gene_counts - TSS_counts) ~",
  "         (1|sampleID), ncore = 1)",
  "  Review model design, replicate structure and FDR correction before use.",
  "", "Reproducibility:",
  paste0("scTSS package version: ", as.character(packageVersion("scTSS"))),
  paste0("Seurat package version: ", as.character(packageVersion("Seurat")))
), out("01_qc", "METHODS_RESULTS_AND_STATISTICAL_LIMITATIONS.txt"))
writeLines(capture.output(sessionInfo()), out("01_qc", "R_sessionInfo.txt"))
log_info("FINISHED. Outputs in: ", OUT_DIR)
