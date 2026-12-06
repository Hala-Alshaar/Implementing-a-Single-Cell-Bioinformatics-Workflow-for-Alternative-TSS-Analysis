# Requires a functioning CopyKAT installation; see README before rerunning.
source("config.R")
library(Seurat)
library(copykat)
output_dir <- tss_output_dir
obj <- readRDS(file.path(output_dir, "objects", "Seurat_DHX30_TSS_preference.rds"))
stopifnot(all(c("sample_id", "celltype", "celltype_final") %in% colnames(obj[[]])))
if (inherits(obj[["RNA"]], "Assay5")) obj <- JoinLayers(obj, assay = "RNA")
counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
stopifnot(!anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)))
samples <- c(paste0("ADC_", 1:5), paste0("SCC_", 1:3))
result_dir <- file.path(output_dir, "objects")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
run_one <- function(s) {
  cells <- colnames(obj)[obj$sample_id == s]
  mat <- counts[, cells, drop = FALSE]
  groups <- setNames(as.character(obj$celltype[match(cells, colnames(obj))]), cells)
  wd <- getwd(); on.exit(setwd(wd), add = TRUE)
  target <- file.path(output_dir, "copykat", s)
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  setwd(target)
  result <- copykat::copykat(rawmat = mat, id.type = "S", cell.group = groups,
    cell.line = "no", ngene.chr = 5, min.gene.per.cell = 200,
    sam.name = s, distance = "euclidean", norm.cell.names = "",
    output.seg = if (s == "ADC_1") "TRUE" else "FALSE",
    plot.genes = if (s == "ADC_1") "TRUE" else "FALSE", genome = "hg20",
    n.cores = if (s == "ADC_1") 4 else 8)
  saveRDS(result, file.path(result_dir, paste0("CopyKAT_", s, ".rds")))
}
status <- data.frame(sample_id = samples, status = "Not started")
for (i in seq_along(samples)) {
  status$status[i] <- tryCatch({run_one(samples[i]); "Completed"},
    error = function(e) paste("Failed:", conditionMessage(e)))
  write.csv(status, file.path(result_dir, "CopyKAT_run_status.csv"), row.names = FALSE)
}
