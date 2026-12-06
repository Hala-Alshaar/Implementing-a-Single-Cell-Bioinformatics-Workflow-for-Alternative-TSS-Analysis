# ============================================================
# MITOCHONDRIAL-RELATED GENE EXPRESSION
# Ovarian PBMCs: Baseline vs After chemotherapy
# Cell Marker Accordion + Seurat module scores
# ============================================================

library(Seurat)
library(cellmarkeraccordion)
library(msigdbr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

set.seed(123)

# ============================================================
# 1. OUTPUT DIRECTORY
# ============================================================

source("config.R")
MITO_DIR <- file.path(BASE_DIR, "FINAL_PBMC_ANALYSIS", "Mitochondrial_analysis")

dir.create(
  MITO_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# Load the saved PBMC object if needed

pbmc_only <- readRDS(file.path(BASE_DIR, "FINAL_PBMC_ANALYSIS", "Objects", "OVCA_PBMC_only_DHX30.rds"))

DefaultAssay(pbmc_only) <- "RNA"

stopifnot(
  "condition" %in% colnames(pbmc_only[[]]),
  "PBMC_celltype" %in% colnames(pbmc_only[[]]),
  "umap_pbmc" %in% Reductions(pbmc_only)
)

print(table(pbmc_only$condition))

print(table(pbmc_only$PBMC_celltype))

# ============================================================
# 2. OBTAIN HUMAN MITOCHONDRIAL GENE SIGNATURES
# ============================================================

hallmark <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

go_bp <- msigdbr(
  species = "Homo sapiens",
  collection = "C5",
  subcollection = "GO:BP"
)

# Oxidative phosphorylation

oxphos_genes <- hallmark %>%
  dplyr::filter(
    gs_name == "HALLMARK_OXIDATIVE_PHOSPHORYLATION"
  ) %>%
  dplyr::pull(gene_symbol) %>%
  unique()

# Mitochondrial translation

mito_translation_genes <- go_bp %>%
  dplyr::filter(
    gs_name == "GOBP_MITOCHONDRIAL_TRANSLATION"
  ) %>%
  dplyr::pull(gene_symbol) %>%
  unique()

# Retain genes present in the RNA assay

available_genes <- rownames(pbmc_only[["RNA"]])

oxphos_genes <- intersect(
  oxphos_genes,
  available_genes
)

mito_translation_genes <- intersect(
  mito_translation_genes,
  available_genes
)

# Exclude DHX30 itself to avoid direct circularity

oxphos_genes <- setdiff(
  oxphos_genes,
  "DHX30"
)

mito_translation_genes <- setdiff(
  mito_translation_genes,
  "DHX30"
)

cat(
  "OXPHOS genes:",
  length(oxphos_genes), "\n"
)

cat(
  "Mitochondrial translation genes:",
  length(mito_translation_genes), "\n"
)

stopifnot(
  length(oxphos_genes) >= 10,
  length(mito_translation_genes) >= 10
)

# ============================================================
# 3. PREPARE CUSTOM MARKER TABLE
# ============================================================

mitochondrial_signatures <- rbind(
  
  data.frame(
    terms = "Oxidative_phosphorylation",
    Symbol = oxphos_genes
  ),
  
  data.frame(
    terms = "Mitochondrial_translation",
    Symbol = mito_translation_genes
  )
)

write.csv(
  mitochondrial_signatures,
  file.path(
    MITO_DIR,
    "01_mitochondrial_gene_signatures.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 4. ACCORDION: CONDITION-SPECIFIC GENE IMPACT
# ============================================================

pbmc_only <- accordion_custom(
  
  pbmc_only,
  
  marker_table = mitochondrial_signatures,
  
  category_column = "terms",
  
  marker_column = "Symbol",
  
  annotation_resolution = "cell",
  
  condition_group_info = "condition",
  
  annotation_name = "mitochondrial_condition"
)
library(Seurat)
library(cellmarkeraccordion)

ns <- asNamespace("cellmarkeraccordion")

patched_functions <- character()

for (fname in ls(ns, all.names = TRUE)) {
  
  fun <- get(fname, envir = ns)
  
  if (!is.function(fun) || is.primitive(fun)) next
  
  old_code <- paste(
    deparse(body(fun), width.cutoff = 500),
    collapse = "\n"
  )
  
  new_code <- gsub(
    "(GetAssayData\\s*\\([^)]*?)\\bslot\\s*=",
    "\\1layer =",
    old_code,
    perl = TRUE
  )
  
  if (!identical(old_code, new_code)) {
    
    body(fun) <- parse(text = new_code)[[1]]
    
    assignInNamespace(
      fname,
      fun,
      ns = "cellmarkeraccordion"
    )
    
    patched_functions <- c(
      patched_functions,
      fname
    )
  }
}

cat("Patched functions:\n")
print(patched_functions)

# ============================================================
# 5. ACCORDION: CELL TYPE AND CONDITION-SPECIFIC ANALYSIS
# ============================================================
pbmc_only <- cellmarkeraccordion::accordion_custom(
  
  pbmc_only,
  
  marker_table = mitochondrial_signatures,
  
  category_column = "terms",
  
  marker_column = "Symbol",
  
  annotation_resolution = "cell",
  
  condition_group_info = "condition",
  
  celltype_group_info = "PBMC_celltype",
  
  annotation_name = "mitochondrial_celltype_condition"
)

# Extract gene impact scores
mito_accordion <- pbmc_only@misc[["mitochondrial_celltype_condition"]][["cell_resolution"]][["detailed_annotation_info"]][["top_markers_per_celltype_cell"]]

mito_accordion <- as.data.frame(mito_accordion)

head(mito_accordion, 20)

colnames(mito_accordion)

dim(mito_accordion)

mito_accordion <- as.data.frame(mito_accordion)

print(head(mito_accordion, 20))

print(colnames(mito_accordion))

write.csv(
  mito_accordion,
  file.path(
    MITO_DIR,
    "02_Accordion_mitochondrial_gene_impact.csv"
  ),
  row.names = FALSE
)

# Save Accordion output

saveRDS(
  pbmc_only,
  file.path(
    MITO_DIR,
    "PBMC_mitochondrial_accordion.rds"
  )
)


# Experimental compatibility patch above is not part of the module-score pipeline.
