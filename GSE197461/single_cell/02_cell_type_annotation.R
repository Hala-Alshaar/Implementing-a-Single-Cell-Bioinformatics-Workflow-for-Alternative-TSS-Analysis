# Requires 01_harmony_integration.R; run in the same R session.
# ------------------------------------------------------------
# 16. FIND CLUSTER MARKERS
# ------------------------------------------------------------

# Seurat v5 objects may contain multiple RNA layers.
# Join layers before marker testing when applicable.

if (inherits(all_samples[["RNA"]], "Assay5")) {
  all_samples <- JoinLayers(
    all_samples,
    assay = "RNA"
  )
}

DefaultAssay(all_samples) <- "RNA"

Idents(all_samples) <- "seurat_clusters"

cluster_markers <- FindAllMarkers(
  all_samples,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  cluster_markers,
  file.path(table_dir, "Cluster_markers.csv"),
  row.names = FALSE
)

top_markers <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()

write.csv(
  top_markers,
  file.path(table_dir, "Top_10_cluster_markers.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 17. CELLMARKERACCORDION ANNOTATION
# ------------------------------------------------------------

accordion_result <- cellmarkeraccordion::accordion(
  data = all_samples,
  cluster_info = "seurat_clusters",
  assay = "RNA",
  species = "Human",
  tissue = NULL,
  annotation_resolution = "cluster",
  min_n_marker = 5,
  max_n_marker = 30,
  allow_unknown = TRUE,
  n_top_celltypes = 5,
  include_detailed_annotation_info = TRUE,
  plot = FALSE
)

# Save the complete package output for reproducibility.
saveRDS(
  accordion_result,
  file.path(object_dir, "CellMarkerAccordion_results.rds")
)

# Inspect the structure returned by your installed package version.
str(accordion_result, max.level = 3)

# Export package output for inspection.
capture.output(
  str(accordion_result, max.level = 5),
  file = file.path(table_dir, "CellMarkerAccordion_structure.txt")
)


# ------------------------------------------------------------
# 18. PREPARE CLUSTER ANNOTATION REVIEW TABLE
# ------------------------------------------------------------
#
# The exact structure of the CellMarkerAccordion return object
# can differ between package versions.
#
# This section deliberately does not guess the location of
# its cluster annotation field.
#
# First, export the cluster IDs and marker evidence.
# Complete the accordion_celltype column using the Accordion
# results and your marker review.
# ------------------------------------------------------------

cluster_ids <- sort(
  unique(as.character(all_samples$seurat_clusters))
)

annotation_review <- data.frame(
  seurat_clusters = cluster_ids,
  accordion_celltype = NA_character_,
  stringsAsFactors = FALSE
)

write.csv(
  annotation_review,
  file.path(table_dir, "cluster_annotation_review_template.csv"),
  row.names = FALSE
)

# If your Accordion function has already added
# accordion_per_cluster to the Seurat metadata, use it.
#
# Otherwise, inspect CellMarkerAccordion_results.rds and
# populate cluster_annotation_review_template.csv with the
# appropriate Accordion labels.

if (inherits(accordion_result, "Seurat")) {
  stopifnot(identical(colnames(accordion_result), colnames(all_samples)))
  if ("accordion_per_cluster" %in% colnames(accordion_result[[]]))
    all_samples$accordion_per_cluster <- accordion_result$accordion_per_cluster
}

if ("accordion_per_cluster" %in% colnames(all_samples@meta.data)) {
  
  accordion_map <- all_samples@meta.data %>%
    mutate(
      seurat_clusters = as.character(seurat_clusters),
      accordion_celltype = as.character(accordion_per_cluster)
    ) %>%
    group_by(seurat_clusters) %>%
    summarise(
      accordion_celltype = first(
        na.omit(accordion_celltype)
      ),
      .groups = "drop"
    )
  
  write.csv(
    accordion_map,
    file.path(table_dir, "accordion_cluster_annotations.csv"),
    row.names = FALSE
  )
  
} else {
  
  message(
    "Accordion labels were not found in Seurat metadata. ",
    "Review CellMarkerAccordion_results.rds and complete ",
    "cluster_annotation_review_template.csv."
  )
}


# ------------------------------------------------------------
# 19. IMPORT REVIEWED ACCORDION ANNOTATIONS
# ------------------------------------------------------------
#
# If accordion_per_cluster was present in the metadata,
# use the exported accordion_cluster_annotations.csv.
#
# Otherwise, complete cluster_annotation_review_template.csv
# and use that file.
# ------------------------------------------------------------

accordion_file <- file.path(
  table_dir,
  "accordion_cluster_annotations.csv"
)

review_file <- file.path(
  table_dir,
  "cluster_annotation_review_template.csv"
)

if (file.exists(accordion_file)) {
  
  reviewed_annotations <- read.csv(
    accordion_file,
    stringsAsFactors = FALSE
  )
  
} else {
  
  reviewed_annotations <- read.csv(
    review_file,
    stringsAsFactors = FALSE
  )
}

if (!all(c(
  "seurat_clusters",
  "accordion_celltype"
) %in% colnames(reviewed_annotations))) {
  stop("The reviewed annotation table has incorrect columns.")
}

reviewed_annotations$seurat_clusters <- as.character(
  reviewed_annotations$seurat_clusters
)

if (any(is.na(reviewed_annotations$accordion_celltype)) ||
    any(reviewed_annotations$accordion_celltype == "")) {
  stop(
    "Complete the Accordion annotation for every cluster ",
    "before proceeding to final annotation."
  )
}

if (!setequal(
  reviewed_annotations$seurat_clusters,
  cluster_ids
)) {
  stop("The annotation table does not contain exactly the current clusters.")
}


# ------------------------------------------------------------
# 20. ADD ACCORDION ANNOTATIONS TO SEURAT OBJECT
# ------------------------------------------------------------

accordion_lookup <- setNames(
  reviewed_annotations$accordion_celltype,
  reviewed_annotations$seurat_clusters
)

all_samples$celltype_accordion <- unname(
  accordion_lookup[
    as.character(all_samples$seurat_clusters)
  ]
)


# ------------------------------------------------------------
# 21. REVIEWED FINAL CELL TYPE ANNOTATIONS
# ------------------------------------------------------------

final_cluster_mapping <- c(
  
  "2"  = "CD4 T cells",
  
  "5"  = "CD8 T cells (tissue-resident/activated-like)",
  
  "8"  = "Secretory epithelial cells",
  
  "10" = "Secretory epithelial cells",
  
  "13" = "Cycling cells",
  
  "16" = "Fibroblasts",
  
  "18" = "Ciliated epithelial cells",
  
  "19" = "Rare epithelial cells (unresolved subtype)"
  
)

# Start with the Accordion labels.
all_samples$celltype_final <- all_samples$celltype_accordion

# Replace the reviewed clusters with your final annotations.
cluster_character <- as.character(all_samples$seurat_clusters)

for (cl in names(final_cluster_mapping)) {
  
  cells_to_update <- which(
    cluster_character == cl
  )
  
  if (length(cells_to_update) > 0) {
    
    all_samples$celltype_final[cells_to_update] <-
      final_cluster_mapping[[cl]]
  }
}

# Final object
all_samples_anno <- all_samples

# Set final identities
Idents(all_samples_anno) <- "celltype_final"


# ------------------------------------------------------------
# 22. CHECK FINAL ANNOTATIONS
# ------------------------------------------------------------

cat("\nFinal cell-type counts:\n")

print(
  table(
    all_samples_anno$celltype_final,
    useNA = "ifany"
  )
)

cluster_annotation_final <- all_samples_anno@meta.data %>%
  select(
    seurat_clusters,
    celltype_accordion,
    celltype_final
  ) %>%
  distinct() %>%
  arrange(as.numeric(as.character(seurat_clusters)))

print(cluster_annotation_final)

write.csv(
  cluster_annotation_final,
  file.path(table_dir, "FINAL_cluster_celltype_annotation.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------

saveRDS(all_samples_anno, file.path(object_dir, "GSE197461_FINAL_Harmony_annotated.rds"))
