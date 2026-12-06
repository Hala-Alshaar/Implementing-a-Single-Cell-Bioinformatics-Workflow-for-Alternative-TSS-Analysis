#redoing the analysis of single cell with the intergration step: 
# =========================
# 1. LOAD LIBRARIES
# =========================
library(tidyverse)
library(Seurat)
library(patchwork)
install.packages("data.table", repos="https://rdatatable.gitlab.io/data.table")
library(data.table)
library(ggplot2)
library(readxl)

# =========================
# 2. LOAD DATA (10X)
# =========================
control1 <- Read10X("Control1_filtered_feature_bc_matrix")
control2 <- Read10X("Control2_filtered_feature_bc_matrix")
treat1   <- Read10X("Treatment1_filtered_feature_bc_matrix")
treat2   <- Read10X("Treatment2_filtered_feature_bc_matrix")

# =========================
# 3. CREATE SEURAT OBJECTS
# =========================
c1 <- CreateSeuratObject(control1, project = "C1")
c2 <- CreateSeuratObject(control2, project = "C2")
t1 <- CreateSeuratObject(treat1, project = "T1")
t2 <- CreateSeuratObject(treat2, project = "T2")

c1$condition <- "Control"
c2$condition <- "Control"
t1$condition <- "Treatment"
t2$condition <- "Treatment"

# =========================
# 4. MERGE OBJECTS
# =========================
combined <- merge(
  x = c1,
  y = list(c2, t1, t2),
  add.cell.ids = c("C1", "C2", "T1", "T2"),
  project = "Control_vs_Treatment"
)

table(combined$condition)
table(combined$orig.ident)

# =========================
# 5. PREPARE FOR INTEGRATION (SPLIT LAYERS - Seurat v5)
# =========================
combined[["RNA"]] <- JoinLayers(combined[["RNA"]])
combined[["RNA"]] <- split(combined[["RNA"]], f = combined$condition)

# =========================
# 6. STANDARD PREPROCESSING (PER LAYER)
# =========================
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined)
combined <- ScaleData(combined)

combined <- RunPCA(combined)

# =========================
# 7. INTEGRATION (CCA)
# =========================
combined <- IntegrateLayers(
  object = combined,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca"
)

# =========================
# 8. CLUSTERING ON INTEGRATED SPACE
# =========================
combined <- FindNeighbors(combined, reduction = "integrated.cca", dims = 1:30)
combined <- FindClusters(combined, resolution = 0.5)
combined <- RunUMAP(combined, reduction = "integrated.cca", dims = 1:30)

# =========================
# 9. VISUALIZATION
# =========================
# this part because we had some problem with the plotting 
graphics.off()

png("umap_test.png", width = 1200, height = 900)

DimPlot(combined, group.by = "condition")

dev.off()
########
DimPlot(combined, group.by = "condition") # IN CASE THAT THERE IS NO ISSUES WE CAN USE THIS ONE 
DimPlot(combined, label = TRUE)

# =========================
# 10. DIFFERENTIAL EXPRESSION (Condition)
# =========================
combined <- JoinLayers(combined)

Idents(combined) <- "condition"

markers_condition <- FindMarkers(
  combined,
  ident.1 = "Treatment",
  ident.2 = "Control"
)

head(markers_condition)

top10 <- rownames(
  markers_condition %>%
    arrange(desc(avg_log2FC)) %>%
    head(10)
)
## ploting

deg <- markers_condition %>%
  mutate(
    gene = rownames(markers_condition),
    significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.25  ~ "Upregulated",
      p_val_adj < 0.05 & avg_log2FC < -0.25 ~ "Downregulated",
      TRUE ~ "Not significant"
    ),
    neg_log10_padj = -log10(p_val_adj)
  )

graphics.off()

png("DEG_volcano_plot.png", width = 1200, height = 900)

ggplot(deg, aes(x = avg_log2FC, y = neg_log10_padj, color = significance)) +
  geom_point(alpha = 0.7, size = 1.5) +
  scale_color_manual(
    values = c(
      "Upregulated" = "red",
      "Downregulated" = "blue",
      "Not significant" = "grey"
    )
  ) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  theme_classic() +
  labs(
    title = "Volcano Plot of Differentially Expressed Genes",
    x = "Average log2 Fold Change",
    y = "-log10 adjusted p-value",
    color = "Gene regulation"
  )

dev.off()
# =========================
# 11. CLUSTER MARKERS
# =========================
Idents(combined) <- "seurat_clusters"

markers_clusters <- FindAllMarkers(combined)
#==============================
#12 annotation 
#==============================
library(devtools)
install_github("TebaldiLab/cellmarkeraccordion", dependencies = TRUE)
library(cellmarkeraccordion)
library(tidyverse)
library(Seurat)
library(data.table)
library(ggplot2)
library(readxl)
#healthy database
data(accordion_marker) 
accordion_marker[1:5]
#disease database
data(disease_accordion_marker)
disease_accordion_marker[1:5]
#download Accordion database from the github page to our folder
acc_database <- download.file("https://github.com/TebaldiLab/shiny_cellmarkeraccordion/raw/main/data/accordion_marker.rda", destfile = "accordion_marker.rda")

#load the rda file
load("./accordion_marker.rda")
accordion_marker
combined <- JoinLayers(combined)
DefaultAssay(combined) <- "RNA"
combined[["RNA"]] <- as(combined[["RNA"]], Class = "Assay")

combined_anno <- cellmarkeraccordion::accordion(
  combined,
  species = "Human",
  tissue = "blood",
  annotation_resolution = "cluster",
  max_n_marker = 30,
  include_detailed_annotation_info = TRUE,
  plot = FALSE
)
names(combined_anno)
colnames(combined_anno@meta.data)
combined$celltype <- combined_anno$accordion_per_cluster
combined <- combined_anno
DimPlot(combined, group.by = "accordion_per_cluster", label = TRUE)
#ploting 
graphics.off()

png("umap_accordion_clear.png", width = 2400, height = 1800, res = 300)

DimPlot(
  combined,
  group.by = "accordion_per_cluster",
  label = TRUE,
  repel = TRUE,
  label.size = 5,
  pt.size = 0.4
) + NoLegend()

dev.off()

graphics.off()

png("FeaturePlot_DHX30.png", width = 2400, height = 1800, res = 300)

FeaturePlot(
  combined,
  features = "DHX30",
  pt.size = 0.4
)

dev.off()
## want to see the proportion of the cells in each condition 
combined$celltype <- Idents(combined)
DimPlot(combined, group.by = "celltype", label = TRUE) + NoLegend()
tab <- table(combined$accordion_per_cluster, combined$condition)
prop_tab <- prop.table(tab, margin = 2)  # normalize per condition
barplot(prop_tab,
        beside = TRUE,
        col = rainbow(nrow(prop_tab)),
        legend = rownames(prop_tab))
library(ggplot2)

p <- DimPlot(
  combined,
  group.by = "accordion_per_cluster",
  split.by = "condition",
  label = TRUE,
  repel = TRUE,
  label.size = 6,
  pt.size = 0.15,
  raster = FALSE
) +
  theme(
    text = element_text(size = 16),
    strip.text = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

ggsave(
  "UMAP_accordion_split_condition_highres.png",
  plot = p,
  width = 18,
  height = 8,
  dpi = 600
)
library(ggplot2)

df <- as.data.frame(prop_tab)
colnames(df) <- c("accordion_per_cluster", "Condition", "Proportion")

ggplot(df, aes(x = Condition, y = Proportion, fill = accordion_per_cluster )) +
  geom_bar(stat = "identity") +
  theme_minimal()
##
df <- as.data.frame(table(
  CellType = combined$celltype,
  Condition = combined$condition
))
df
library(ggplot2)

ggplot(df, aes(x = CellType, y = Freq, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylab("Number of cells")
### check the expression of dhx0
VlnPlot(
  combined,
  features = "DHX30",
  group.by = "accordion_per_cluster",
  split.by = "condition",
  pt.size = 0
)
## check the number of the cell that express DHX30
expr <- GetAssayData(combined, slot = "data")["DHX30", ]

num_expressing <- sum(expr > 0)
num_expressing


DotPlot(
  combined,
  features = "DHX30",
  group.by = "accordion_per_cluster"
) + RotatedAxis()
# # analyzing the tss clusters 
# tss <- outs
# tss_long <- tss %>%
#   dplyr::select(TSS_names, max_usage_con, max_usage, min_usage_con, min_usage) %>%
#   tidyr::pivot_longer(
#     cols = c(max_usage, min_usage),
#     names_to = "usage_type",
#     values_to = "usage_value"
#   )
# tss_long$condition <- ifelse(
#   tss_long$usage_type == "max_usage",
#   tss_long$max_usage_con,
#   tss_long$min_usage_con
# )
# ggplot(tss_long, aes(x = condition, y = usage_value, fill = condition)) +
#   geom_boxplot(outlier.size = 0.5) +
#   theme_classic() +
#   ylab("TSS usage") +
#   xlab("Condition")
# tss_long %>%
#   filter(grepl(":ENSG00000132153", TSS_names)) %>%
#   ggplot(aes(x = condition, y = usage_value, fill = condition)) +
#   geom_boxplot() +
#   geom_jitter(width = 0.1)
# ## focus on DHX30 
# df <- data.frame(
#   TSS = c(
#     "chr3:ENSG00000132153:47824966:47825039:+",
#     "chr3:ENSG00000132153:47803130:47803197:+"
#   ),
#   gene = "ENSG00000132153",
#   usage = c(0.79944700, 0.7363273),
#   condition = c("Treatment", "Control")
# )
# library(ggplot2)
# 
# ggplot(df, aes(x = TSS, y = usage, fill = condition)) +
#   geom_bar(stat = "identity", position = "dodge") +
#   theme_classic() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
#   ylab("TSS usage") +
#   xlab("Transcription Start Site")
# ggplot(df, aes(x = condition, y = usage, group = TSS, color = TSS)) +
#   geom_point(size = 3) +
#   geom_line() +
#   theme_classic() +
#   ylab("TSS usage") +
#   xlab("Condition")
# ggplot(df, aes(x = condition, y = usage, fill = TSS)) +
#   geom_bar(stat = "identity") +
#   theme_classic() +
#   ylab("Usage fraction")
# ### here i wanted to study all genes that has two TSS 
# ### =========================
# ### 🧬 1. LOAD LIBRARIES
# ### =========================
# library(dplyr)
# library(tidyr)
# library(stringr)
# library(Seurat)
# library(pheatmap)
# library(AnnotationDbi)
# library(org.Hs.eg.db)
# BiocManager::install("org.Hs.eg.db")
# 
# 
# ### =========================
# ### 🧬 2. EXTRACT GENE ID
# ### =========================
# tss$gene <- sub(".*:(ENSG[0-9]+):.*", "\\1", tss$TSS_names)
# 
# ### =========================
# ### 🔥 3. COMPUTE SWITCHING STRENGTH
# ### =========================
# tss <- tss %>%
#   mutate(switch_strength = abs(max_usage - min_usage))
# 
# ### =========================
# ### 🧬 4. KEEP GENES WITH ≥2 TSS + SIGNIFICANT
# ### =========================
# tss_multi <- tss %>%
#   filter(pval < 0.01) %>%
#   group_by(gene) %>%
#   filter(n() >= 2) %>%
#   ungroup()
# 
# ### =========================
# ### 🔥 5. RANK SWITCHING GENES
# ### =========================
# switch_genes <- tss_multi %>%
#   group_by(gene) %>%
#   summarise(score = sum(switch_strength), .groups = "drop") %>%
#   arrange(desc(score)) %>%
#     pull(gene)
# 
# ### =========================
# ### 🧠 6. GET CELL TYPE EXPRESSION
# ### =========================
# expr_celltype <- AverageExpression(
#   combined,
#   group.by = "celltype"
# )$RNA
# 
# ### =========================
# ### 🔥 7. CONVERT ENSG → SYMBOL (NO BioMart)
# ### =========================
# mapping <- AnnotationDbi::select(
#   org.Hs.eg.db,
#   keys = switch_genes,
#   columns = c("SYMBOL"),
#   keytype = "ENSEMBL"
# )
# 
# mapping <- mapping[!is.na(mapping$SYMBOL), ]
# switch_genes_symbol <- unique(mapping$SYMBOL)
# 
# ### =========================
# ### 🧬 8. SUBSET EXPRESSION MATRIX
# ### =========================
# expr_switch <- expr_celltype[
#   rownames(expr_celltype) %in% switch_genes_symbol,
# ]
# 
# ### =========================
# ### 🚨 9. SAFETY CHECK
# ### =========================
# if (nrow(expr_switch) == 0) {
#   stop("❌ No overlap between switching genes and Seurat expression matrix")
# }
# 
# cat("✔ Genes in heatmap:", nrow(expr_switch), "\n")
# expr_switch <- as.matrix(expr_switch)
# 
# # replace NA / Inf
# expr_switch[is.na(expr_switch)] <- 0
# expr_switch[is.infinite(expr_switch)] <- 0
# expr_switch <- expr_switch[apply(expr_switch, 1, sd) > 0, ]
# ### =========================
# ### 📊 10. HEATMAP
# ### =========================
# pheatmap(
#   expr_switch,
#   scale = "row",
#   clustering_distance_rows = "correlation",
#   clustering_distance_cols = "correlation"
# )
# 
# ##
# combined$group <- paste(combined$celltype, combined$condition, sep = "_")
# table(combined$group)
# pb <- AggregateExpression(
#   combined,
#   group.by = "group",
#   assays = "RNA",
#   slot = "counts"
# )$RNA
# pb_switch <- pb[rownames(pb) %in% switch_genes_symbol, ]
# library(pheatmap)
# any(is.na(pb_switch))
# any(is.infinite(pb_switch))
# pb_switch <- as.matrix(pb_switch)
# 
# # replace NA / Inf
# pb_switch[is.na(pb_switch)] <- 0
# pb_switch[is.infinite(pb_switch)] <- 0
# 
# # remove zero-variance genes (CRITICAL)
# pb_switch <- pb_switch[apply(pb_switch, 1, sd) > 0, ]
# pheatmap(
#   pb_switch,
#   scale = "row",
#   clustering_distance_rows = "correlation",
#   clustering_distance_cols = "correlation"
# )
# tss$gene <- sub(".*:(ENSG[0-9]+):.*", "\\1", tss$TSS_names)
# 
# tss_sig <- tss %>%
#   filter(pval < 0.01) %>%
#   mutate(switch_strength = abs(max_usage - min_usage)) %>%
#   group_by(gene) %>%
#   summarise(tss_score = sum(switch_strength), .groups = "drop")
# expr_celltype <- AverageExpression(combined, group.by = "celltype")$RNA
# mapping_genes <- AnnotationDbi::select(
#   org.Hs.eg.db,
#   keys = tss_sig$gene,
#   columns = "SYMBOL",
#   keytype = "ENSEMBL"
# )
# 
# mapping_genes <- mapping_genes[!is.na(mapping_genes$SYMBOL), ]
# 
# switch_symbols <- unique(mapping_genes$SYMBOL)
# top_tss <- tss_sig %>% arrange(desc(tss_score)) %>% head(20)
# 
# ggplot(top_tss, aes(x = reorder(gene, tss_score), y = tss_score)) +
#   geom_bar(stat = "identity", fill = "firebrick") +
#   coord_flip() +
#   theme_classic() +
#   labs(title = "A: Promoter switching (bulk TSS)", x = "Gene", y = "Switch score")
# expr_switch <- expr_celltype[rownames(expr_celltype) %in% switch_symbols, ]
# 
# pheatmap(
#   expr_switch,
#   scale = "row",
#   clustering_distance_rows = "correlation",
#   clustering_distance_cols = "correlation",
#   main = "B: Expression of switching genes across cell types"
# )
# combined$group <- paste(combined$celltype, combined$condition, sep = "_")
# 
# pb <- AggregateExpression(
#   combined,
#   group.by = "group",
#   assays = "RNA"
# )$RNA
# 
# pb_switch <- pb[rownames(pb) %in% switch_symbols, ]
# pb_switch <- as.matrix(pb_switch)
# celltypes <- unique(combined$celltype)
# 
# switch_score <- data.frame()
# 
# for (ct in celltypes) {
#   
#   ctrl <- paste(ct, "Control", sep = "_")
#   trt  <- paste(ct, "Treatment", sep = "_")
#   
#   if (ctrl %in% colnames(pb_switch) & trt %in% colnames(pb_switch)) {
#     
#     score <- mean(pb_switch[, trt] - pb_switch[, ctrl], na.rm = TRUE)
#     
#     switch_score <- rbind(
#       switch_score,
#       data.frame(celltype = ct, score = score)
#     )
#   }
# }
# ggplot(switch_score, aes(x = reorder(celltype, score), y = score)) +
#   geom_bar(stat = "identity", fill = "steelblue") +
#   coord_flip() +
#   theme_classic() +
#   labs(title = "C: Cell-type switching impact score",
#        x = "Cell type",
#        y = "TSS-associated expression change")
# ##
# switch_score$abs_score <- switch_score$score
# 
# ggplot(switch_score, aes(x = reorder(celltype, abs_score), y = abs_score)) +
#   geom_bar(stat = "identity", fill = "darkgreen") +
#   coord_flip() +
#   theme_classic() +
#   labs(
#     title = "Cell-type-specific promoter switching impact",
#     x = "Cell type",
#     y = "Switching impact score (|Δ expression|)"
#   )
# colnames(switch_score)
# head(switch_score)
# 
# ##
# FeaturePlot(combined, c("DHX30"))
# DimPlot(combined, group.by = "celltype", label = TRUE) + NoLegend()
# ##
# df <- as.data.frame(table(
#   CellType = combined$celltype,
#   Condition = combined$condition
# ))
# df
# library(ggplot2)
# 
# 
# VlnPlot(
#   combined,
#   features ="DHX30",
#   group.by = "celltype"
# )
# DotPlot(
#   combined_anno,
#   features = "DHX30",
#   group.by = "accordion_per_cluster",
#   split.by = "condition"
# ) + RotatedAxis()
# 
# # Create the new grouping variable
# combined_anno$celltype_condition <- paste(combined_anno$celltype, combined_anno$condition, sep = "_")
# 
# # Set this new column as the active identity (optional, but makes plotting easier)
# DotPlot(
#   combined_anno, 
#   features = "DHX30", 
#   group.by = "accordion_per_cluster", 
#   split.by = "condition", 
#   cols = c("grey80", "darkred"),
#   dot.scale = 8
# ) + 
#   RotatedAxis() +
#   theme_bw() +
#   theme(
#     axis.text.x = element_text(size = 10, face = "bold", angle = 45, hjust = 1),
#     axis.title.x = element_text(face = "bold"),
#     legend.position = "right"
#   ) +
#   labs(
#     title = "DHX30: Expression Shift by Condition",
#     x = "Cell Type",
#     y = "Gene",
#     color = "Avg Expression",
#     size = "% Cells"
#   )
# FeaturePlot(combined_anno, features = "DHX30", split.by = "condition")
# #or to see the celltype 
# 
