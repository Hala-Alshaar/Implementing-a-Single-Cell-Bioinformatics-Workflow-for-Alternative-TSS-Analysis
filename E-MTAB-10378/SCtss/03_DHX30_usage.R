library(Seurat)
library(dplyr)
library(tidyr)
source("config.R")
combined <- readRDS("results/TSS_integrated.rds")
features_use <- c(
  "chr3:ENSG00000132153:47803130:47803197:+",
  "chr3:ENSG00000132153:47824966:47825039:+"
)

# Seurat may sanitize feature names; stop rather than silently selecting another TSS.
stopifnot(all(features_use %in% rownames(combined[["TSS"]])))
# Original FetchData call uses normalized assay values.
DefaultAssay(combined) <- "TSS"

tss_data <- FetchData(
  combined,
  vars = c(features_use, "celltype", "condition")
)

colnames(tss_data)[1:2] <- c("TSS1", "TSS2")

combined$TSS1_usage <- tss_data$TSS1
combined$TSS2_usage <- tss_data$TSS2

combined$TSS_preference <- ifelse(
  combined$TSS1_usage > combined$TSS2_usage,
  "TSS1_high",
  "TSS2_high"
)

combined$TSS_preference[
  combined$TSS1_usage == 0 & combined$TSS2_usage == 0
] <- "No_TSS_detected"

# Nonzero ties retain the original TSS2_high classification.
summary_table <- tss_data %>%
  group_by(celltype, condition) %>%
  summarise(
    mean_TSS1 = mean(TSS1, na.rm = TRUE),
    mean_TSS2 = mean(TSS2, na.rm = TRUE),
    pct_TSS1_detected = mean(TSS1 > 0) * 100,
    pct_TSS2_detected = mean(TSS2 > 0) * 100,
    n_cells = n(),
    .groups = "drop"
  )

celltype_compare <- summary_table %>%
  dplyr::select(celltype, condition, mean_TSS1, mean_TSS2) %>%
  tidyr::pivot_wider(
    names_from = condition,
    values_from = c(mean_TSS1, mean_TSS2)
  ) %>%
  dplyr::mutate(
    log2FC_TSS1 = log2((mean_TSS1_Treatment + 1e-6) / 
                         (mean_TSS1_Control + 1e-6)),
    log2FC_TSS2 = log2((mean_TSS2_Treatment + 1e-6) / 
                         (mean_TSS2_Control + 1e-6))
  )
safe_wilcox <- function(x, condition) {
  
  # Need two groups
  if(length(unique(condition)) < 2)
    return(NA_real_)
  
  # Need observations in each group
  if(any(table(condition) == 0))
    return(NA_real_)
  
  tryCatch(
    wilcox.test(x ~ condition)$p.value,
    error = function(e) NA_real_
  )
}

wilcox_results <- tss_data %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(
    p_TSS1 = safe_wilcox(TSS1, condition),
    p_TSS2 = safe_wilcox(TSS2, condition),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    p_adj_TSS1 = p.adjust(p_TSS1, method = "BH"),
    p_adj_TSS2 = p.adjust(p_TSS2, method = "BH")
  )

final_table <- celltype_compare %>%
  left_join(wilcox_results, by = "celltype")


write.csv(summary_table, "results/TSS_usage_summary.csv", row.names = FALSE)
write.csv(final_table, "results/TSS_usage_final_table_by_celltype.csv", row.names = FALSE)
saveRDS(list(combined = combined, features_use = features_use, final_table = final_table),
        "results/DHX30_analysis.rds")
