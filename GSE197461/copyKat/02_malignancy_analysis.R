# Uses existing per-sample CopyKAT RDS files, not a new inference run.
source("config.R")
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
output_dir <- tss_output_dir
DHX30_copykat_save_dir <- file.path(output_dir, "objects")
DHX30_mal_obj <- readRDS(file.path(DHX30_copykat_save_dir, "Seurat_DHX30_TSS_preference.rds"))
stopifnot(all(c("celltype", "celltype_final", "sample_id") %in% colnames(DHX30_mal_obj[[]])))
  # Combine CopyKAT predictions from all samples
  # --------------------------------------------
  
  DHX30_copykat_samples <- c(
    "ADC_1", "ADC_2", "ADC_3", "ADC_4",
    "ADC_5", "SCC_1", "SCC_2", "SCC_3"
  )
  
  DHX30_copykat_prediction_list <- lapply(
    DHX30_copykat_samples,
    function(sample_name) {
      
      result_file <- file.path(
        DHX30_copykat_save_dir,
        paste0("CopyKAT_", sample_name, ".rds")
      )
      
      sample_result <- readRDS(result_file)
      
      prediction <- sample_result$prediction
      
      data.frame(
        barcode = as.character(prediction$cell.names),
        CopyKAT_class = as.character(prediction$copykat.pred),
        sample_id = sample_name,
        stringsAsFactors = FALSE
      )
    }
  )
  
  DHX30_copykat_all_predictions <- dplyr::bind_rows(
    DHX30_copykat_prediction_list
  )
  
  # Check combined predictions
  dim(DHX30_copykat_all_predictions)
  
  table(
    DHX30_copykat_all_predictions$sample_id,
    DHX30_copykat_all_predictions$CopyKAT_class
  )
  
  # Check duplicated barcodes
  sum(duplicated(DHX30_copykat_all_predictions$barcode))
  
  # Check matching against the original Seurat object
  sum(
    DHX30_copykat_all_predictions$barcode %in%
      colnames(DHX30_mal_obj)
  )
  
  # Save the combined prediction table
  write.csv(
    DHX30_copykat_all_predictions,
    file.path(
      DHX30_copykat_save_dir,
      "CopyKAT_all_samples_predictions.csv"
    ),
    row.names = FALSE
  )
  
  saveRDS(
    DHX30_copykat_all_predictions,
    file.path(
      DHX30_copykat_save_dir,
      "CopyKAT_all_samples_predictions.rds"
    )
  )  
  # --------------------------------------------------
  # Add CopyKAT predictions to a separate Seurat object
  # --------------------------------------------------
  
  DHX30_mal_copykat_obj <- DHX30_mal_obj
  
  # Match predictions to Seurat cells using exact barcodes
  DHX30_copykat_match <- match(
    colnames(DHX30_mal_copykat_obj),
    DHX30_copykat_all_predictions$barcode
  )
  
  # Check that every cell has a matching prediction
  stopifnot(!anyDuplicated(DHX30_copykat_all_predictions$barcode), !anyNA(DHX30_copykat_match))
  
  # Add CopyKAT classification
  DHX30_mal_copykat_obj$CopyKAT_class <-
    DHX30_copykat_all_predictions$CopyKAT_class[
      DHX30_copykat_match
    ]
  
  # Check sample IDs also agree
  DHX30_copykat_sample_check <- all(
    as.character(DHX30_mal_copykat_obj$sample_id) ==
      DHX30_copykat_all_predictions$sample_id[DHX30_copykat_match]
  )
  
  print(DHX30_copykat_sample_check)
  
  # Define epithelial CopyKAT categories
  DHX30_mal_copykat_obj$DHX30_malignancy_candidate <- NA_character_
  
  DHX30_mal_copykat_obj$DHX30_malignancy_candidate[
    DHX30_mal_copykat_obj$celltype == "Epithelial" &
      DHX30_mal_copykat_obj$CopyKAT_class == "aneuploid"
  ] <- "Aneuploid_epithelial_candidate"
  
  DHX30_mal_copykat_obj$DHX30_malignancy_candidate[
    DHX30_mal_copykat_obj$celltype == "Epithelial" &
      DHX30_mal_copykat_obj$CopyKAT_class == "diploid"
  ] <- "Diploid_epithelial_candidate"
  
  DHX30_mal_copykat_obj$DHX30_malignancy_candidate[
    DHX30_mal_copykat_obj$celltype == "Epithelial" &
      DHX30_mal_copykat_obj$CopyKAT_class == "not.defined"
  ] <- "Undefined_epithelial"
  
  # Summary across all cell types and samples
  DHX30_copykat_celltype_summary <- as.data.frame(
    table(
      sample_id = DHX30_mal_copykat_obj$sample_id,
      celltype = DHX30_mal_copykat_obj$celltype,
      CopyKAT_class = DHX30_mal_copykat_obj$CopyKAT_class
    )
  )
  
  # Identify epithelial cells
  DHX30_copykat_epithelial_cells <- (
    DHX30_mal_copykat_obj$celltype == "Epithelial"
  )
  
  # Create summary using the same filter for both variables
  DHX30_copykat_epithelial_summary <- as.data.frame(
    table(
      sample_id = DHX30_mal_copykat_obj$sample_id[
        DHX30_copykat_epithelial_cells
      ],
      CopyKAT_class = DHX30_mal_copykat_obj$CopyKAT_class[
        DHX30_copykat_epithelial_cells
      ]
    )
  )
  
  # Display results
  print(DHX30_copykat_epithelial_summary)
  
  # Save summary
  write.csv(
    DHX30_copykat_epithelial_summary,
    file.path(
      DHX30_copykat_save_dir,
      "CopyKAT_epithelial_summary_all_samples.csv"
    ),
    row.names = FALSE
  )
  # Calculate percentages within each sample
  DHX30_copykat_epithelial_percentages <- DHX30_copykat_epithelial_summary %>%
    dplyr::group_by(sample_id) %>%
    dplyr::mutate(
      total_epithelial_cells = sum(Freq),
      percentage = 100 * Freq / total_epithelial_cells
    ) %>%
    dplyr::ungroup()
  
  print(DHX30_copykat_epithelial_percentages)
  
  # Save percentages
  write.csv(
    DHX30_copykat_epithelial_percentages,
    file.path(
      DHX30_copykat_save_dir,
      "CopyKAT_epithelial_percentages_all_samples.csv"
    ),
    row.names = FALSE
  )
  # CopyKAT classification by epithelial subtype and sample
  
  DHX30_copykat_subtype_summary <- DHX30_mal_copykat_obj@meta.data %>%
    dplyr::filter(
      celltype == "Epithelial",
      !is.na(celltype_final)
    ) %>%
    dplyr::group_by(
      sample_id,
      celltype_final,
      CopyKAT_class
    ) %>%
    dplyr::summarise(
      number_of_cells = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::group_by(sample_id, celltype_final) %>%
    dplyr::mutate(
      total_subtype_cells = sum(number_of_cells),
      percentage = 100 * number_of_cells / total_subtype_cells
    ) %>%
    dplyr::ungroup()
  
  print(DHX30_copykat_subtype_summary, n = 100)
  
  write.csv(
    DHX30_copykat_subtype_summary,
    file.path(
      DHX30_copykat_save_dir,
      "CopyKAT_epithelial_subtype_summary.csv"
    ),
    row.names = FALSE
  ) 
  # --------------------------------------------------
  # Define candidate malignant and non-malignant cells
  # --------------------------------------------------
  
  DHX30_mal_copykat_obj$DHX30_epithelial_status <- NA_character_
  
  # Candidate malignant epithelial cells
  DHX30_mal_copykat_obj$DHX30_epithelial_status[
    DHX30_mal_copykat_obj$celltype == "Epithelial" &
      DHX30_mal_copykat_obj$CopyKAT_class == "aneuploid"
  ] <- "Candidate_malignant"
  
  # Candidate non-malignant epithelial cells
  DHX30_mal_copykat_obj$DHX30_epithelial_status[
    DHX30_mal_copykat_obj$celltype == "Epithelial" &
      DHX30_mal_copykat_obj$CopyKAT_class == "diploid"
  ] <- "Candidate_non_malignant"
  
  # Undefined epithelial cells
  DHX30_mal_copykat_obj$DHX30_epithelial_status[
    DHX30_mal_copykat_obj$celltype == "Epithelial" &
      DHX30_mal_copykat_obj$CopyKAT_class == "not.defined"
  ] <- "Unclassified"
  
  # Check classification by sample
  DHX30_epithelial_status_summary <- as.data.frame(
    table(
      sample_id = DHX30_mal_copykat_obj$sample_id,
      epithelial_status = DHX30_mal_copykat_obj$DHX30_epithelial_status,
      useNA = "no"
    )
  )
  
  print(DHX30_epithelial_status_summary)
  
  # Save updated object
  saveRDS(
    DHX30_mal_copykat_obj,
    file.path(
      DHX30_copykat_save_dir,
      "DHX30_Seurat_CopyKAT_annotated_all_samples.rds"
    )
  )
  
  # Save classification summary
  write.csv(
    DHX30_epithelial_status_summary,
    file.path(
      DHX30_copykat_save_dir,
      "DHX30_epithelial_status_summary.csv"
    ),
    row.names = FALSE
  )  
  # --------------------------------------------------
  # DHX30 TSS usage summary by sample and CopyKAT group
  # --------------------------------------------------
  
  DHX30_usage_summary <- DHX30_mal_copykat_obj@meta.data %>%
    dplyr::filter(
      celltype == "Epithelial",
      DHX30_epithelial_status %in% c(
        "Candidate_malignant",
        "Candidate_non_malignant"
      )
    ) %>%
    dplyr::mutate(
      DHX30_total_TSS_usage =
        DHX30_TSS_1_preference_usage +
        DHX30_TSS_2_preference_usage +
        DHX30_TSS_3_preference_usage
    ) %>%
    dplyr::group_by(
      sample_id,
      DHX30_epithelial_status
    ) %>%
    dplyr::summarise(
      total_cells = dplyr::n(),
      
      detected_cells = sum(
        !is.na(DHX30_TSS_1_preference_usage)
      ),
      
      detection_percentage =
        100 * detected_cells / total_cells,
      
      mean_TSS1 = mean(
        DHX30_TSS_1_preference_usage,
        na.rm = TRUE
      ),
      
      median_TSS1 = median(
        DHX30_TSS_1_preference_usage,
        na.rm = TRUE
      ),
      
      mean_TSS2 = mean(
        DHX30_TSS_2_preference_usage,
        na.rm = TRUE
      ),
      
      median_TSS2 = median(
        DHX30_TSS_2_preference_usage,
        na.rm = TRUE
      ),
      
      mean_TSS3 = mean(
        DHX30_TSS_3_preference_usage,
        na.rm = TRUE
      ),
      
      median_TSS3 = median(
        DHX30_TSS_3_preference_usage,
        na.rm = TRUE
      ),
      
      .groups = "drop"
    )
  
  print(DHX30_usage_summary, n = 100)
  
  # Save summary
  write.csv(
    DHX30_usage_summary,
    file.path(
      DHX30_copykat_save_dir,
      "DHX30_TSS_usage_by_CopyKAT_group.csv"
    ),
    row.names = FALSE
  )  
  print(
    DHX30_usage_summary %>%
      dplyr::select(
        sample_id,
        DHX30_epithelial_status,
        total_cells,
        detected_cells,
        detection_percentage,
        mean_TSS1,
        mean_TSS2,
        mean_TSS3,
        median_TSS1,
        median_TSS2,
        median_TSS3
      ),
    n = Inf,
    width = Inf
  )
  # Calculate combined DHX30 promoter usage in a new metadata table
  DHX30_combined_usage_table <- DHX30_mal_copykat_obj@meta.data %>%
    dplyr::filter(
      celltype == "Epithelial",
      DHX30_epithelial_status %in% c(
        "Candidate_malignant",
        "Candidate_non_malignant"
      )
    ) %>%
    dplyr::mutate(
      DHX30_TSS12_combined_usage =
        DHX30_TSS_1_preference_usage +
        DHX30_TSS_2_preference_usage,
      DHX30_TSS3_combined_usage =
        DHX30_TSS_3_preference_usage
    ) %>%
    dplyr::group_by(sample_id, DHX30_epithelial_status) %>%
    dplyr::summarise(
      total_cells = dplyr::n(),
      detected_cells = sum(!is.na(DHX30_TSS12_combined_usage)),
      detection_percentage = 100 * detected_cells / total_cells,
      mean_TSS12 = mean(DHX30_TSS12_combined_usage, na.rm = TRUE),
      median_TSS12 = median(DHX30_TSS12_combined_usage, na.rm = TRUE),
      mean_TSS3 = mean(DHX30_TSS3_combined_usage, na.rm = TRUE),
      median_TSS3 = median(DHX30_TSS3_combined_usage, na.rm = TRUE),
      .groups = "drop"
    )
  
  print(DHX30_combined_usage_table, n = Inf, width = Inf)
  
  write.csv(
    DHX30_combined_usage_table,
    file.path(
      DHX30_copykat_save_dir,
      "DHX30_TSS12_vs_TSS3_usage_by_sample_and_CopyKAT_group.csv"
    ),
    row.names = FALSE
  )  
  DHX30_combined_usage_wide <- DHX30_combined_usage_table %>%
    dplyr::select(
      sample_id,
      DHX30_epithelial_status,
      mean_TSS12,
      mean_TSS3,
      detected_cells
    ) %>%
    tidyr::pivot_wider(
      names_from = DHX30_epithelial_status,
      values_from = c(mean_TSS12, mean_TSS3, detected_cells)
    ) %>%
    dplyr::mutate(
      difference_TSS12 =
        mean_TSS12_Candidate_malignant -
        mean_TSS12_Candidate_non_malignant,
      difference_TSS3 =
        mean_TSS3_Candidate_malignant -
        mean_TSS3_Candidate_non_malignant
    )
  
  print(DHX30_combined_usage_wide, n = Inf, width = Inf)
  # Assign HPV/histology status groups
  DHX30_status_usage_table <- DHX30_mal_copykat_obj@meta.data %>%
    dplyr::filter(
      celltype == "Epithelial",
      DHX30_epithelial_status %in% c(
        "Candidate_malignant",
        "Candidate_non_malignant"
      )
    ) %>%
    dplyr::mutate(
      DHX30_status_group = dplyr::case_when(
        sample_id %in% c("ADC_1", "ADC_2", "ADC_3") ~ "HPV_positive_ADC",
        sample_id %in% c("ADC_4", "ADC_5") ~ "HPV_negative_ADC",
        sample_id %in% c("SCC_1", "SCC_2", "SCC_3") ~ "HPV_positive_SCC",
        TRUE ~ NA_character_
      ),
      DHX30_TSS12_usage =
        DHX30_TSS_1_preference_usage +
        DHX30_TSS_2_preference_usage,
      DHX30_TSS3_usage =
        DHX30_TSS_3_preference_usage
    ) %>%
    dplyr::filter(!is.na(DHX30_status_group)) %>%
    dplyr::group_by(
      DHX30_status_group,
      DHX30_epithelial_status
    ) %>%
    dplyr::summarise(
      number_of_samples = dplyr::n_distinct(sample_id),
      total_cells = dplyr::n(),
      detected_cells = sum(!is.na(DHX30_TSS12_usage)),
      detection_percentage = 100 * detected_cells / total_cells,
      mean_TSS12 = mean(DHX30_TSS12_usage, na.rm = TRUE),
      mean_TSS3 = mean(DHX30_TSS3_usage, na.rm = TRUE),
      median_TSS12 = median(DHX30_TSS12_usage, na.rm = TRUE),
      median_TSS3 = median(DHX30_TSS3_usage, na.rm = TRUE),
      .groups = "drop"
    )
  
  print(DHX30_status_usage_table, n = Inf, width = Inf)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  
  DHX30_status_plot_data <- DHX30_status_usage_table %>%
    dplyr::select(
      DHX30_status_group,
      DHX30_epithelial_status,
      mean_TSS12,
      mean_TSS3
    ) %>%
    tidyr::pivot_longer(
      cols = c(mean_TSS12, mean_TSS3),
      names_to = "promoter",
      values_to = "mean_usage"
    ) %>%
    dplyr::mutate(
      promoter = dplyr::recode(
        promoter,
        mean_TSS12 = "TSS1 + TSS2",
        mean_TSS3 = "TSS3"
      ),
      DHX30_status_group = factor(
        DHX30_status_group,
        levels = c(
          "HPV_positive_ADC",
          "HPV_negative_ADC",
          "HPV_positive_SCC"
        )
      ),
      DHX30_epithelial_status = factor(
        DHX30_epithelial_status,
        levels = c(
          "Candidate_malignant",
          "Candidate_non_malignant"
        )
      )
    )
  
  p_DHX30_status_usage <- ggplot(
    DHX30_status_plot_data,
    aes(x = DHX30_status_group, y = mean_usage, fill = promoter)
  ) +
    geom_col(position = "stack", width = 0.7) +
    facet_wrap(~ DHX30_epithelial_status) +
    scale_y_continuous(
      labels = scales::percent_format(),
      limits = c(0, 1)
    ) +
    labs(
      title = "DHX30 alternative TSS usage across HPV and histology groups",
      x = NULL,
      y = "Relative TSS usage",
      fill = "Promoter"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      plot.title = element_text(hjust = 0.5)
    )
  
  print(p_DHX30_status_usage)
  # Save the plot without changing the existing plot object
  DHX30_status_plot_file <- file.path(
    output_dir,
    "plots",
    "DHX30_status_level_TSS12_vs_TSS3.png"
  )
  
  ggsave(
    filename = DHX30_status_plot_file,
    plot = p_DHX30_status_usage,
    width = 10,
    height = 6,
    dpi = 300,
    bg = "white"
  )
  
  # Confirm that the file was saved
  file.exists(DHX30_status_plot_file)
  DHX30_sample_level_status <- DHX30_mal_copykat_obj@meta.data %>%
    dplyr::filter(
      celltype == "Epithelial",
      DHX30_epithelial_status %in% c(
        "Candidate_malignant",
        "Candidate_non_malignant"
      )
    ) %>%
    dplyr::mutate(
      DHX30_status_group = dplyr::case_when(
        sample_id %in% c("ADC_1", "ADC_2", "ADC_3") ~ "HPV_positive_ADC",
        sample_id %in% c("ADC_4", "ADC_5") ~ "HPV_negative_ADC",
        sample_id %in% c("SCC_1", "SCC_2", "SCC_3") ~ "HPV_positive_SCC",
        TRUE ~ NA_character_
      ),
      DHX30_TSS12_usage =
        DHX30_TSS_1_preference_usage +
        DHX30_TSS_2_preference_usage,
      DHX30_TSS3_usage =
        DHX30_TSS_3_preference_usage
    ) %>%
    dplyr::filter(!is.na(DHX30_status_group)) %>%
    dplyr::group_by(
      sample_id,
      DHX30_status_group,
      DHX30_epithelial_status
    ) %>%
    dplyr::summarise(
      total_cells = dplyr::n(),
      detected_cells = sum(!is.na(DHX30_TSS3_usage)),
      detection_percentage = 100 * detected_cells / total_cells,
      mean_TSS1 = mean(DHX30_TSS_1_preference_usage, na.rm = TRUE),
      mean_TSS2 = mean(DHX30_TSS_2_preference_usage, na.rm = TRUE),
      mean_TSS3 = mean(DHX30_TSS3_usage, na.rm = TRUE),
      mean_TSS12 = mean(DHX30_TSS12_usage, na.rm = TRUE),
      .groups = "drop"
    )
  
  print(DHX30_sample_level_status, n = Inf, width = Inf)
  library(ggplot2)
  library(dplyr)
  
  DHX30_sample_plot_data <- DHX30_sample_level_status %>%
    dplyr::filter(!is.na(mean_TSS3)) %>%
    dplyr::mutate(
      DHX30_status_group = factor(
        DHX30_status_group,
        levels = c(
          "HPV_positive_ADC",
          "HPV_negative_ADC",
          "HPV_positive_SCC"
        )
      ),
      DHX30_epithelial_status = factor(
        DHX30_epithelial_status,
        levels = c(
          "Candidate_malignant",
          "Candidate_non_malignant"
        )
      )
    )
  
  p_DHX30_sample_TSS3 <- ggplot(
    DHX30_sample_plot_data,
    aes(
      x = DHX30_status_group,
      y = mean_TSS3,
      color = DHX30_status_group
    )
  ) +
    geom_point(size = 3, position = position_jitter(width = 0.08, height = 0)) +
    facet_wrap(~ DHX30_epithelial_status) +
    scale_y_continuous(
      labels = scales::percent_format(),
      limits = c(0, 1)
    ) +
    labs(
      title = "DHX30 TSS3 usage across HPV and histology groups",
      subtitle = "Each point represents one independent sample",
      x = NULL,
      y = "Mean relative TSS3 usage",
      color = "Status group"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      plot.title = element_text(hjust = 0.5)
    )
  
  print(p_DHX30_sample_TSS3)
  
  ggsave(
    file.path(output_dir, "plots", "DHX30_sample_level_TSS3_usage.png"),
    plot = p_DHX30_sample_TSS3,
    width = 10,
    height = 6,
    dpi = 300,
    bg = "white"
  )
  
