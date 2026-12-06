# Requires 01_quantification.R in the same R session.
############################ 15. DIFFERENTIAL TSS USAGE: OVERALL ################


################ DIFFERENTIAL TSS USAGE: OVERALL ################

# Make sure condition is a factor
DHX30_col_meta$condition <- factor(
  DHX30_col_meta$condition,
  levels = c("HPVA", "NHPVA", "HPV_positive_SCC")
)

# Check metadata
table(DHX30_col_meta$condition)

# Run overall differential TSS usage test
DHX30_DU_overall <- DUtest(
  mat = TSS_DHX30_counts,
  col_meta = DHX30_col_meta,
  agg_level = "bulk",
  ncore = 1
)

# Save results
saveRDS(
  DHX30_DU_overall,
  file.path(output_dir, "objects", "DHX30_DU_overall.rds")
)

write.csv(
  as.data.frame(DHX30_DU_overall),
  file.path(output_dir, "tables", "DHX30_DU_overall.csv"),
  row.names = FALSE
)

print(DHX30_DU_overall)

############################ 16. PAIRWISE DIFFERENTIAL TESTING ##################


run_DHX30_pairwise <- function(group1, group2) {
  
  message("Running: ", group1, " vs ", group2)
  
  # Select cells belonging to the two groups
  keep_cells <- DHX30_col_meta$condition %in% c(
    group1,
    group2
  )
  
  meta_sub <- DHX30_col_meta[
    keep_cells,
    ,
    drop = FALSE
  ]
  
  mat_sub <- TSS_DHX30_counts[
    ,
    meta_sub$barcode,
    drop = FALSE
  ]
  
  # Drop unused factor levels
  meta_sub$condition <- droplevels(
    factor(meta_sub$condition)
  )
  
  # Run DUtest
  result <- DUtest(
    mat = mat_sub,
    col_meta = meta_sub,
    agg_level = "bulk",
    ncore = 1
  )
  
  return(as.data.frame(result))
}


# HPVA versus NHPVA
DU_HPVA_vs_NHPVA <- run_DHX30_pairwise(
  "HPVA",
  "NHPVA"
)

# HPVA versus HPV-positive SCC
DU_HPVA_vs_SCC <- run_DHX30_pairwise(
  "HPVA",
  "HPV_positive_SCC"
)

# NHPVA versus HPV-positive SCC
DU_NHPVA_vs_SCC <- run_DHX30_pairwise(
  "NHPVA",
  "HPV_positive_SCC"
)


# Save results
write.csv(
  DU_HPVA_vs_NHPVA,
  file.path(output_dir, "tables", "DU_HPVA_vs_NHPVA.csv"),
  row.names = FALSE
)

write.csv(
  DU_HPVA_vs_SCC,
  file.path(output_dir, "tables", "DU_HPVA_vs_SCC.csv"),
  row.names = FALSE
)

write.csv(
  DU_NHPVA_vs_SCC,
  file.path(output_dir, "tables", "DU_NHPVA_vs_SCC.csv"),
  row.names = FALSE
)


# Calculate total TSS counts per sample
sample_counts <- as.data.frame(
  t(TSS_DHX30_counts)
)

sample_counts$barcode <- rownames(sample_counts)

sample_counts$sampleID <- DHX30_col_meta$sampleID[
  match(
    sample_counts$barcode,
    DHX30_col_meta$barcode
  )
]

sample_counts$condition <- DHX30_col_meta$condition[
  match(
    sample_counts$barcode,
    DHX30_col_meta$barcode
  )
]

# Sum TSS counts within each sample
sample_usage <- sample_counts %>%
  group_by(sampleID, condition) %>%
  summarise(
    across(
      all_of(rownames(TSS_DHX30_counts)),
      ~ sum(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

# Convert counts to proportions
sample_usage_long <- sample_usage %>%
  pivot_longer(
    cols = all_of(rownames(TSS_DHX30_counts)),
    names_to = "TSS",
    values_to = "counts"
  ) %>%
  group_by(sampleID) %>%
  mutate(
    usage = ifelse(
      sum(counts) > 0,
      counts / sum(counts),
      NA_real_
    )
  ) %>%
  ungroup()

p1 <- ggplot(
  sample_usage_long,
  aes(
    x = sampleID,
    y = usage,
    fill = TSS
  )
) +
  geom_col(width = 0.8) +
  facet_grid(. ~ condition, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = scales::percent) +
  theme_classic() +
  labs(
    title = "DHX30 alternative TSS usage",
    x = "Sample",
    y = "Relative TSS usage",
    fill = "TSS cluster"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

print(p1)

ggsave(
  file.path(output_dir, "plots", "DHX30_TSS_stacked_bar_sample.png"),
  p1,
  width = 11,
  height = 6,
  dpi = 300
)


############################ 17. COMPLEMENTARY SINGLE-CELL GLMM #################

# This model evaluates the relationship between TSS choice and condition
# while accounting for sample-to-sample variability.
#
# The response is the number of reads assigned to one TSS versus the
# total number of reads assigned to the included DHX30 TSSs.
#
# This is relative TSS usage, not absolute DHX30 expression.

fit_DHX30_single_cell_GLMM <- function(
    count_matrix,
    metadata,
    reference_condition = "HPVA"
) {
  
  metadata <- metadata %>%
    mutate(
      condition = relevel(
        factor(condition),
        ref = reference_condition
      ),
      sampleID = factor(sampleID)
    )
  
  total_counts <- colSums(count_matrix)
  
  valid_cells <- total_counts > 0
  
  count_matrix <- count_matrix[
    ,
    valid_cells,
    drop = FALSE
  ]
  
  metadata <- metadata[
    valid_cells,
    ,
    drop = FALSE
  ]
  
  if (nrow(count_matrix) < 2) {
    stop("At least two DHX30 TSS clusters are required for this model.")
  }
  
  total_counts <- colSums(count_matrix)
  
  model_results <- list()
  
  for (i in seq_len(nrow(count_matrix))) {
    
    tss_counts <- as.numeric(count_matrix[i, ])
    
    model_df <- data.frame(
      tss_count = tss_counts,
      other_tss_count = total_counts - tss_counts,
      condition = metadata$condition,
      sampleID = metadata$sampleID
    )
    
    model_df <- model_df %>%
      filter(
        tss_count + other_tss_count > 0
      )
    
    model_fit <- tryCatch(
      {
        glmer(
          cbind(
            tss_count,
            other_tss_count
          ) ~ condition + (1 | sampleID),
          data = model_df,
          family = binomial(link = "logit"),
          control = glmerControl(
            optimizer = "bobyqa",
            optCtrl = list(
              maxfun = 200000
            )
          )
        )
      },
      error = function(e) {
        warning(
          "GLMM failed for TSS ",
          rownames(count_matrix)[i],
          ": ",
          conditionMessage(e)
        )
        NULL
      }
    )
    
    if (is.null(model_fit)) {
      next
    }
    
    fixed_effects <- broom.mixed::tidy(
      model_fit,
      effects = "fixed"
    )
    
    fixed_effects$TSS <- rownames(count_matrix)[i]
    
    fixed_effects$singular <- isSingular(
      model_fit,
      tol = 1e-4
    )
    
    fixed_effects$convergence_messages <- paste(
      model_fit@optinfo$conv$lme4$messages,
      collapse = "; "
    )
    
    model_results[[rownames(count_matrix)[i]]] <- fixed_effects
  }
  
  bind_rows(model_results)
}

DHX30_single_cell_GLMM <- fit_DHX30_single_cell_GLMM(
  count_matrix = TSS_DHX30_counts,
  metadata = DHX30_col_meta,
  reference_condition = "HPVA"
)

if (nrow(DHX30_single_cell_GLMM) > 0) {
  
  DHX30_single_cell_GLMM$p_adj <- p.adjust(
    DHX30_single_cell_GLMM$p.value,
    method = "BH"
  )
  
  write.csv(
    DHX30_single_cell_GLMM,
    file.path(
      output_dir,
      "tables",
      "DHX30_single_cell_GLMM.csv"
    ),
    row.names = FALSE
  )
  
}

saveRDS(
  DHX30_single_cell_GLMM,
  file.path(
    output_dir,
    "objects",
    "DHX30_single_cell_GLMM.rds"
  )
)


