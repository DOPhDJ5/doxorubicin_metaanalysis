#!/usr/bin/env Rscript
# =============================================================================
# MODULE 02f: Meta-Regression Analysis for Heart-Specific Effects
# =============================================================================
# Purpose: Use meta-regression to identify genes with tissue-specific effects
#          Tests heart vs non-heart as a moderator variable
# Input: all_de_results.rds from Module 01
# Output: Genes with significant tissue moderation effects
# =============================================================================

library(tidyverse)
library(metafor)

# =============================================================================
# CONFIGURATION
# =============================================================================

PROJECT_DIR <- "~/Desktop/Michigan State University/Chen Lab/DJ_doxorubicin_metaanalysis"
setwd(PROJECT_DIR)

PATHS <- list(
  # Input
  DE_RESULTS = "RESULTS/all_de_results.rds",
  MASTER_COMPARISONS = "DATA/master_comparison_groups.csv",
  COMPARISON_SUMMARY = "RESULTS/comparison_summary.csv",
  
  # Output
  RESULTS = "RESULTS",
  TABLES = "DATA/tables/meta_regression",
  PLOTS = "DATA/plots/meta_regression"
)

# Parameters
PARAMS <- list(
  MIN_SIG_GENES = 50,     # Minimum significant genes per comparison
  MIN_STUDIES = 5,        # Minimum total studies for meta-regression
  MIN_PER_GROUP = 2,      # Minimum studies per tissue group
  FDR_THRESHOLD = 0.05,
  QTEST_THRESHOLD = 0.05  # For heterogeneity test
)

# Create output directories
dir.create(PATHS$TABLES, showWarnings = FALSE, recursive = TRUE)
dir.create(PATHS$PLOTS, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# LOAD DATA
# =============================================================================

cat("Loading DE results and metadata...\n")
all_de_results <- readRDS(PATHS$DE_RESULTS)
master_comparisons <- read_csv(PATHS$MASTER_COMPARISONS, show_col_types = FALSE)
comparison_summary <- read_csv(PATHS$COMPARISON_SUMMARY, show_col_types = FALSE)

# =============================================================================
# FILTER AND PREPARE DATA
# =============================================================================

cat("\nFiltering comparisons with >= 50 significant genes...\n")

# Get valid comparisons
valid_comparisons <- comparison_summary %>%
  filter(status == "SUCCESS", n_sig >= PARAMS$MIN_SIG_GENES) %>%
  pull(comparison_id)

# Filter to human only for tissue comparison
human_comparisons <- master_comparisons %>%
  filter(comparison_id %in% valid_comparisons,
         species == "human") %>%
  mutate(is_heart = ifelse(tissue == "Heart", 1, 0)) %>%
  distinct(comparison_id, .keep_all = TRUE)  # REMOVE DUPLICATES HERE!

cat(sprintf("Human comparisons after filtering: %d\n", nrow(human_comparisons)))
cat(sprintf("  Heart: %d\n", sum(human_comparisons$is_heart)))
cat(sprintf("  Non-heart: %d\n", sum(human_comparisons$is_heart == 0)))

# Check for any remaining duplicates
if (any(duplicated(human_comparisons$comparison_id))) {
  cat("WARNING: Duplicates found and removed\n")
}

# Filter DE results
all_de_results_human <- all_de_results[names(all_de_results) %in% human_comparisons$comparison_id]

# [REST OF THE SCRIPT REMAINS THE SAME - meta-regression function, analysis, etc.]
# ... [Include all the rest of your original script from the perform_meta_regression function onwards]

# =============================================================================
# META-REGRESSION FUNCTION
# =============================================================================

perform_meta_regression <- function(gene_name, de_results_list, metadata) {
  
  # Gather data for this gene
  gene_data <- bind_rows(lapply(names(de_results_list), function(comp_id) {
    df <- de_results_list[[comp_id]]
    gene_row <- df %>% filter(Gene == gene_name)
    
    if (nrow(gene_row) > 0 && !is.na(gene_row$logFC[1])) {
      # Get tissue information
      tissue_info <- metadata %>% filter(comparison_id == comp_id)
      
      data.frame(
        comparison_id = comp_id,
        logFC = gene_row$logFC[1],
        SE = ifelse(!is.na(gene_row$SE[1]) && gene_row$SE[1] > 0, 
                    gene_row$SE[1],
                    abs(gene_row$logFC[1]) / sqrt(abs(gene_row$logCPM[1]) + 1)),
        FDR = gene_row$FDR[1],
        is_heart = tissue_info$is_heart[1],
        tissue = tissue_info$tissue[1],
        stringsAsFactors = FALSE
      )
    }
  }))
  
  # Filter valid data
  gene_data <- gene_data %>%
    filter(!is.na(logFC), !is.na(SE), SE > 0, is.finite(SE))
  
  # Check minimum requirements
  n_heart <- sum(gene_data$is_heart)
  n_nonheart <- sum(gene_data$is_heart == 0)
  
  if (nrow(gene_data) < PARAMS$MIN_STUDIES || 
      n_heart < PARAMS$MIN_PER_GROUP || 
      n_nonheart < PARAMS$MIN_PER_GROUP) {
    return(NULL)
  }
  
  # Run meta-regression with tissue as moderator
  tryCatch({
    # Model with moderator (heart vs non-heart)
    mod_model <- rma(yi = logFC, 
                     sei = SE, 
                     mods = ~ is_heart,
                     data = gene_data, 
                     method = "REML")
    
    # Null model (no moderator)
    null_model <- rma(yi = logFC, 
                      sei = SE, 
                      data = gene_data, 
                      method = "REML")
    
    # Test for moderation (QM test)
    qm_pval <- mod_model$QMp  # Test if moderator is significant
    
    # Calculate tissue-specific effects
    heart_effect <- mod_model$beta[1] + mod_model$beta[2]  # Intercept + heart coefficient
    nonheart_effect <- mod_model$beta[1]  # Intercept only
    
    # Return results
    return(data.frame(
      gene = gene_name,
      n_total = nrow(gene_data),
      n_heart = n_heart,
      n_nonheart = n_nonheart,
      
      # Overall effect (from null model)
      overall_logFC = null_model$beta[1],
      overall_SE = null_model$se,
      overall_pval = null_model$pval,
      
      # Tissue-specific effects
      heart_logFC = heart_effect,
      nonheart_logFC = nonheart_effect,
      
      # Moderation test
      tissue_diff = mod_model$beta[2],  # Heart vs non-heart difference
      tissue_diff_SE = mod_model$se[2],
      tissue_diff_pval = mod_model$pval[2],
      
      # Model statistics
      QM = mod_model$QM,
      QM_pval = qm_pval,
      I2 = mod_model$I2,
      tau2 = mod_model$tau2,
      R2 = mod_model$R2,  # Variance explained by moderator
      
      # AIC for model comparison - FIXED
      AIC_null = null_model$fit.stats["AIC", "REML"],
      AIC_mod = mod_model$fit.stats["AIC", "REML"],
      delta_AIC = null_model$fit.stats["AIC", "REML"] - mod_model$fit.stats["AIC", "REML"],
      
      stringsAsFactors = FALSE
    ))
  }, error = function(e) {
    return(NULL)
  })
}

# =============================================================================
# RUN META-REGRESSION
# =============================================================================

cat("\nRunning meta-regression analysis...\n")

# Get all genes that appear in enough studies
meta_input <- bind_rows(all_de_results_human, .id = "comparison_id")

gene_counts <- meta_input %>%
  group_by(Gene) %>%
  summarise(n_studies = n_distinct(comparison_id), .groups = "drop") %>%
  filter(n_studies >= PARAMS$MIN_STUDIES)

genes_to_analyze <- gene_counts$Gene
cat(sprintf("Genes to analyze: %d\n", length(genes_to_analyze)))

# Run meta-regression for each gene
meta_reg_results <- list()
pb <- txtProgressBar(min = 0, max = length(genes_to_analyze), style = 3)

for (i in seq_along(genes_to_analyze)) {
  if (i %% 500 == 0) setTxtProgressBar(pb, i)
  
  gene <- genes_to_analyze[i]
  result <- perform_meta_regression(gene, all_de_results_human, human_comparisons)
  
  if (!is.null(result)) {
    meta_reg_results[[gene]] <- result
  }
}

close(pb)

# Combine results
meta_reg_df <- bind_rows(meta_reg_results)

# =============================================================================
# IDENTIFY SIGNIFICANT EFFECTS
# =============================================================================

cat("\nIdentifying significant tissue-specific effects...\n")

# Calculate FDR for different tests
meta_reg_df <- meta_reg_df %>%
  mutate(
    # FDR for overall effect
    overall_FDR = p.adjust(overall_pval, method = "BH"),
    
    # FDR for tissue moderation
    tissue_diff_FDR = p.adjust(tissue_diff_pval, method = "BH"),
    
    # Classification
    significant_overall = overall_FDR < PARAMS$FDR_THRESHOLD,
    significant_moderation = tissue_diff_FDR < PARAMS$FDR_THRESHOLD,
    
    # Tissue preference
    heart_specific = significant_moderation & tissue_diff > 0,
    nonheart_specific = significant_moderation & tissue_diff < 0,
    
    # Direction in each tissue
    heart_direction = ifelse(heart_logFC > 0, "Up", "Down"),
    nonheart_direction = ifelse(nonheart_logFC > 0, "Up", "Down"),
    
    # Model preference (delta AIC > 2 suggests better fit)
    model_preference = ifelse(delta_AIC > 2, "Tissue-specific", 
                              ifelse(delta_AIC < -2, "Uniform", "Unclear"))
  ) %>%
  arrange(tissue_diff_pval)

# Summary statistics
cat(sprintf("\nGenes analyzed: %d\n", nrow(meta_reg_df)))
cat(sprintf("Significant overall effect: %d\n", sum(meta_reg_df$significant_overall)))
cat(sprintf("Significant tissue moderation: %d\n", sum(meta_reg_df$significant_moderation)))
cat(sprintf("  Heart-specific: %d\n", sum(meta_reg_df$heart_specific)))
cat(sprintf("  Non-heart-specific: %d\n", sum(meta_reg_df$nonheart_specific)))

# =============================================================================
# CREATE VISUALIZATIONS
# =============================================================================

cat("\nCreating visualizations...\n")

# 1. Volcano plot for tissue moderation
pdf(file.path(PATHS$PLOTS, "tissue_moderation_volcano.pdf"), width = 10, height = 8)

sig_genes <- meta_reg_df %>%
  mutate(
    significance = case_when(
      heart_specific ~ "Heart-specific",
      nonheart_specific ~ "Non-heart-specific",
      TRUE ~ "Not significant"
    )
  )

p <- ggplot(sig_genes, aes(x = tissue_diff, y = -log10(tissue_diff_pval), 
                           color = significance)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(values = c("Heart-specific" = "red", 
                                "Non-heart-specific" = "blue",
                                "Not significant" = "gray")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, linetype = "solid", color = "gray50") +
  theme_minimal() +
  labs(title = "Tissue-Specific Effects (Heart vs Non-Heart)",
       x = "Tissue Difference (Heart - Non-Heart logFC)",
       y = "-log10(p-value)",
       color = "Classification")

print(p)
dev.off()

# 2. Effect size comparison
pdf(file.path(PATHS$PLOTS, "heart_vs_nonheart_effects.pdf"), width = 10, height = 8)

effect_comparison <- meta_reg_df %>%
  filter(significant_moderation)

if (nrow(effect_comparison) > 0) {
  p <- ggplot(effect_comparison, aes(x = nonheart_logFC, y = heart_logFC)) +
    geom_point(aes(color = heart_specific), alpha = 0.6) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
    scale_color_manual(values = c("TRUE" = "red", "FALSE" = "blue"),
                       labels = c("TRUE" = "Heart-enriched", "FALSE" = "Non-heart-enriched")) +
    theme_minimal() +
    labs(title = "Tissue-Specific Effect Sizes",
         x = "Non-Heart logFC",
         y = "Heart logFC",
         color = "Tissue Preference") +
    geom_hline(yintercept = 0, linetype = "solid", color = "gray50") +
    geom_vline(xintercept = 0, linetype = "solid", color = "gray50")
  
  print(p)
}

dev.off()

# 3. Top tissue-specific genes
top_heart <- meta_reg_df %>%
  filter(heart_specific) %>%
  arrange(desc(tissue_diff)) %>%
  slice_head(n = 20)

top_nonheart <- meta_reg_df %>%
  filter(nonheart_specific) %>%
  arrange(tissue_diff) %>%
  slice_head(n = 20)

pdf(file.path(PATHS$PLOTS, "top_tissue_specific_genes.pdf"), width = 12, height = 10)

if (nrow(top_heart) > 0 || nrow(top_nonheart) > 0) {
  top_genes <- bind_rows(
    top_heart %>% mutate(category = "Heart-specific"),
    top_nonheart %>% mutate(category = "Non-heart-specific")
  )
  
  p <- ggplot(top_genes, aes(x = reorder(gene, tissue_diff), y = tissue_diff, 
                             fill = category)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(values = c("Heart-specific" = "red", 
                                 "Non-heart-specific" = "blue")) +
    theme_minimal() +
    labs(title = "Top Tissue-Specific Genes",
         x = "Gene",
         y = "Tissue Difference (Heart - Non-Heart)",
         fill = "Category") +
    facet_wrap(~ category, scales = "free")
  
  print(p)
}

dev.off()

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

# Save full results
write_csv(meta_reg_df, 
          file.path(PATHS$TABLES, "meta_regression_all_genes.csv"))

# Save significant tissue-specific genes
tissue_specific <- meta_reg_df %>%
  filter(significant_moderation) %>%
  arrange(desc(abs(tissue_diff)))

write_csv(tissue_specific,
          file.path(PATHS$TABLES, "meta_regression_tissue_specific.csv"))

# Save heart-specific genes
heart_genes <- meta_reg_df %>%
  filter(heart_specific) %>%
  arrange(desc(tissue_diff))

write_csv(heart_genes,
          file.path(PATHS$TABLES, "meta_regression_heart_specific.csv"))

# Save summary statistics
summary_stats <- data.frame(
  total_genes = nrow(meta_reg_df),
  significant_overall = sum(meta_reg_df$significant_overall),
  significant_moderation = sum(meta_reg_df$significant_moderation),
  heart_specific = sum(meta_reg_df$heart_specific),
  nonheart_specific = sum(meta_reg_df$nonheart_specific),
  mean_R2 = mean(meta_reg_df$R2, na.rm = TRUE),
  median_R2 = median(meta_reg_df$R2, na.rm = TRUE)
)

write_csv(summary_stats,
          file.path(PATHS$TABLES, "meta_regression_summary.csv"))

# Save as RDS for downstream modules
saveRDS(meta_reg_df, 
        file.path(PATHS$RESULTS, "meta_regression_results.rds"))

# =============================================================================
# TOP GENES REPORT
# =============================================================================

cat("\n=== TOP TISSUE-SPECIFIC GENES ===\n")

if (nrow(top_heart) > 0) {
  cat("\nTop 10 Heart-Specific Genes:\n")
  print(top_heart %>% 
          select(gene, heart_logFC, nonheart_logFC, tissue_diff, tissue_diff_FDR, R2) %>%
          slice_head(n = 10))
}

if (nrow(top_nonheart) > 0) {
  cat("\nTop 10 Non-Heart-Specific Genes:\n")
  print(top_nonheart %>% 
          select(gene, heart_logFC, nonheart_logFC, tissue_diff, tissue_diff_FDR, R2) %>%
          slice_head(n = 10))
}

cat("\n=== META-REGRESSION COMPLETE ===\n")
cat(sprintf("Results saved to: %s\n", PATHS$TABLES))

