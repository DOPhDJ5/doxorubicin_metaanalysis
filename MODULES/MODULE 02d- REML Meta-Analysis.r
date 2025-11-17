#!/usr/bin/env Rscript
# =============================================================================
# MODULE 02d: REML Meta-Analysis
# =============================================================================
# Purpose: Perform random-effects meta-analysis (REML) for:
#          1. Full dataset (filtered for quality)
#          2. Human heart comparisons
#          3. Human non-heart comparisons
# Input: all_de_results.rds from Module 01
# Output: REML meta-analysis results for each subset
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
  TABLES = "DATA/tables/reml",
  PLOTS = "DATA/plots/reml"
)

# Parameters
PARAMS <- list(
  MIN_SIG_GENES = 50,  # Minimum significant genes per comparison (CONSISTENCY!)
  MIN_STUDIES = 3,     # Minimum studies required per gene
  FDR_THRESHOLD = 0.05,
  LOGFC_THRESHOLD = 0.5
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

cat(sprintf("Initial comparisons: %d\n", length(all_de_results)))

# =============================================================================
# FILTER LOW-QUALITY COMPARISONS
# =============================================================================

cat("\nFiltering comparisons with >= 50 significant genes...\n")

# Get valid comparisons (same filter as other modules!)
valid_comparisons <- comparison_summary %>%
  filter(status == "SUCCESS", n_sig >= PARAMS$MIN_SIG_GENES) %>%
  pull(comparison_id)

cat(sprintf("Valid comparisons (>=%d sig genes): %d\n", 
            PARAMS$MIN_SIG_GENES, length(valid_comparisons)))
cat(sprintf("Filtered out: %d comparisons\n", 
            length(all_de_results) - length(valid_comparisons)))

# Filter DE results
all_de_results_filtered <- all_de_results[names(all_de_results) %in% valid_comparisons]

# =============================================================================
# PREPARE SUBSETS
# =============================================================================

cat("\nPreparing data subsets...\n")

# Get comparison metadata for valid comparisons only
comp_metadata <- master_comparisons %>%
  filter(comparison_id %in% valid_comparisons) %>%
  select(comparison_id, species, tissue)

# Define subsets
human_heart_comps <- comp_metadata %>%
  filter(species == "human", tissue == "Heart") %>%
  pull(comparison_id)

human_nonheart_comps <- comp_metadata %>%
  filter(species == "human", tissue != "Heart") %>%
  pull(comparison_id)

all_comps <- names(all_de_results_filtered)

cat(sprintf("After filtering:\n"))
cat(sprintf("  Total comparisons: %d\n", length(all_comps)))
cat(sprintf("  Human heart comparisons: %d\n", length(human_heart_comps)))
cat(sprintf("  Human non-heart comparisons: %d\n", length(human_nonheart_comps)))

# =============================================================================
# REML META-ANALYSIS FUNCTION
# =============================================================================

perform_reml_meta <- function(de_results_list, subset_name = "all", min_studies = 3) {
  
  cat(sprintf("\n=== Performing REML meta-analysis for: %s ===\n", subset_name))
  cat(sprintf("Number of comparisons in subset: %d\n", length(de_results_list)))
  
  # Pool results
  meta_input <- bind_rows(de_results_list, .id = "comparison_id")
  
  cat(sprintf("Total gene-comparison pairs: %d\n", nrow(meta_input)))
  cat(sprintf("Unique genes: %d\n", length(unique(meta_input$Gene))))
  
  # Calculate SE if not present
  if (!"SE" %in% colnames(meta_input)) {
    meta_input <- meta_input %>%
      mutate(
        SE = ifelse(
          !is.na(F) & F > 0,
          abs(logFC) / sqrt(F),
          abs(logFC) / sqrt(abs(logCPM) + 1)
        )
      )
  }
  
  # Filter genes appearing in minimum studies
  gene_counts <- meta_input %>%
    group_by(Gene) %>%
    summarise(
      n_studies = n_distinct(comparison_id),
      n_sig = sum(FDR < 0.05, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(n_studies >= min_studies)
  
  cat(sprintf("Genes in >= %d studies: %d\n", min_studies, nrow(gene_counts)))
  
  meta_input_filtered <- meta_input %>%
    filter(Gene %in% gene_counts$Gene)
  
  # Perform meta-analysis
  genes_to_analyze <- unique(meta_input_filtered$Gene)
  meta_results_list <- list()
  
  pb <- txtProgressBar(min = 0, max = length(genes_to_analyze), style = 3)
  
  for (i in seq_along(genes_to_analyze)) {
    gene <- genes_to_analyze[i]
    
    if (i %% 500 == 0) setTxtProgressBar(pb, i)
    
    # Get data for this gene
    gene_data <- meta_input_filtered %>%
      filter(Gene == gene) %>%
      filter(!is.na(logFC), !is.na(SE), SE > 0, is.finite(SE))
    
    if (nrow(gene_data) < min_studies) next
    
    # Run REML meta-analysis
    tryCatch({
      res <- rma(yi = logFC, sei = SE, data = gene_data, method = "REML")
      
      meta_results_list[[gene]] <- data.frame(
        gene = gene,
        n_studies = nrow(gene_data),
        n_studies_sig = sum(gene_data$FDR < 0.05, na.rm = TRUE),
        pooled_logFC = as.numeric(res$beta[1]),
        pooled_SE = res$se,
        pooled_pval = res$pval,
        pooled_ci_lower = res$ci.lb,
        pooled_ci_upper = res$ci.ub,
        I2 = res$I2,
        H2 = res$H2,
        tau2 = res$tau2,
        QE = res$QE,
        QEp = res$QEp,
        stringsAsFactors = FALSE
      )
    }, error = function(e) {
      return(NULL)
    })
  }
  
  close(pb)
  
  # Combine and process results
  meta_results_df <- bind_rows(meta_results_list)
  
  # Calculate FDR
  meta_results_df <- meta_results_df %>%
    mutate(
      pooled_FDR = p.adjust(pooled_pval, method = "BH"),
      direction = ifelse(pooled_logFC > 0, "Up", "Down"),
      significant = pooled_FDR < PARAMS$FDR_THRESHOLD,
      subset = subset_name
    ) %>%
    arrange(pooled_pval)
  
  cat(sprintf("\nGenes analyzed: %d\n", nrow(meta_results_df)))
  cat(sprintf("Significant genes (FDR < 0.05): %d\n", 
              sum(meta_results_df$significant)))
  
  # Summary of significant genes
  sig_genes <- meta_results_df %>% filter(significant)
  
  if (nrow(sig_genes) > 0) {
    cat(sprintf("  Upregulated: %d\n", sum(sig_genes$direction == "Up")))
    cat(sprintf("  Downregulated: %d\n", sum(sig_genes$direction == "Down")))
    cat(sprintf("  Mean I²: %.1f%%\n", mean(sig_genes$I2, na.rm = TRUE)))
    cat(sprintf("  Median I²: %.1f%%\n", median(sig_genes$I2, na.rm = TRUE)))
  }
  
  return(meta_results_df)
}

# =============================================================================
# RUN META-ANALYSES
# =============================================================================

# 1. Full dataset (filtered)
reml_all <- perform_reml_meta(
  all_de_results_filtered, 
  subset_name = "all_comparisons",
  min_studies = PARAMS$MIN_STUDIES
)

# 2. Human heart only
reml_human_heart <- NULL
if (length(human_heart_comps) >= PARAMS$MIN_STUDIES) {
  de_human_heart <- all_de_results_filtered[names(all_de_results_filtered) %in% human_heart_comps]
  reml_human_heart <- perform_reml_meta(
    de_human_heart,
    subset_name = "human_heart",
    min_studies = min(3, length(human_heart_comps))
  )
} else {
  cat(sprintf("\nSkipping human heart analysis (only %d comparisons)\n", 
              length(human_heart_comps)))
}

# 3. Human non-heart only
reml_human_nonheart <- NULL
if (length(human_nonheart_comps) >= PARAMS$MIN_STUDIES) {
  de_human_nonheart <- all_de_results_filtered[names(all_de_results_filtered) %in% human_nonheart_comps]
  reml_human_nonheart <- perform_reml_meta(
    de_human_nonheart,
    subset_name = "human_nonheart",
    min_studies = PARAMS$MIN_STUDIES
  )
} else {
  cat(sprintf("\nSkipping human non-heart analysis (only %d comparisons)\n", 
              length(human_nonheart_comps)))
}

# Continue with forest plots and remaining code...
# [Rest of the module remains the same]

# =============================================================================
# COMPARE SUBSETS
# =============================================================================

cat("\n=== Comparing subsets ===\n")

# Combine all results
all_reml_results <- bind_rows(
  reml_all,
  reml_human_heart,
  reml_human_nonheart
)

# Find genes significant in multiple subsets
sig_summary <- all_reml_results %>%
  filter(significant) %>%
  group_by(gene) %>%
  summarise(
    n_subsets = n_distinct(subset),
    subsets = paste(unique(subset), collapse = ", "),
    mean_logFC = mean(pooled_logFC),
    min_FDR = min(pooled_FDR),
    .groups = "drop"
  ) %>%
  arrange(desc(n_subsets), min_FDR)

cat(sprintf("\nGenes significant in multiple subsets: %d\n", 
            sum(sig_summary$n_subsets > 1)))

# Heart-specific genes (significant in heart but not non-heart)
if (!is.null(reml_human_heart) && !is.null(reml_human_nonheart)) {
  heart_sig <- reml_human_heart %>% filter(significant) %>% pull(gene)
  nonheart_sig <- reml_human_nonheart %>% filter(significant) %>% pull(gene)
  
  heart_specific <- setdiff(heart_sig, nonheart_sig)
  nonheart_specific <- setdiff(nonheart_sig, heart_sig)
  shared <- intersect(heart_sig, nonheart_sig)
  
  cat(sprintf("\nHuman analysis:\n"))
  cat(sprintf("  Heart-specific genes: %d\n", length(heart_specific)))
  cat(sprintf("  Non-heart-specific genes: %d\n", length(nonheart_specific)))
  cat(sprintf("  Shared genes: %d\n", length(shared)))
}

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

# Save individual subset results
write_csv(reml_all, 
          file.path(PATHS$TABLES, "reml_all_comparisons.csv"))
cat("  Saved: reml_all_comparisons.csv\n")

if (!is.null(reml_human_heart)) {
  write_csv(reml_human_heart, 
            file.path(PATHS$TABLES, "reml_human_heart.csv"))
  cat("  Saved: reml_human_heart.csv\n")
}

if (!is.null(reml_human_nonheart)) {
  write_csv(reml_human_nonheart, 
            file.path(PATHS$TABLES, "reml_human_nonheart.csv"))
  cat("  Saved: reml_human_nonheart.csv\n")
}

# Save combined results
write_csv(all_reml_results, 
          file.path(PATHS$TABLES, "reml_all_subsets_combined.csv"))

# Save comparison summary
write_csv(sig_summary, 
          file.path(PATHS$TABLES, "reml_genes_across_subsets.csv"))

# Save as RDS for downstream modules
saveRDS(list(
  all = reml_all,
  human_heart = reml_human_heart,
  human_nonheart = reml_human_nonheart
), file.path(PATHS$RESULTS, "reml_results.rds"))

# =============================================================================
# SUMMARY OUTPUT
# =============================================================================

cat("\n=== REML META-ANALYSIS SUMMARY ===\n")

for (subset_name in c("all_comparisons", "human_heart", "human_nonheart")) {
  if (subset_name == "all_comparisons") res <- reml_all
  else if (subset_name == "human_heart") res <- reml_human_heart
  else res <- reml_human_nonheart
  
  if (!is.null(res)) {
    sig <- res %>% filter(significant)
    cat(sprintf("\n%s:\n", subset_name))
    cat(sprintf("  Total genes: %d\n", nrow(res)))
    cat(sprintf("  Significant: %d\n", nrow(sig)))
    if (nrow(sig) > 0) {
      cat(sprintf("    Up: %d, Down: %d\n", 
                  sum(sig$direction == "Up"),
                  sum(sig$direction == "Down")))
    }
  }
}

cat("\nREML meta-analysis complete.\n")
cat(sprintf("Results saved to: %s\n", PATHS$TABLES))
