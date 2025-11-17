#!/usr/bin/env Rscript
# =============================================================================
# MODULE 02e: RRA (Robust Rank Aggregation) Meta-Analysis
# =============================================================================
# Purpose: Perform rank-based meta-analysis for:
#          1. Full dataset (filtered for quality)
#          2. Human heart comparisons
#          3. Human non-heart comparisons
# Input: all_de_results.rds from Module 01
# Output: RRA meta-analysis results for each subset
# =============================================================================

library(tidyverse)
library(RobustRankAggreg)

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
  TABLES = "DATA/tables/rra",
  PLOTS = "DATA/plots/rra"
)

# Parameters
PARAMS <- list(
  MIN_SIG_GENES = 50,  # Minimum significant genes per comparison (CONSISTENCY!)
  MIN_STUDIES = 3,     # Minimum studies required per gene
  FDR_THRESHOLD = 0.05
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
# RRA META-ANALYSIS FUNCTION
# =============================================================================

perform_rra_meta <- function(de_results_list, subset_name = "all", min_studies = 3) {
  
  cat(sprintf("\n=== Performing RRA meta-analysis for: %s ===\n", subset_name))
  cat(sprintf("Number of comparisons in subset: %d\n", length(de_results_list)))
  
  # Create ranked gene lists for each comparison
  up_ranked_lists <- list()
  down_ranked_lists <- list()
  
  for (comp_id in names(de_results_list)) {
    de_res <- de_results_list[[comp_id]]
    
    # Filter for genes with valid statistics
    de_res <- de_res %>%
      filter(!is.na(logFC), !is.na(FDR))
    
    # Upregulated genes (logFC > 0), ranked by significance then effect size
    up_genes <- de_res %>%
      filter(logFC > 0) %>%
      arrange(FDR, desc(abs(logFC))) %>%
      pull(Gene)
    
    # Downregulated genes (logFC < 0)
    down_genes <- de_res %>%
      filter(logFC < 0) %>%
      arrange(FDR, desc(abs(logFC))) %>%
      pull(Gene)
    
    if (length(up_genes) > 0) {
      up_ranked_lists[[comp_id]] <- up_genes
    }
    
    if (length(down_genes) > 0) {
      down_ranked_lists[[comp_id]] <- down_genes
    }
  }
  
  cat(sprintf("Studies with upregulated genes: %d\n", length(up_ranked_lists)))
  cat(sprintf("Studies with downregulated genes: %d\n", length(down_ranked_lists)))
  
  # Perform Robust Rank Aggregation if sufficient studies
  rra_results <- NULL
  
  if (length(up_ranked_lists) >= min_studies || length(down_ranked_lists) >= min_studies) {
    
    # Aggregate upregulated genes
    rra_up <- NULL
    if (length(up_ranked_lists) >= min_studies) {
      cat("  Aggregating upregulated genes...\n")
      rra_up <- aggregateRanks(up_ranked_lists) %>%
        mutate(direction = "Up") %>%
        rename(gene = Name, rank_score = Score)
    }
    
    # Aggregate downregulated genes
    rra_down <- NULL
    if (length(down_ranked_lists) >= min_studies) {
      cat("  Aggregating downregulated genes...\n")
      rra_down <- aggregateRanks(down_ranked_lists) %>%
        mutate(direction = "Down") %>%
        rename(gene = Name, rank_score = Score)
    }
    
    # Combine results
    rra_results <- bind_rows(rra_up, rra_down)
    
    if (!is.null(rra_results) && nrow(rra_results) > 0) {
      # Calculate additional metrics
      meta_input <- bind_rows(de_results_list, .id = "comparison_id")
      
      gene_stats <- meta_input %>%
        filter(FDR < PARAMS$FDR_THRESHOLD) %>%
        group_by(Gene) %>%
        summarise(
          n_studies = n(),
          n_up = sum(logFC > 0),
          n_down = sum(logFC < 0),
          direction_consistency = max(n_up, n_down) / n_studies,
          mean_abs_logFC = mean(abs(logFC)),
          median_abs_logFC = median(abs(logFC)),
          mean_FDR = mean(FDR),
          median_FDR = median(FDR),
          .groups = "drop"
        ) %>%
        filter(n_studies >= min_studies)
      
      # Merge with RRA results
      rra_results <- rra_results %>%
        left_join(gene_stats, by = c("gene" = "Gene")) %>%
        mutate(
          rank_FDR = p.adjust(rank_score, method = "BH"),
          significant = rank_FDR < PARAMS$FDR_THRESHOLD,
          subset = subset_name
        ) %>%
        arrange(rank_score)
      
      cat(sprintf("Genes analyzed: %d\n", nrow(rra_results)))
      cat(sprintf("Significant genes (FDR < 0.05): %d\n", 
                  sum(rra_results$significant, na.rm = TRUE)))
      
      # Summary of significant genes
      sig_genes <- rra_results %>% filter(significant)
      
      if (nrow(sig_genes) > 0) {
        cat(sprintf("  Upregulated: %d\n", sum(sig_genes$direction == "Up")))
        cat(sprintf("  Downregulated: %d\n", sum(sig_genes$direction == "Down")))
        cat(sprintf("  Mean direction consistency: %.1f%%\n", 
                    mean(sig_genes$direction_consistency, na.rm = TRUE) * 100))
      }
    }
  } else {
    cat("  Insufficient studies for rank aggregation\n")
  }
  
  return(rra_results)
}

# =============================================================================
# RUN META-ANALYSES
# =============================================================================

# 1. Full dataset (filtered)
rra_all <- perform_rra_meta(
  all_de_results_filtered, 
  subset_name = "all_comparisons",
  min_studies = PARAMS$MIN_STUDIES
)

# 2. Human heart only
rra_human_heart <- NULL
if (length(human_heart_comps) >= PARAMS$MIN_STUDIES) {
  de_human_heart <- all_de_results_filtered[names(all_de_results_filtered) %in% human_heart_comps]
  rra_human_heart <- perform_rra_meta(
    de_human_heart,
    subset_name = "human_heart",
    min_studies = min(3, length(human_heart_comps))
  )
} else {
  cat(sprintf("\nSkipping human heart analysis (only %d comparisons)\n", 
              length(human_heart_comps)))
}

# 3. Human non-heart only
rra_human_nonheart <- NULL
if (length(human_nonheart_comps) >= PARAMS$MIN_STUDIES) {
  de_human_nonheart <- all_de_results_filtered[names(all_de_results_filtered) %in% human_nonheart_comps]
  rra_human_nonheart <- perform_rra_meta(
    de_human_nonheart,
    subset_name = "human_nonheart",
    min_studies = PARAMS$MIN_STUDIES
  )
} else {
  cat(sprintf("\nSkipping human non-heart analysis (only %d comparisons)\n", 
              length(human_nonheart_comps)))
}

# =============================================================================
# COMPARE SUBSETS
# =============================================================================

cat("\n=== Comparing subsets ===\n")

# Combine all results
all_rra_results <- bind_rows(
  rra_all,
  rra_human_heart,
  rra_human_nonheart
)

if (!is.null(all_rra_results) && nrow(all_rra_results) > 0) {
  # Find genes significant in multiple subsets
  sig_summary <- all_rra_results %>%
    filter(significant) %>%
    group_by(gene) %>%
    summarise(
      n_subsets = n_distinct(subset),
      subsets = paste(unique(subset), collapse = ", "),
      min_rank_score = min(rank_score),
      mean_consistency = mean(direction_consistency, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(desc(n_subsets), min_rank_score)
  
  cat(sprintf("\nGenes significant in multiple subsets: %d\n", 
              sum(sig_summary$n_subsets > 1)))
  
  # Heart-specific genes (significant in heart but not non-heart)
  if (!is.null(rra_human_heart) && !is.null(rra_human_nonheart)) {
    heart_sig <- rra_human_heart %>% filter(significant) %>% pull(gene)
    nonheart_sig <- rra_human_nonheart %>% filter(significant) %>% pull(gene)
    
    heart_specific <- setdiff(heart_sig, nonheart_sig)
    nonheart_specific <- setdiff(nonheart_sig, heart_sig)
    shared <- intersect(heart_sig, nonheart_sig)
    
    cat(sprintf("\nHuman analysis:\n"))
    cat(sprintf("  Heart-specific genes: %d\n", length(heart_specific)))
    cat(sprintf("  Non-heart-specific genes: %d\n", length(nonheart_specific)))
    cat(sprintf("  Shared genes: %d\n", length(shared)))
  }
}

# =============================================================================
# CREATE VISUALIZATIONS
# =============================================================================

cat("\nCreating visualizations...\n")

if (!is.null(all_rra_results) && nrow(all_rra_results) > 0) {
  # Plot rank score distributions
  pdf(file.path(PATHS$PLOTS, "rra_rank_score_distributions.pdf"), 
      width = 10, height = 6)
  
  p <- ggplot(all_rra_results, aes(x = -log10(rank_score), fill = direction)) +
    geom_histogram(bins = 50, alpha = 0.7) +
    facet_wrap(~ subset, scales = "free_y") +
    scale_fill_manual(values = c("Up" = "red", "Down" = "blue")) +
    theme_minimal() +
    labs(title = "Rank Score Distributions",
         x = "-log10(Rank Score)",
         y = "Count",
         fill = "Direction") +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "black")
  
  print(p)
  dev.off()
  
  # Top genes barplot
  for (subset in unique(all_rra_results$subset)) {
    subset_data <- all_rra_results %>% 
      filter(subset == !!subset, significant) %>%
      arrange(rank_score) %>%
      slice_head(n = 20)
    
    if (nrow(subset_data) > 0) {
      pdf(file.path(PATHS$PLOTS, sprintf("rra_top_genes_%s.pdf", subset)), 
          width = 10, height = 8)
      
      p <- ggplot(subset_data, aes(x = reorder(gene, -rank_score), 
                                   y = -log10(rank_score), 
                                   fill = direction)) +
        geom_bar(stat = "identity") +
        coord_flip() +
        scale_fill_manual(values = c("Up" = "red", "Down" = "blue")) +
        theme_minimal() +
        labs(title = sprintf("Top 20 Genes - %s", subset),
             x = "Gene",
             y = "-log10(Rank Score)",
             fill = "Direction")
      
      print(p)
      dev.off()
    }
  }
}

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

# Save individual subset results
if (!is.null(rra_all)) {
  write_csv(rra_all, file.path(PATHS$TABLES, "rra_all_comparisons.csv"))
  cat("  Saved: rra_all_comparisons.csv\n")
}

if (!is.null(rra_human_heart)) {
  write_csv(rra_human_heart, file.path(PATHS$TABLES, "rra_human_heart.csv"))
  cat("  Saved: rra_human_heart.csv\n")
}

if (!is.null(rra_human_nonheart)) {
  write_csv(rra_human_nonheart, file.path(PATHS$TABLES, "rra_human_nonheart.csv"))
  cat("  Saved: rra_human_nonheart.csv\n")
}

if (!is.null(all_rra_results)) {
  # Save combined results
  write_csv(all_rra_results, 
            file.path(PATHS$TABLES, "rra_all_subsets_combined.csv"))
  
  # Save comparison summary
  if (exists("sig_summary")) {
    write_csv(sig_summary, 
              file.path(PATHS$TABLES, "rra_genes_across_subsets.csv"))
  }
}

# Save as RDS for downstream modules
saveRDS(list(
  all = rra_all,
  human_heart = rra_human_heart,
  human_nonheart = rra_human_nonheart
), file.path(PATHS$RESULTS, "rra_results.rds"))

# =============================================================================
# SUMMARY OUTPUT
# =============================================================================

cat("\n=== RRA META-ANALYSIS SUMMARY ===\n")

for (subset_name in c("all_comparisons", "human_heart", "human_nonheart")) {
  if (subset_name == "all_comparisons") res <- rra_all
  else if (subset_name == "human_heart") res <- rra_human_heart
  else res <- rra_human_nonheart
  
  if (!is.null(res)) {
    sig <- res %>% filter(significant)
    cat(sprintf("\n%s:\n", subset_name))
    cat(sprintf("  Total genes: %d\n", nrow(res)))
    cat(sprintf("  Significant: %d\n", nrow(sig)))
    if (nrow(sig) > 0) {
      cat(sprintf("    Up: %d, Down: %d\n", 
                  sum(sig$direction == "Up"),
                  sum(sig$direction == "Down")))
      cat(sprintf("    Mean consistency: %.1f%%\n", 
                  mean(sig$direction_consistency, na.rm = TRUE) * 100))
    }
  }
}

cat("\nRRA meta-analysis complete.\n")
cat(sprintf("Results saved to: %s\n", PATHS$TABLES))

