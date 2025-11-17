#!/usr/bin/env Rscript
# =============================================================================
# MODULE 02b: Jaccard Similarity Analysis
# =============================================================================
# Purpose: Calculate Jaccard similarity between DE comparisons based on significant gene overlap
# Input: all_de_results.rds from Module 01
# Output: jaccard_results.rds (similarity matrix for downstream + heatmap plotting)
# =============================================================================

library(tidyverse)

# =============================================================================
# CONFIGURATION
# =============================================================================

PROJECT_DIR <- "~/Desktop/Michigan State University/Chen Lab/DJ_doxorubicin_metaanalysis"
setwd(PROJECT_DIR)

PATHS <- list(
  # Input
  DE_RESULTS = "RESULTS/all_de_results.rds",
  
  # Output
  RESULTS = "RESULTS",
  TABLES = "DATA/tables/jaccard",
  PLOTS = "DATA/plots/jaccard"
)

# Parameters
FDR_THRESHOLD <- 0.05  # Significance threshold
LOGFC_THRESHOLD <- 0  # For separating up/down genes (can adjust if needed)

# Create output directories
dir.create(PATHS$TABLES, showWarnings = FALSE, recursive = TRUE)
dir.create(PATHS$PLOTS, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# LOAD DATA
# =============================================================================

cat("Loading DE results...\n")
de_results <- readRDS(PATHS$DE_RESULTS)
cat(sprintf("Loaded %d comparisons\n", length(de_results)))

# =============================================================================
# EXTRACT SIGNIFICANT GENE SETS
# =============================================================================

cat("Extracting significant gene sets...\n")

# For each comparison, get sets of:
# 1. All significant genes
# 2. Up-regulated genes
# 3. Down-regulated genes

sig_genes <- list()
up_genes <- list()
down_genes <- list()

for (comp_id in names(de_results)) {
  df <- de_results[[comp_id]]
  
  # All significant
  sig_df <- df %>% filter(FDR < FDR_THRESHOLD)
  sig_genes[[comp_id]] <- sig_df$Gene
  
  # Up-regulated
  up_df <- sig_df %>% filter(logFC > LOGFC_THRESHOLD)
  up_genes[[comp_id]] <- up_df$Gene
  
  # Down-regulated
  down_df <- sig_df %>% filter(logFC < LOGFC_THRESHOLD)
  down_genes[[comp_id]] <- down_df$Gene
}

# Report statistics
n_sig <- sapply(sig_genes, length)
n_up <- sapply(up_genes, length)
n_down <- sapply(down_genes, length)

cat(sprintf("Significant genes per comparison: median=%d, min=%d, max=%d\n",
            median(n_sig), min(n_sig), max(n_sig)))
cat(sprintf("Up-regulated: median=%d, Down-regulated: median=%d\n",
            median(n_up), median(n_down)))

# =============================================================================
# CALCULATE JACCARD INDICES
# =============================================================================

cat("\nCalculating Jaccard similarities...\n")

# Function to calculate Jaccard index
jaccard <- function(set1, set2) {
  if (length(set1) == 0 & length(set2) == 0) return(NA)
  if (length(set1) == 0 | length(set2) == 0) return(0)
  
  intersection <- length(intersect(set1, set2))
  union <- length(union(set1, set2))
  
  if (union == 0) return(NA)
  return(intersection / union)
}

# Initialize matrices
comp_names <- names(de_results)
n_comps <- length(comp_names)

# Matrices for different Jaccard calculations
jaccard_all <- matrix(NA, nrow = n_comps, ncol = n_comps,
                      dimnames = list(comp_names, comp_names))
jaccard_up <- matrix(NA, nrow = n_comps, ncol = n_comps,
                     dimnames = list(comp_names, comp_names))
jaccard_down <- matrix(NA, nrow = n_comps, ncol = n_comps,
                       dimnames = list(comp_names, comp_names))
jaccard_directional <- matrix(NA, nrow = n_comps, ncol = n_comps,
                              dimnames = list(comp_names, comp_names))

# Overlap counts
n_intersect_all <- matrix(0, nrow = n_comps, ncol = n_comps,
                          dimnames = list(comp_names, comp_names))
n_union_all <- matrix(0, nrow = n_comps, ncol = n_comps,
                      dimnames = list(comp_names, comp_names))

# Calculate pairwise Jaccard indices
pb <- txtProgressBar(min = 0, max = n_comps, style = 3)
for (i in 1:n_comps) {
  setTxtProgressBar(pb, i)
  for (j in 1:n_comps) {
    comp1 <- comp_names[i]
    comp2 <- comp_names[j]
    
    if (i == j) {
      # Self-comparison
      jaccard_all[i,j] <- 1
      jaccard_up[i,j] <- 1
      jaccard_down[i,j] <- 1
      jaccard_directional[i,j] <- 1
      n_intersect_all[i,j] <- length(sig_genes[[comp1]])
      n_union_all[i,j] <- length(sig_genes[[comp1]])
    } else {
      # All significant genes
      jaccard_all[i,j] <- jaccard(sig_genes[[comp1]], sig_genes[[comp2]])
      n_intersect_all[i,j] <- length(intersect(sig_genes[[comp1]], sig_genes[[comp2]]))
      n_union_all[i,j] <- length(union(sig_genes[[comp1]], sig_genes[[comp2]]))
      
      # Up-regulated only
      jaccard_up[i,j] <- jaccard(up_genes[[comp1]], up_genes[[comp2]])
      
      # Down-regulated only
      jaccard_down[i,j] <- jaccard(down_genes[[comp1]], down_genes[[comp2]])
      
      # Directional Jaccard (up-up + down-down overlap)
      up_intersect <- length(intersect(up_genes[[comp1]], up_genes[[comp2]]))
      down_intersect <- length(intersect(down_genes[[comp1]], down_genes[[comp2]]))
      total_union <- length(union(sig_genes[[comp1]], sig_genes[[comp2]]))
      
      if (total_union > 0) {
        jaccard_directional[i,j] <- (up_intersect + down_intersect) / total_union
      } else {
        jaccard_directional[i,j] <- NA
      }
    }
  }
}
close(pb)

# =============================================================================
# CREATE SUMMARY STATISTICS
# =============================================================================

cat("\nCreating summary statistics...\n")

# Extract metadata for each comparison
comparison_info <- bind_rows(lapply(comp_names, function(comp_id) {
  df <- de_results[[comp_id]][1,]
  data.frame(
    comparison_id = comp_id,
    species = df$species,
    tissue = df$tissue,
    dose_category = df$dose_category,
    duration_category = df$duration_category,
    n_sig = n_sig[comp_id],
    n_up = n_up[comp_id],
    n_down = n_down[comp_id],
    stringsAsFactors = FALSE
  )
}))

# Create summary table for all Jaccard indices
jaccard_summary <- data.frame(
  comparison1 = rep(rownames(jaccard_all), each = ncol(jaccard_all)),
  comparison2 = rep(colnames(jaccard_all), nrow(jaccard_all)),
  jaccard_all = as.vector(jaccard_all),
  jaccard_up = as.vector(jaccard_up),
  jaccard_down = as.vector(jaccard_down),
  jaccard_directional = as.vector(jaccard_directional),
  n_intersect = as.vector(n_intersect_all),
  n_union = as.vector(n_union_all),
  stringsAsFactors = FALSE
) %>%
  filter(comparison1 != comparison2) %>%
  left_join(comparison_info %>% rename_with(~paste0(.x, "1"), everything()), 
            by = c("comparison1" = "comparison_id1")) %>%
  left_join(comparison_info %>% rename_with(~paste0(.x, "2"), everything()), 
            by = c("comparison2" = "comparison_id2"))

# =============================================================================
# DIAGNOSTIC PLOTS
# =============================================================================

cat("Creating diagnostic plots...\n")

# 1. Jaccard distribution (all significant genes)
pdf(file.path(PATHS$PLOTS, "jaccard_distribution_all.pdf"), 
    width = 10, height = 6)

par(mfrow = c(1, 2))

# All significant
jaccard_values <- jaccard_all[upper.tri(jaccard_all)]
jaccard_values <- jaccard_values[!is.na(jaccard_values)]

hist(jaccard_values, 
     breaks = 30,
     main = "Jaccard Similarity (All Significant)",
     xlab = "Jaccard Index",
     col = "lightblue",
     border = "darkblue",
     xlim = c(0, 1))
abline(v = median(jaccard_values), col = "red", lwd = 2, lty = 2)
legend("topright", 
       legend = paste("Median =", round(median(jaccard_values), 3)),
       col = "red", lty = 2, lwd = 2)

# Directional
directional_values <- jaccard_directional[upper.tri(jaccard_directional)]
directional_values <- directional_values[!is.na(directional_values)]

hist(directional_values,
     breaks = 30,
     main = "Directional Jaccard Similarity",
     xlab = "Directional Jaccard Index",
     col = "lightgreen",
     border = "darkgreen",
     xlim = c(0, 1))
abline(v = median(directional_values), col = "red", lwd = 2, lty = 2)
legend("topright",
       legend = paste("Median =", round(median(directional_values), 3)),
       col = "red", lty = 2, lwd = 2)

dev.off()

# 2. Comparison of up vs down Jaccard
pdf(file.path(PATHS$PLOTS, "jaccard_up_vs_down.pdf"), 
    width = 8, height = 8)

up_values <- jaccard_up[upper.tri(jaccard_up)]
down_values <- jaccard_down[upper.tri(jaccard_down)]

# Remove NAs for plotting
valid_idx <- !is.na(up_values) & !is.na(down_values)
up_values <- up_values[valid_idx]
down_values <- down_values[valid_idx]

plot(up_values, down_values,
     xlab = "Jaccard Index (Up-regulated)",
     ylab = "Jaccard Index (Down-regulated)",
     main = "Up vs Down-regulated Gene Overlap",
     pch = 19, col = rgb(0, 0, 1, 0.3),
     xlim = c(0, max(c(up_values, down_values))),
     ylim = c(0, max(c(up_values, down_values))))
abline(a = 0, b = 1, col = "red", lty = 2)
text(0.8, 0.9, paste("n =", length(up_values), "pairs"), pos = 2)

dev.off()

# 3. Overlap size distribution
pdf(file.path(PATHS$PLOTS, "overlap_size_distribution.pdf"), 
    width = 8, height = 6)

overlap_sizes <- n_intersect_all[upper.tri(n_intersect_all)]
hist(overlap_sizes,
     breaks = 50,
     main = "Distribution of Overlapping Significant Genes",
     xlab = "Number of Overlapping Genes",
     col = "lightyellow",
     border = "orange")
abline(v = median(overlap_sizes), col = "red", lwd = 2, lty = 2)
legend("topright",
       legend = paste("Median =", median(overlap_sizes)),
       col = "red", lty = 2, lwd = 2)

dev.off()

# =============================================================================
# SAVE OUTPUTS
# =============================================================================

cat("\nSaving results...\n")

# Create result object with everything needed for heatmap plotting later
jaccard_results <- list(
  jaccard_all = jaccard_all,
  jaccard_up = jaccard_up,
  jaccard_down = jaccard_down,
  jaccard_directional = jaccard_directional,
  n_intersect = n_intersect_all,
  n_union = n_union_all,
  summary_table = jaccard_summary,
  comparison_info = comparison_info,
  sig_genes = sig_genes,
  up_genes = up_genes,
  down_genes = down_genes
)

# Save for downstream modules
saveRDS(jaccard_results, file.path(PATHS$RESULTS, "jaccard_results.rds"))

# Save key matrices for inspection
write_csv(as.data.frame(jaccard_all) %>% rownames_to_column("comparison_id"),
          file.path(PATHS$TABLES, "jaccard_matrix_all.csv"))

write_csv(as.data.frame(jaccard_directional) %>% rownames_to_column("comparison_id"),
          file.path(PATHS$TABLES, "jaccard_matrix_directional.csv"))

write_csv(jaccard_summary %>% arrange(desc(jaccard_all)),
          file.path(PATHS$TABLES, "jaccard_summary.csv"))

# =============================================================================
# SUMMARY OUTPUT
# =============================================================================

cat("\n=== JACCARD SIMILARITY SUMMARY ===\n")
cat(sprintf("FDR threshold: %.2f\n", FDR_THRESHOLD))
cat(sprintf("Total comparisons: %d\n", nrow(jaccard_all)))
cat(sprintf("Median Jaccard (all): %.3f\n", median(jaccard_values)))
cat(sprintf("Median Jaccard (directional): %.3f\n", median(directional_values)))
cat(sprintf("Jaccard range: [%.3f, %.3f]\n", 
            min(jaccard_values), max(jaccard_values)))

# Show top overlapping pairs
high_overlap <- jaccard_summary %>% 
  filter(jaccard_all > 0.3) %>%
  arrange(desc(jaccard_all))

if (nrow(high_overlap) > 0) {
  cat(sprintf("\nHighly similar pairs (Jaccard > 0.3): %d\n", nrow(high_overlap)))
  print(head(high_overlap %>% 
               select(comparison1, comparison2, jaccard_all, jaccard_directional, 
                      n_intersect, tissue1, tissue2) %>%
               mutate(across(starts_with("jaccard"), ~round(., 3))), 5))
}

# Tissue-specific overlap
same_tissue <- jaccard_summary %>% 
  filter(tissue1 == tissue2, !is.na(jaccard_all))

if (nrow(same_tissue) > 0) {
  tissue_summary <- same_tissue %>%
    group_by(tissue1) %>%
    summarise(
      n_pairs = n(),
      median_jaccard = median(jaccard_all),
      mean_jaccard = mean(jaccard_all),
      .groups = "drop"
    ) %>%
    arrange(desc(median_jaccard))
  
  cat("\n=== Same-tissue Jaccard similarity ===\n")
  print(head(tissue_summary, 10))
}

cat("\nJaccard similarity analysis complete.\n")
cat(sprintf("Results saved to: %s/jaccard_results.rds\n", PATHS$RESULTS))