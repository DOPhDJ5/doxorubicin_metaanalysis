#!/usr/bin/env Rscript
# =============================================================================
# MODULE 02a: Spearman Correlation Analysis (Significant Genes Only)
# =============================================================================
# Purpose: Calculate Spearman correlations between DE comparisons using only significant genes
# Input: all_de_results.rds from Module 01
# Output: spearman_results.rds (correlation matrix for downstream + heatmap plotting)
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
  TABLES = "DATA/tables/spearman",
  PLOTS = "DATA/plots/spearman"
)

# Parameters
FDR_THRESHOLD <- 0.05  # Significance threshold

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
# PREPARE DATA FOR CORRELATION (SIGNIFICANT GENES ONLY)
# =============================================================================

cat("Preparing data matrix using significant genes only...\n")

# Extract logFC values for SIGNIFICANT genes in each comparison
sig_genes_per_comparison <- list()
logfc_sig_list <- list()

for (comp_id in names(de_results)) {
  df <- de_results[[comp_id]]
  
  # Filter for significant genes
  sig_df <- df %>% filter(FDR < FDR_THRESHOLD)
  
  if (nrow(sig_df) > 0) {
    sig_genes_per_comparison[[comp_id]] <- sig_df$Gene
    logfc_sig_list[[comp_id]] <- setNames(sig_df$logFC, sig_df$Gene)
  } else {
    sig_genes_per_comparison[[comp_id]] <- character(0)
    logfc_sig_list[[comp_id]] <- numeric(0)
  }
}

# Report statistics
n_sig_per_comp <- sapply(sig_genes_per_comparison, length)
cat(sprintf("Significant genes per comparison: median=%d, min=%d, max=%d\n",
            median(n_sig_per_comp), min(n_sig_per_comp), max(n_sig_per_comp)))

# Get union of all significant genes
all_sig_genes <- unique(unlist(sig_genes_per_comparison))
cat(sprintf("Total unique significant genes across all comparisons: %d\n", 
            length(all_sig_genes)))

# Create matrix with significant genes as rows, comparisons as columns
logfc_matrix <- matrix(NA, 
                       nrow = length(all_sig_genes), 
                       ncol = length(de_results),
                       dimnames = list(all_sig_genes, names(de_results)))

# Fill the matrix with logFC values for significant genes
for (i in 1:length(de_results)) {
  comp_id <- names(de_results)[i]
  
  # Get the significant genes for this comparison
  sig_genes <- sig_genes_per_comparison[[comp_id]]
  
  if (length(sig_genes) > 0) {
    # Match genes and add logFC values
    gene_idx <- match(sig_genes, all_sig_genes)
    logfc_matrix[gene_idx, i] <- logfc_sig_list[[comp_id]][sig_genes]
  }
}

# Report sparsity
sparsity <- sum(is.na(logfc_matrix)) / length(logfc_matrix)
cat(sprintf("Matrix sparsity: %.1f%% NA values\n", sparsity * 100))

# =============================================================================
# CALCULATE SPEARMAN CORRELATIONS
# =============================================================================

cat("\nCalculating Spearman correlations...\n")

# Calculate correlation matrix using pairwise complete observations
cor_matrix <- cor(logfc_matrix, 
                  method = "spearman", 
                  use = "pairwise.complete.obs")

# Count number of shared significant genes for each pair
n_shared_sig <- matrix(NA, 
                       nrow = ncol(logfc_matrix), 
                       ncol = ncol(logfc_matrix),
                       dimnames = list(names(de_results), names(de_results)))

for (i in 1:ncol(logfc_matrix)) {
  for (j in 1:ncol(logfc_matrix)) {
    # Count genes that are significant in BOTH comparisons
    n_shared_sig[i,j] <- sum(!is.na(logfc_matrix[,i]) & !is.na(logfc_matrix[,j]))
  }
}

# =============================================================================
# CALCULATE P-VALUES
# =============================================================================

cat("Calculating correlation p-values...\n")

# Function to calculate p-value for Spearman correlation
spearman_test <- function(x, y) {
  valid <- complete.cases(x, y)
  if (sum(valid) < 3) return(NA)  # Need at least 3 pairs
  
  test <- cor.test(x[valid], y[valid], method = "spearman")
  return(test$p.value)
}

# Calculate p-value matrix
p_matrix <- matrix(NA, 
                   nrow = ncol(logfc_matrix), 
                   ncol = ncol(logfc_matrix),
                   dimnames = list(names(de_results), names(de_results)))

pb <- txtProgressBar(min = 0, max = ncol(logfc_matrix)-1, style = 3)
for (i in 1:(ncol(logfc_matrix)-1)) {
  setTxtProgressBar(pb, i)
  for (j in (i+1):ncol(logfc_matrix)) {
    if (n_shared_sig[i,j] >= 3) {  # Only calculate if enough shared genes
      p_matrix[i,j] <- spearman_test(logfc_matrix[,i], logfc_matrix[,j])
      p_matrix[j,i] <- p_matrix[i,j]  # Symmetric matrix
    }
  }
}
close(pb)
diag(p_matrix) <- 0  # Self-correlation p-value = 0

# =============================================================================
# CREATE SUMMARY STATISTICS
# =============================================================================

cat("\nCreating summary statistics...\n")

# Extract metadata for each comparison
comparison_info <- bind_rows(lapply(names(de_results), function(comp_id) {
  df <- de_results[[comp_id]][1,]  # Get first row for metadata
  data.frame(
    comparison_id = comp_id,
    species = df$species,
    tissue = df$tissue,
    dose_category = df$dose_category,
    duration_category = df$duration_category,
    n_sig_genes = n_sig_per_comp[comp_id],
    stringsAsFactors = FALSE
  )
}))

# Create summary table
cor_summary <- data.frame(
  comparison1 = rep(rownames(cor_matrix), each = ncol(cor_matrix)),
  comparison2 = rep(colnames(cor_matrix), nrow(cor_matrix)),
  correlation = as.vector(cor_matrix),
  p_value = as.vector(p_matrix),
  n_shared_sig_genes = as.vector(n_shared_sig),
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

# 1. Correlation distribution
pdf(file.path(PATHS$PLOTS, "spearman_correlation_distribution_sig_genes.pdf"), 
    width = 8, height = 6)

cor_values <- cor_matrix[upper.tri(cor_matrix)]
cor_values_valid <- cor_values[!is.na(cor_values)]

hist(cor_values_valid, 
     breaks = 50,
     main = "Distribution of Spearman Correlations (Significant Genes Only)",
     xlab = "Spearman Correlation Coefficient",
     col = "lightblue",
     border = "darkblue")
abline(v = median(cor_values_valid), col = "red", lwd = 2, lty = 2)
legend("topright", 
       legend = c(paste("Median =", round(median(cor_values_valid), 3)),
                  paste("n =", length(cor_values_valid), "pairs")),
       col = c("red", NA), lty = c(2, NA), lwd = c(2, NA))

dev.off()

# 2. Number of shared significant genes distribution
pdf(file.path(PATHS$PLOTS, "n_shared_sig_genes_distribution.pdf"), 
    width = 8, height = 6)

n_shared_values <- n_shared_sig[upper.tri(n_shared_sig)]
hist(n_shared_values,
     breaks = 30,
     main = "Distribution of Shared Significant Genes",
     xlab = "Number of Shared Significant Genes",
     col = "lightgreen",
     border = "darkgreen")
abline(v = median(n_shared_values), col = "red", lwd = 2, lty = 2)
legend("topright",
       legend = paste("Median =", median(n_shared_values)),
       col = "red", lty = 2, lwd = 2)

dev.off()

# =============================================================================
# SAVE OUTPUTS
# =============================================================================

cat("\nSaving results...\n")

# Create result object with everything needed for heatmap plotting later
spearman_results <- list(
  correlation_matrix = cor_matrix,
  p_value_matrix = p_matrix,
  n_shared_sig_genes = n_shared_sig,
  logfc_matrix = logfc_matrix,  # This is now only significant genes
  summary_table = cor_summary,
  comparison_info = comparison_info,
  all_sig_genes = all_sig_genes,
  sig_genes_per_comparison = sig_genes_per_comparison
)

# Save for downstream modules
saveRDS(spearman_results, file.path(PATHS$RESULTS, "spearman_results.rds"))

# Save key tables for inspection
write_csv(as.data.frame(cor_matrix) %>% rownames_to_column("comparison_id"),
          file.path(PATHS$TABLES, "spearman_correlation_matrix_sig_genes.csv"))

write_csv(cor_summary %>% arrange(desc(abs(correlation))),
          file.path(PATHS$TABLES, "spearman_correlation_summary_sig_genes.csv"))

write_csv(comparison_info,
          file.path(PATHS$TABLES, "comparison_metadata_with_sig_counts.csv"))

# =============================================================================
# SUMMARY OUTPUT
# =============================================================================

cat("\n=== SPEARMAN CORRELATION SUMMARY (SIGNIFICANT GENES) ===\n")
cat(sprintf("FDR threshold: %.2f\n", FDR_THRESHOLD))
cat(sprintf("Total unique significant genes: %d\n", length(all_sig_genes)))
cat(sprintf("Total comparisons: %d\n", nrow(cor_matrix)))
cat(sprintf("Valid correlation pairs: %d\n", sum(!is.na(cor_values))))
cat(sprintf("Median correlation: %.3f\n", median(cor_values_valid)))
cat(sprintf("Mean correlation: %.3f\n", mean(cor_values_valid)))
cat(sprintf("Correlation range: [%.3f, %.3f]\n", 
            min(cor_values_valid), max(cor_values_valid)))

# Show comparisons with few significant genes
low_sig <- comparison_info %>% 
  filter(n_sig_genes < 10) %>%
  arrange(n_sig_genes)

if (nrow(low_sig) > 0) {
  cat(sprintf("\nComparisons with <10 significant genes: %d\n", nrow(low_sig)))
  print(head(low_sig %>% select(comparison_id, n_sig_genes, tissue, species), 5))
}

# Show top correlated pairs
high_cor <- cor_summary %>% 
  filter(abs(correlation) > 0.7, !is.na(correlation)) %>%
  arrange(desc(abs(correlation)))

if (nrow(high_cor) > 0) {
  cat(sprintf("\nHighly correlated pairs (|r| > 0.7): %d\n", nrow(high_cor)))
  print(head(high_cor %>% 
               select(comparison1, comparison2, correlation, n_shared_sig_genes, 
                      tissue1, tissue2) %>%
               mutate(correlation = round(correlation, 3)), 5))
}

cat("\nSpearman correlation analysis complete (significant genes only).\n")
cat(sprintf("Results saved to: %s/spearman_results.rds\n", PATHS$RESULTS))
