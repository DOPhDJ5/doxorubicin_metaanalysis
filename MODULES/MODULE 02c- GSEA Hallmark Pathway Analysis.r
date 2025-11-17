#!/usr/bin/env Rscript
# =============================================================================
# MODULE 02c: GSEA Hallmark Pathway Analysis
# =============================================================================
# Purpose: Perform GSEA with hallmark gene sets and calculate pathway similarity between comparisons
# Input: all_de_results.rds from Module 01
# Output: gsea_results.rds (NES matrix and pathway similarities for downstream + heatmap plotting)
# =============================================================================

library(tidyverse)
library(fgsea)
library(msigdbr)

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
  TABLES = "DATA/tables/gsea",
  PLOTS = "DATA/plots/gsea"
)

# GSEA parameters
GSEA_PARAMS <- list(
  MIN_SIZE = 15,
  MAX_SIZE = 500,
  NPERM = 10000,
  N_THREADS = 4,
  SEED = 42
)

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
# LOAD HALLMARK GENE SETS
# =============================================================================

cat("Loading MSigDB Hallmark gene sets...\n")

# Get hallmark gene sets for both human and mouse
hallmark_human <- msigdbr(species = "Homo sapiens", category = "H") %>%
  select(gs_name, gene_symbol) %>%
  group_by(gs_name) %>%
  summarise(genes = list(unique(gene_symbol)), .groups = "drop")

hallmark_mouse <- msigdbr(species = "Mus musculus", category = "H") %>%
  select(gs_name, gene_symbol) %>%
  group_by(gs_name) %>%
  summarise(genes = list(unique(gene_symbol)), .groups = "drop")

# Convert to named lists for fgsea
hallmark_list_human <- setNames(hallmark_human$genes, hallmark_human$gs_name)
hallmark_list_mouse <- setNames(hallmark_mouse$genes, hallmark_mouse$gs_name)

# Clean pathway names (remove HALLMARK_ prefix)
names(hallmark_list_human) <- gsub("^HALLMARK_", "", names(hallmark_list_human))
names(hallmark_list_mouse) <- gsub("^HALLMARK_", "", names(hallmark_list_mouse))

cat(sprintf("Loaded %d hallmark pathways\n", length(hallmark_list_human)))

# =============================================================================
# RUN GSEA FOR EACH COMPARISON
# =============================================================================

cat("\nRunning GSEA for all comparisons...\n")

# Store GSEA results for each comparison
gsea_results_list <- list()
nes_matrix <- matrix(NA, 
                     nrow = length(hallmark_list_human),
                     ncol = length(de_results),
                     dimnames = list(names(hallmark_list_human), names(de_results)))

# Progress bar
pb <- txtProgressBar(min = 0, max = length(de_results), style = 3)

for (i in 1:length(de_results)) {
  setTxtProgressBar(pb, i)
  
  comp_id <- names(de_results)[i]
  df <- de_results[[comp_id]]
  
  # Get species and select appropriate gene sets
  species <- df$species[1]
  if (species == "human") {
    gene_sets <- hallmark_list_human
  } else {
    gene_sets <- hallmark_list_mouse
  }
  
  # Create ranked gene list (by t-statistic or logFC/SE approximation)
  # Using signed -log10(p-value) * sign(logFC) as ranking metric
  df <- df %>%
    mutate(
      rank_metric = -log10(PValue + 1e-300) * sign(logFC)
    ) %>%
    arrange(desc(rank_metric))
  
  # Create named vector for fgsea
  gene_ranks <- setNames(df$rank_metric, df$Gene)
  gene_ranks <- gene_ranks[!is.na(gene_ranks)]
  gene_ranks <- gene_ranks[is.finite(gene_ranks)]
  
  # Run GSEA
  set.seed(GSEA_PARAMS$SEED)
  gsea_res <- fgsea(
    pathways = gene_sets,
    stats = gene_ranks,
    minSize = GSEA_PARAMS$MIN_SIZE,
    maxSize = GSEA_PARAMS$MAX_SIZE,
    nPermSimple = GSEA_PARAMS$NPERM,
    nproc = GSEA_PARAMS$N_THREADS
  )
  
  # Store results
  gsea_res <- gsea_res %>%
    arrange(pathway) %>%
    mutate(comparison = comp_id)
  
  gsea_results_list[[comp_id]] <- gsea_res
  
  # Extract NES values for matrix
  nes_values <- setNames(gsea_res$NES, gsea_res$pathway)
  nes_matrix[names(nes_values), comp_id] <- nes_values
}

close(pb)

# =============================================================================
# CALCULATE PATHWAY-BASED SIMILARITY
# =============================================================================

cat("\nCalculating pathway-based similarities...\n")

# Calculate correlation between pathway profiles
pathway_cor_matrix <- cor(nes_matrix, 
                          method = "pearson", 
                          use = "pairwise.complete.obs")

# Calculate cosine similarity
cosine_similarity <- function(x, y) {
  valid <- complete.cases(x, y)
  if (sum(valid) < 3) return(NA)
  
  x <- x[valid]
  y <- y[valid]
  
  return(sum(x * y) / (sqrt(sum(x^2)) * sqrt(sum(y^2))))
}

# Cosine similarity matrix
cosine_matrix <- matrix(NA, 
                        nrow = ncol(nes_matrix),
                        ncol = ncol(nes_matrix),
                        dimnames = list(colnames(nes_matrix), colnames(nes_matrix)))

for (i in 1:ncol(nes_matrix)) {
  for (j in 1:ncol(nes_matrix)) {
    if (i == j) {
      cosine_matrix[i,j] <- 1
    } else {
      cosine_matrix[i,j] <- cosine_similarity(nes_matrix[,i], nes_matrix[,j])
    }
  }
}

# =============================================================================
# PATHWAY ENRICHMENT SUMMARY
# =============================================================================

cat("Creating pathway enrichment summary...\n")

# Combine all GSEA results
all_gsea <- bind_rows(gsea_results_list)

# Find consistently enriched pathways
pathway_summary <- all_gsea %>%
  group_by(pathway) %>%
  summarise(
    n_sig = sum(padj < 0.05, na.rm = TRUE),
    n_total = n(),
    prop_sig = n_sig / n_total,
    median_NES = median(NES, na.rm = TRUE),
    mean_NES = mean(NES, na.rm = TRUE),
    sd_NES = sd(NES, na.rm = TRUE),
    n_pos_sig = sum(padj < 0.05 & NES > 0, na.rm = TRUE),
    n_neg_sig = sum(padj < 0.05 & NES < 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(prop_sig))

# Extract metadata
comparison_info <- bind_rows(lapply(names(de_results), function(comp_id) {
  df <- de_results[[comp_id]][1,]
  data.frame(
    comparison_id = comp_id,
    species = df$species,
    tissue = df$tissue,
    dose_category = df$dose_category,
    duration_category = df$duration_category,
    stringsAsFactors = FALSE
  )
}))

# =============================================================================
# DIAGNOSTIC PLOTS
# =============================================================================

cat("Creating diagnostic plots...\n")

# 1. Distribution of NES values
pdf(file.path(PATHS$PLOTS, "gsea_nes_distribution.pdf"), 
    width = 10, height = 6)

par(mfrow = c(1, 2))

# Overall NES distribution
all_nes <- as.vector(nes_matrix)
all_nes <- all_nes[!is.na(all_nes)]

hist(all_nes,
     breaks = 50,
     main = "Distribution of NES Values",
     xlab = "Normalized Enrichment Score (NES)",
     col = "lightblue",
     border = "darkblue")
abline(v = 0, col = "red", lwd = 2, lty = 2)
abline(v = c(-2, 2), col = "orange", lwd = 1, lty = 3)

# Pathway correlation distribution
cor_values <- pathway_cor_matrix[upper.tri(pathway_cor_matrix)]
hist(cor_values,
     breaks = 30,
     main = "Pathway Profile Correlations",
     xlab = "Pearson Correlation",
     col = "lightgreen",
     border = "darkgreen",
     xlim = c(-1, 1))
abline(v = median(cor_values, na.rm = TRUE), col = "red", lwd = 2, lty = 2)

dev.off()

# 2. Top enriched pathways
pdf(file.path(PATHS$PLOTS, "gsea_top_pathways.pdf"), 
    width = 10, height = 8)

top_pathways <- pathway_summary %>%
  filter(prop_sig > 0.2) %>%
  slice_max(prop_sig, n = 15)

if (nrow(top_pathways) > 0) {
  p <- ggplot(top_pathways, aes(x = reorder(pathway, prop_sig), y = prop_sig)) +
    geom_bar(stat = "identity", fill = "steelblue") +
    coord_flip() +
    labs(title = "Most Consistently Significant Pathways",
         x = "Pathway",
         y = "Proportion of Comparisons Significant (FDR < 0.05)") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 10))
  print(p)
}

dev.off()

# 3. Pathway NES heatmap for top variable pathways
pdf(file.path(PATHS$PLOTS, "gsea_variable_pathways.pdf"), 
    width = 12, height = 8)

# Find most variable pathways
pathway_variance <- apply(nes_matrix, 1, var, na.rm = TRUE)
top_var_pathways <- names(sort(pathway_variance, decreasing = TRUE)[1:20])

# 3. Pathway NES heatmap for top variable pathways
library(pheatmap)

pdf(file.path(PATHS$PLOTS, "gsea_variable_pathways.pdf"), 
    width = 12, height = 8)

# Find most variable pathways
pathway_variance <- apply(nes_matrix, 1, var, na.rm = TRUE)
# Remove pathways with no variance (all NAs)
pathway_variance <- pathway_variance[!is.na(pathway_variance)]
top_var_pathways <- names(sort(pathway_variance, decreasing = TRUE)[1:min(20, length(pathway_variance))])

# Create heatmap data
heatmap_data <- nes_matrix[top_var_pathways, ]

# Option 1: Replace NAs with 0
heatmap_data_clean <- heatmap_data
heatmap_data_clean[is.na(heatmap_data_clean)] <- 0

# Option 2: Or remove comparisons with too many NAs
# col_na_prop <- colSums(is.na(heatmap_data)) / nrow(heatmap_data)
# heatmap_data_clean <- heatmap_data[, col_na_prop < 0.5]

if (nrow(heatmap_data_clean) > 1 & ncol(heatmap_data_clean) > 1) {
  pheatmap(heatmap_data_clean,
           color = colorRampPalette(c("blue", "white", "red"))(100),
           breaks = seq(-3, 3, length.out = 101),
           cluster_rows = TRUE,
           cluster_cols = TRUE,
           show_colnames = FALSE,
           main = "Top 20 Most Variable Pathways",
           fontsize_row = 8)
} else {
  plot.new()
  text(0.5, 0.5, "Insufficient data for heatmap", cex = 2)
}

dev.off()
# =============================================================================
# SAVE OUTPUTS
# =============================================================================

cat("\nSaving results...\n")

# Create comprehensive result object
gsea_results <- list(
  gsea_results_list = gsea_results_list,
  nes_matrix = nes_matrix,
  pathway_cor_matrix = pathway_cor_matrix,
  cosine_matrix = cosine_matrix,
  pathway_summary = pathway_summary,
  comparison_info = comparison_info,
  hallmark_human = hallmark_list_human,
  hallmark_mouse = hallmark_list_mouse
)

# Save for downstream modules
saveRDS(gsea_results, file.path(PATHS$RESULTS, "gsea_results.rds"))

# Save key tables for inspection
write_csv(as.data.frame(nes_matrix) %>% rownames_to_column("pathway"),
          file.path(PATHS$TABLES, "gsea_nes_matrix.csv"))

write_csv(as.data.frame(pathway_cor_matrix) %>% rownames_to_column("comparison_id"),
          file.path(PATHS$TABLES, "gsea_pathway_correlation_matrix.csv"))

write_csv(pathway_summary,
          file.path(PATHS$TABLES, "gsea_pathway_summary.csv"))

# Save detailed GSEA results for each comparison
all_gsea_detailed <- all_gsea %>%
  select(comparison, pathway, NES, ES, pval, padj, size) %>%
  arrange(comparison, padj)

write_csv(all_gsea_detailed,
          file.path(PATHS$TABLES, "gsea_all_results_detailed.csv"))

# =============================================================================
# SUMMARY OUTPUT
# =============================================================================

cat("\n=== GSEA HALLMARK ANALYSIS SUMMARY ===\n")
cat(sprintf("Total comparisons: %d\n", length(de_results)))
cat(sprintf("Hallmark pathways analyzed: %d\n", nrow(nes_matrix)))
cat(sprintf("Median pathway correlation: %.3f\n", 
            median(cor_values, na.rm = TRUE)))

# Most enriched pathways
cat("\n=== Most Consistently Enriched Pathways ===\n")
print(head(pathway_summary %>% 
             select(pathway, prop_sig, median_NES, n_pos_sig, n_neg_sig), 10))

# Highly correlated comparison pairs by pathway profile
high_cor_pairs <- which(pathway_cor_matrix > 0.8 & upper.tri(pathway_cor_matrix), 
                        arr.ind = TRUE)

if (nrow(high_cor_pairs) > 0) {
  cat(sprintf("\nHighly correlated pathway profiles (r > 0.8): %d pairs\n", 
              nrow(high_cor_pairs)))
  
  for (i in 1:min(5, nrow(high_cor_pairs))) {
    comp1 <- rownames(pathway_cor_matrix)[high_cor_pairs[i,1]]
    comp2 <- colnames(pathway_cor_matrix)[high_cor_pairs[i,2]]
    cor_val <- pathway_cor_matrix[high_cor_pairs[i,1], high_cor_pairs[i,2]]
    cat(sprintf("  %s vs %s: r = %.3f\n", comp1, comp2, cor_val))
  }
}

cat("\nGSEA analysis complete.\n")
cat(sprintf("Results saved to: %s/gsea_results.rds\n", PATHS$RESULTS))