#!/usr/bin/env Rscript
# =============================================================================
# MODULE 03: Plot Heatmaps
# =============================================================================
# Purpose: Create annotated heatmaps for Spearman, Jaccard, and GSEA similarities
# Input: spearman_results.rds, jaccard_results.rds, gsea_results.rds
# Output: Annotated heatmaps with metadata labels
# =============================================================================

library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(viridis)

# =============================================================================
# CONFIGURATION
# =============================================================================

PROJECT_DIR <- "~/Desktop/Michigan State University/Chen Lab/DJ_doxorubicin_metaanalysis"
setwd(PROJECT_DIR)

PATHS <- list(
  # Input
  SPEARMAN_RESULTS = "RESULTS/spearman_results.rds",
  JACCARD_RESULTS = "RESULTS/jaccard_results.rds",
  GSEA_RESULTS = "RESULTS/gsea_results.rds",
  COMPARISON_SUMMARY = "DATA/master_comparison_groups.csv",
  
  # Output
  PLOTS = "RESULTS/plots/combined_heatmaps"
)

# Parameters
MIN_SIG_GENES <- 50  # Minimum significant genes to include comparison

# Create output directory
dir.create(PATHS$PLOTS, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# LOAD DATA
# =============================================================================

cat("Loading similarity results and metadata...\n")

spearman_results <- readRDS(PATHS$SPEARMAN_RESULTS)
jaccard_results <- readRDS(PATHS$JACCARD_RESULTS)
gsea_results <- readRDS(PATHS$GSEA_RESULTS)

# Load master comparison groups for metadata
master_comparisons <- read_csv(PATHS$COMPARISON_SUMMARY, show_col_types = FALSE)

# Load the actual DE results summary for filtering by n_sig
de_summary <- read_csv("RESULTS/comparison_summary.csv", show_col_types = FALSE)

# =============================================================================
# FILTER COMPARISONS
# =============================================================================

cat("Filtering comparisons with >= 50 significant genes...\n")

# Get comparisons with sufficient significant genes from DE summary
valid_comparisons <- de_summary %>%
  filter(status == "SUCCESS", n_sig >= MIN_SIG_GENES) %>%
  pull(comparison_id)

# Also ensure they exist in master_comparisons
valid_comparisons <- intersect(valid_comparisons, master_comparisons$comparison_id)

cat(sprintf("Keeping %d comparisons (>=%d sig genes)\n", 
            length(valid_comparisons),
            MIN_SIG_GENES))

# Filter matrices to valid comparisons only
spearman_matrix <- spearman_results$correlation_matrix[valid_comparisons, valid_comparisons]
jaccard_all_matrix <- jaccard_results$jaccard_all[valid_comparisons, valid_comparisons]
jaccard_dir_matrix <- jaccard_results$jaccard_directional[valid_comparisons, valid_comparisons]
gsea_cor_matrix <- gsea_results$pathway_cor_matrix[valid_comparisons, valid_comparisons]

# =============================================================================
# PREPARE METADATA ANNOTATIONS (with suffix for duplicates)
# =============================================================================

cat("Preparing metadata annotations...\n")

# Get metadata from master_comparisons and merge with n_sig from de_summary
metadata <- master_comparisons %>%
  filter(comparison_id %in% valid_comparisons) %>%
  left_join(de_summary %>% 
              select(comparison_id, n_sig, n_up, n_down),
            by = "comparison_id")

# Check for duplicates and add suffix
if (any(duplicated(metadata$comparison_id))) {
  cat("Found duplicate comparison_ids, adding suffixes...\n")
  
  # Create unique IDs by adding suffix
  metadata <- metadata %>%
    group_by(comparison_id) %>%
    mutate(
      row_num = row_number(),
      comparison_id_unique = ifelse(row_num > 1, 
                                    paste0(comparison_id, "_", row_num),
                                    comparison_id)
    ) %>%
    ungroup() %>%
    select(-row_num)
  
  # Report changes
  duplicated_ids <- metadata %>%
    filter(comparison_id != comparison_id_unique) %>%
    select(comparison_id, comparison_id_unique)
  
  cat("Modified IDs:\n")
  print(duplicated_ids)
  
  # Use unique IDs
  metadata$comparison_id <- metadata$comparison_id_unique
  metadata <- metadata %>% select(-comparison_id_unique)
}

# Arrange to match matrix order
metadata <- metadata %>%
  arrange(match(comparison_id, rownames(spearman_matrix)))

# Create annotation dataframe for heatmap
annotation_df <- metadata %>%
  select(comparison_id, species, tissue, dose_category, duration_category) %>%
  column_to_rownames("comparison_id")

# =============================================================================
# DEFINE COLOR SCHEMES
# =============================================================================

cat("Setting up color schemes...\n")

# Define color schemes for annotations (matching actual data values)
ann_colors <- list(
  species = c("human" = "#E41A1C", "mouse" = "#377EB8"),
  
  tissue = c(
    "Heart" = "#8B0000",
    "Liver" = "#8B4513",
    "Kidney" = "#FF69B4",
    "Blood" = "#DC143C",
    "Brain" = "#9370DB",
    "Skeletal muscle" = "#FF8C00",
    "Bone" = "#DEB887",
    "Bone Marrow" = "#FFD700",
    "Lung" = "#87CEEB",
    "Breast" = "#FF1493",
    "Colon" = "#32CD32",
    "Skin" = "#F0E68C",
    "Ovary" = "#9932CC",
    "Endothelium" = "#4169E1",
    "Prostate" = "#708090",
    "Eye" = "#00CED1",
    "Vascular" = "#B22222",
    "Blood/Immune" = "#CD5C5C",
    "Embryo" = "#98FB98",
    "Pancreas" = "#DDA0DD"
  ),
  
  dose_category = c(
    "low" = "#FEE5D9",
    "medium" = "#FCAE91",
    "high" = "#FB6A4A",
    "very high" = "#CB181D"
  ),
  
  duration_category = c(
    "acute" = "#EFF3FF",
    "chronic" = "#3182BD"
  )
)

# Handle NAs in annotations by adding gray color
if (any(is.na(annotation_df$dose_category))) {
  ann_colors$dose_category <- c(ann_colors$dose_category, "NA" = "#CCCCCC")
  annotation_df$dose_category[is.na(annotation_df$dose_category)] <- "NA"
}

if (any(is.na(annotation_df$duration_category))) {
  ann_colors$duration_category <- c(ann_colors$duration_category, "NA" = "#CCCCCC")
  annotation_df$duration_category[is.na(annotation_df$duration_category)] <- "NA"
}

# Add any missing tissues with default colors
unique_tissues <- unique(annotation_df$tissue)
missing_tissues <- setdiff(unique_tissues, names(ann_colors$tissue))
if (length(missing_tissues) > 0) {
  cat("Adding colors for additional tissues:", missing_tissues, "\n")
  extra_colors <- colorRampPalette(brewer.pal(12, "Set3"))(length(missing_tissues))
  names(extra_colors) <- missing_tissues
  ann_colors$tissue <- c(ann_colors$tissue, extra_colors)
}

# =============================================================================
# CREATE HEATMAPS
# =============================================================================

cat("Creating annotated heatmaps...\n")

# Function to create consistent heatmap
create_similarity_heatmap <- function(matrix, title, filename, 
                                      color_scheme = "RdBu",
                                      breaks_range = c(-1, 1),
                                      cluster = TRUE) {
  
  # Handle NAs
  matrix_clean <- matrix
  matrix_clean[is.na(matrix_clean)] <- 0
  
  # Create breaks for color scale
  if (color_scheme == "RdBu") {
    colors <- rev(colorRampPalette(brewer.pal(11, "RdBu"))(100))
  } else if (color_scheme == "YlOrRd") {
    colors <- colorRampPalette(brewer.pal(9, "YlOrRd"))(100)
  } else {
    colors <- viridis(100)
  }
  
  breaks <- seq(breaks_range[1], breaks_range[2], length.out = 101)
  
  # Create heatmap
  pdf(file.path(PATHS$PLOTS, filename), width = 14, height = 12)
  
  pheatmap(matrix_clean,
           main = title,
           color = colors,
           breaks = breaks,
           annotation_row = annotation_df,
           annotation_col = annotation_df,
           annotation_colors = ann_colors,
           cluster_rows = cluster,
           cluster_cols = cluster,
           clustering_distance_rows = "euclidean",
           clustering_distance_cols = "euclidean",
           clustering_method = "complete",
           show_rownames = FALSE,
           show_colnames = FALSE,
           border_color = NA,
           fontsize = 10,
           fontsize_row = 6,
           fontsize_col = 6,
           annotation_legend = TRUE,
           legend = TRUE,
           legend_breaks = seq(breaks_range[1], breaks_range[2], by = 0.2),
           cellwidth = NA,
           cellheight = NA)
  
  dev.off()
  
  cat(sprintf("  Saved: %s\n", filename))
}

# 1. Spearman correlation heatmap
create_similarity_heatmap(
  spearman_matrix,
  title = "Spearman Correlation (Significant Genes Only)",
  filename = "spearman_correlation_heatmap.pdf",
  color_scheme = "RdBu",
  breaks_range = c(-1, 1)
)

# 2. Jaccard similarity heatmap (all significant)
create_similarity_heatmap(
  jaccard_all_matrix,
  title = "Jaccard Similarity (All Significant Genes)",
  filename = "jaccard_all_heatmap.pdf",
  color_scheme = "YlOrRd",
  breaks_range = c(0, 1)
)

# 3. Jaccard directional heatmap
create_similarity_heatmap(
  jaccard_dir_matrix,
  title = "Jaccard Similarity (Directional)",
  filename = "jaccard_directional_heatmap.pdf",
  color_scheme = "YlOrRd",
  breaks_range = c(0, 1)
)

# 4. GSEA pathway correlation heatmap
create_similarity_heatmap(
  gsea_cor_matrix,
  title = "GSEA Pathway Profile Correlation",
  filename = "gsea_correlation_heatmap.pdf",
  color_scheme = "RdBu",
  breaks_range = c(-1, 1)
)

# =============================================================================
# CREATE GSEA NES HEATMAP (Added Section)
# =============================================================================

cat("Creating GSEA pathway enrichment heatmap...\n")

# Get NES matrix from GSEA results
nes_matrix <- gsea_results$nes_matrix

# Filter to valid comparisons
nes_matrix_filtered <- nes_matrix[, valid_comparisons]

# Remove pathways with too many NAs (>50% missing)
na_prop <- rowSums(is.na(nes_matrix_filtered)) / ncol(nes_matrix_filtered)
nes_matrix_clean <- nes_matrix_filtered[na_prop < 0.5, ]

# Replace remaining NAs with 0
nes_matrix_clean[is.na(nes_matrix_clean)] <- 0

# Order pathways by variance (most variable at top)
pathway_variance <- apply(nes_matrix_clean, 1, var)
nes_matrix_ordered <- nes_matrix_clean[order(pathway_variance, decreasing = TRUE), ]

# Create two versions: all pathways and top variable pathways

# 1. Top 30 most variable pathways
pdf(file.path(PATHS$PLOTS, "gsea_nes_heatmap_top30.pdf"), 
    width = 14, height = 10)

pheatmap(nes_matrix_ordered[1:min(30, nrow(nes_matrix_ordered)), ],
         main = "GSEA Hallmark Pathway Enrichment (Top 30 Variable Pathways)",
         color = colorRampPalette(c("blue", "white", "red"))(100),
         breaks = seq(-3, 3, length.out = 101),
         annotation_col = annotation_df,
         annotation_colors = ann_colors,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         show_rownames = TRUE,
         show_colnames = FALSE,
         fontsize_row = 8,
         border_color = NA,
         legend_title = "NES")

dev.off()
cat("  Saved: gsea_nes_heatmap_top30.pdf\n")

# 2. All pathways (if desired)
if (nrow(nes_matrix_clean) <= 50) {  # Only if not too many pathways
  pdf(file.path(PATHS$PLOTS, "gsea_nes_heatmap_all.pdf"), 
      width = 14, height = 12)
  
  pheatmap(nes_matrix_clean,
           main = "GSEA Hallmark Pathway Enrichment (All Pathways)",
           color = colorRampPalette(c("blue", "white", "red"))(100),
           breaks = seq(-3, 3, length.out = 101),
           annotation_col = annotation_df,
           annotation_colors = ann_colors,
           cluster_rows = TRUE,
           cluster_cols = TRUE,
           clustering_distance_rows = "euclidean",
           clustering_distance_cols = "euclidean",
           clustering_method = "complete",
           show_rownames = TRUE,
           show_colnames = FALSE,
           fontsize_row = 6,
           border_color = NA,
           legend_title = "NES")
  
  dev.off()
  cat("  Saved: gsea_nes_heatmap_all.pdf\n")
}

# 3. Create a summary of most consistently enriched pathways
pathway_enrichment_summary <- data.frame(
  pathway = rownames(nes_matrix_clean),
  mean_NES = rowMeans(nes_matrix_clean, na.rm = TRUE),
  median_NES = apply(nes_matrix_clean, 1, median, na.rm = TRUE),
  prop_positive = rowSums(nes_matrix_clean > 0, na.rm = TRUE) / ncol(nes_matrix_clean),
  prop_negative = rowSums(nes_matrix_clean < 0, na.rm = TRUE) / ncol(nes_matrix_clean),
  prop_sig_pos = rowSums(nes_matrix_clean > 2, na.rm = TRUE) / ncol(nes_matrix_clean),
  prop_sig_neg = rowSums(nes_matrix_clean < -2, na.rm = TRUE) / ncol(nes_matrix_clean)
) %>%
  arrange(desc(abs(median_NES)))

# Save pathway summary
write_csv(pathway_enrichment_summary, 
          file.path(dirname(PATHS$PLOTS), "gsea_pathway_enrichment_summary.csv"))

# Plot most consistently enriched pathways
top_enriched <- pathway_enrichment_summary %>%
  filter(abs(median_NES) > 1) %>%
  slice_head(n = 20)

if (nrow(top_enriched) > 0) {
  pdf(file.path(PATHS$PLOTS, "gsea_top_enriched_pathways.pdf"), 
      width = 10, height = 8)
  
  p <- ggplot(top_enriched, aes(x = reorder(pathway, median_NES), y = median_NES)) +
    geom_bar(stat = "identity", aes(fill = median_NES > 0)) +
    scale_fill_manual(values = c("FALSE" = "blue", "TRUE" = "red"),
                      labels = c("Downregulated", "Upregulated"),
                      name = "Direction") +
    coord_flip() +
    theme_minimal() +
    labs(title = "Most Consistently Enriched Hallmark Pathways",
         x = "Pathway",
         y = "Median NES across comparisons") +
    geom_hline(yintercept = c(-2, 2), linetype = "dashed", alpha = 0.5) +
    theme(axis.text.y = element_text(size = 10))
  
  print(p)
  dev.off()
  cat("  Saved: gsea_top_enriched_pathways.pdf\n")
}

# Report summary statistics
cat("\n=== GSEA Pathway Enrichment Summary ===\n")
cat(sprintf("Total pathways analyzed: %d\n", nrow(nes_matrix_clean)))
cat(sprintf("Pathways with median |NES| > 2: %d\n", 
            sum(abs(pathway_enrichment_summary$median_NES) > 2)))

cat("\nTop 5 upregulated pathways:\n")
top_up <- pathway_enrichment_summary %>% 
  filter(median_NES > 0) %>% 
  slice_head(n = 5)
print(top_up[, c("pathway", "median_NES", "prop_sig_pos")])

cat("\nTop 5 downregulated pathways:\n")
top_down <- pathway_enrichment_summary %>% 
  filter(median_NES < 0) %>% 
  slice_head(n = 5)
print(top_down[, c("pathway", "median_NES", "prop_sig_neg")])

# =============================================================================
# CREATE COMBINED COMPARISON PLOT
# =============================================================================

cat("Creating combined comparison plot...\n")

# Prepare data for comparison
pdf(file.path(PATHS$PLOTS, "combined_similarity_comparison.pdf"), 
    width = 16, height = 6)

par(mfrow = c(1, 4))

# Extract upper triangular values
get_upper_tri <- function(mat) {
  mat[upper.tri(mat)]
}

spearman_vals <- get_upper_tri(spearman_matrix)
jaccard_vals <- get_upper_tri(jaccard_all_matrix)
jaccard_dir_vals <- get_upper_tri(jaccard_dir_matrix)
gsea_vals <- get_upper_tri(gsea_cor_matrix)

# Remove NAs
spearman_vals <- spearman_vals[!is.na(spearman_vals)]
jaccard_vals <- jaccard_vals[!is.na(jaccard_vals)]
jaccard_dir_vals <- jaccard_dir_vals[!is.na(jaccard_dir_vals)]
gsea_vals <- gsea_vals[!is.na(gsea_vals)]

# Plot distributions
hist(spearman_vals, breaks = 30, col = "lightblue", 
     main = "Spearman Correlation", xlab = "Correlation", xlim = c(-1, 1))
abline(v = median(spearman_vals), col = "red", lwd = 2, lty = 2)

hist(jaccard_vals, breaks = 30, col = "lightgreen",
     main = "Jaccard (All Sig)", xlab = "Similarity", xlim = c(0, 1))
abline(v = median(jaccard_vals), col = "red", lwd = 2, lty = 2)

hist(jaccard_dir_vals, breaks = 30, col = "lightyellow",
     main = "Jaccard (Directional)", xlab = "Similarity", xlim = c(0, 1))
abline(v = median(jaccard_dir_vals), col = "red", lwd = 2, lty = 2)

hist(gsea_vals, breaks = 30, col = "lightpink",
     main = "GSEA Pathway Correlation", xlab = "Correlation", xlim = c(-1, 1))
abline(v = median(gsea_vals), col = "red", lwd = 2, lty = 2)

dev.off()

# =============================================================================
# CREATE TISSUE-SPECIFIC HEATMAPS
# =============================================================================

cat("Creating tissue-specific heatmaps...\n")

# Get top 3 tissues with most comparisons
top_tissues <- metadata %>%
  count(tissue) %>%
  filter(n >= 5) %>%  # At least 5 comparisons
  slice_max(n, n = 3) %>%
  pull(tissue)

for (tissue_name in top_tissues) {
  tissue_comps <- metadata %>%
    filter(tissue == tissue_name) %>%
    pull(comparison_id)
  
  # Get valid indices in the matrix
  tissue_comps <- intersect(tissue_comps, rownames(spearman_matrix))
  
  if (length(tissue_comps) >= 5) {
    # Subset matrices
    spearman_tissue <- spearman_matrix[tissue_comps, tissue_comps]
    
    # Create tissue-specific annotation
    tissue_ann <- annotation_df[tissue_comps, c("species", "dose_category", "duration_category"), drop = FALSE]
    
    # Create heatmap
    pdf(file.path(PATHS$PLOTS, sprintf("spearman_%s_heatmap.pdf", 
                                       gsub(" ", "_", tissue_name))), 
        width = 10, height = 9)
    
    pheatmap(spearman_tissue,
             main = sprintf("Spearman Correlation - %s Tissue", tissue_name),
             color = rev(colorRampPalette(brewer.pal(11, "RdBu"))(100)),
             breaks = seq(-1, 1, length.out = 101),
             annotation_row = tissue_ann,
             annotation_col = tissue_ann,
             annotation_colors = ann_colors[c("species", "dose_category", "duration_category")],
             cluster_rows = TRUE,
             cluster_cols = TRUE,
             show_rownames = TRUE,
             show_colnames = FALSE,
             fontsize_row = 8,
             border_color = NA)
    
    dev.off()
    
    cat(sprintf("  Created %s-specific heatmap (%d comparisons)\n", 
                tissue_name, length(tissue_comps)))
  }
}

# =============================================================================
# SUMMARY STATISTICS
# =============================================================================

cat("\n=== HEATMAP SUMMARY ===\n")
cat(sprintf("Total comparisons plotted: %d\n", nrow(spearman_matrix)))
cat(sprintf("Filtered out: %d comparisons (<%d sig genes)\n", 
            nrow(de_summary) - nrow(spearman_matrix), MIN_SIG_GENES))

# Metadata distribution
cat("\nMetadata distribution:\n")
cat("Species:\n")
print(table(metadata$species))
cat("\nTissues:\n")
print(sort(table(metadata$tissue), decreasing = TRUE))
cat("\nDose categories:\n")
print(table(metadata$dose_category))
cat("\nDuration categories:\n")
print(table(metadata$duration_category))

# Correlation summaries
cat("\n=== Similarity Metrics Summary ===\n")
cat(sprintf("Spearman: median = %.3f, range = [%.3f, %.3f]\n",
            median(spearman_vals), min(spearman_vals), max(spearman_vals)))
cat(sprintf("Jaccard (all): median = %.3f, range = [%.3f, %.3f]\n",
            median(jaccard_vals), min(jaccard_vals), max(jaccard_vals)))
cat(sprintf("Jaccard (dir): median = %.3f, range = [%.3f, %.3f]\n",
            median(jaccard_dir_vals), min(jaccard_dir_vals), max(jaccard_dir_vals)))
cat(sprintf("GSEA pathway: median = %.3f, range = [%.3f, %.3f]\n",
            median(gsea_vals), min(gsea_vals), max(gsea_vals)))

cat("\nAll heatmaps saved to:", PATHS$PLOTS, "\n")
cat("\n=== Module 03 Complete ===\n")
