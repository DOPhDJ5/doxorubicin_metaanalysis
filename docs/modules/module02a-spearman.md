# Module 02a: Spearman Correlation Analysis

## Overview

Module 02a calculates Spearman rank correlations between differential expression profiles across all comparisons, using only significantly differentially expressed genes (FDR < 0.05). This identifies which experimental conditions produce similar transcriptional responses.

## Purpose

- Quantify similarity between DE profiles using rank correlation
- Focus on significant genes to reduce noise
- Generate correlation matrices for clustering analysis
- Produce publication-quality heatmaps

## Algorithm

### Correlation Methodology

```mermaid
graph TD
    A[DE Results] --> B[Filter Significant Genes<br/>FDR < 0.05]
    B --> C[Create LogFC Matrix]
    C --> D[Calculate Spearman Correlation]
    D --> E[Hierarchical Clustering]
    E --> F[Generate Heatmap]
```

### Key Features

- **Rank-based correlation**: Robust to outliers
- **Significance filtering**: Uses only genes with FDR < 0.05
- **Bidirectional analysis**: Considers both up and down-regulation

## Input Requirements

### Primary Input

`RESULTS/all_de_results.rds` from Module 01 containing:
- Differential expression results for all comparisons
- Gene symbols, logFC values, and FDR values

## Configuration

```r
# Significance threshold
FDR_THRESHOLD <- 0.05  

# Visualization parameters
HEATMAP_CONFIG <- list(
  clustering_method = "complete",
  color_palette = "RdBu",
  show_row_dend = TRUE,
  show_col_dend = TRUE
)
```

## Methodology Details

### 1. Data Preparation

```r
# Extract significant genes per comparison
sig_genes_list <- lapply(de_results, function(comp) {
  comp$results %>%
    filter(FDR < FDR_THRESHOLD) %>%
    select(gene_symbol, logFC)
})
```

### 2. Matrix Construction

The module creates a gene × comparison matrix:

|  | COMP001 | COMP002 | COMP003 |
|--|---------|---------|---------|
| GENE1 | 2.5 | NA | -1.2 |
| GENE2 | -1.8 | 0.9 | NA |
| GENE3 | NA | 2.1 | 1.5 |

Where:
- Values are logFC for significant genes
- NA for non-significant or missing genes

### 3. Correlation Calculation

```r
# Spearman correlation with pairwise complete observations
cor_matrix <- cor(logfc_matrix, 
                  method = "spearman", 
                  use = "pairwise.complete.obs")
```

### 4. Statistical Significance

For each correlation coefficient:
- Calculate p-value using correlation test
- Apply multiple testing correction
- Mark significant correlations (p < 0.05)

## Output Files

### Primary Output

`RESULTS/spearman_results.rds` containing:

```r
list(
  correlation_matrix = cor_matrix,       # Correlation coefficients
  p_value_matrix = pval_matrix,         # Significance values
  n_genes_matrix = n_genes,             # Number of genes used
  clustering = hclust_result,           # Clustering object
  metadata = comparison_metadata         # Comparison annotations
)
```

### Tables

1. **Correlation Matrix**: `DATA/tables/spearman/correlation_matrix.csv`
2. **P-value Matrix**: `DATA/tables/spearman/pvalue_matrix.csv`
3. **Gene Overlap Counts**: `DATA/tables/spearman/gene_overlap.csv`

### Visualizations

Located in `DATA/plots/spearman/`:

- `correlation_heatmap.pdf` - Main correlation heatmap
- `correlation_network.html` - Interactive network plot
- `correlation_distribution.pdf` - Distribution of correlation values

## Visualization Examples

### Correlation Heatmap

```r
# Generate heatmap with annotations
pheatmap(cor_matrix,
         clustering_distance_rows = "correlation",
         clustering_distance_cols = "correlation",
         annotation_col = metadata,
         color = colorRampPalette(c("blue", "white", "red"))(100),
         breaks = seq(-1, 1, length.out = 101))
```

### Network Visualization

```r
# Create network from high correlations
library(igraph)
high_cor <- which(abs(cor_matrix) > 0.7, arr.ind = TRUE)
g <- graph_from_edgelist(high_cor)
plot(g, layout = layout_with_fr(g))
```

## Interpretation Guide

### Correlation Ranges

| Correlation | Interpretation |
|------------|----------------|
| 0.7 to 1.0 | Strong positive correlation |
| 0.4 to 0.7 | Moderate positive correlation |
| -0.4 to 0.4 | Weak or no correlation |
| -0.7 to -0.4 | Moderate negative correlation |
| -1.0 to -0.7 | Strong negative correlation |

### Biological Significance

- **High positive correlation**: Similar treatment effects
- **High negative correlation**: Opposite treatment effects
- **Clustering patterns**: Groups of similar experimental conditions

## Advanced Usage

### Custom Correlation Analysis

```r
# Use all genes (not just significant)
calculate_correlation_all_genes <- function(de_results) {
  # Extract all logFC values
  all_logfc <- extract_all_logfc(de_results)
  
  # Calculate correlation
  cor(all_logfc, method = "spearman", 
      use = "pairwise.complete.obs")
}
```

### Subset Analysis

```r
# Correlate only specific tissues
tissue_subset <- de_results[metadata$tissue == "heart"]
cor_tissue <- calculate_correlation(tissue_subset)
```

### Time-course Analysis

```r
# Order comparisons by time point
time_ordered <- de_results[order(metadata$time_point)]
cor_temporal <- calculate_correlation(time_ordered)
```

## Quality Control

### Diagnostic Plots

```r
# Check gene overlap between comparisons
plot_gene_overlap <- function(cor_results) {
  n_genes <- cor_results$n_genes_matrix
  hist(n_genes[upper.tri(n_genes)],
       main = "Distribution of Shared Genes",
       xlab = "Number of genes")
}

# Correlation vs number of shared genes
plot_cor_vs_ngenes <- function(cor_results) {
  plot(cor_results$n_genes_matrix,
       cor_results$correlation_matrix,
       xlab = "Number of shared genes",
       ylab = "Spearman correlation")
}
```

### Validation Checks

1. **Minimum gene overlap**: At least 50 genes for reliable correlation
2. **Outlier detection**: Identify comparisons with unusual patterns
3. **Batch effects**: Check for systematic correlations by batch

## Troubleshooting

!!! warning "Low Gene Overlap"
    **Issue**: Few significant genes shared between comparisons
    
    **Solutions**:
    - Reduce FDR threshold (e.g., 0.1 instead of 0.05)
    - Use rank-based approach without significance filtering
    - Consider pathway-level analysis (Module 02c)

!!! warning "NA Correlations"
    **Issue**: Missing correlation values in matrix
    
    **Solutions**:
    - Check for comparisons with no significant genes
    - Verify sample size adequacy in Module 01
    - Use imputation for missing values

## Performance Considerations

- Matrix operations scale O(n²) with number of comparisons
- Memory usage: ~8 bytes × n_genes × n_comparisons
- For >100 comparisons, consider chunked processing

## References

- Spearman C (1904). "The proof and measurement of association between two things." American Journal of Psychology, 15(1), 72-101.
- Langfelder P, Horvath S (2008). "WGCNA: an R package for weighted correlation network analysis." BMC Bioinformatics, 9, 559.
