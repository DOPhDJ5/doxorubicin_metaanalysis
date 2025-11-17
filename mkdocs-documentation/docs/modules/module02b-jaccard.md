# Module 02b: Jaccard Similarity Analysis

## Overview

Module 02b calculates Jaccard similarity indices between differential expression comparisons based on the overlap of significantly differentially expressed genes. This provides a set-based similarity metric that complements the correlation-based approach of Module 02a.

## Purpose

- Measure gene set overlap between DE comparisons
- Identify comparisons with similar affected gene sets
- Generate similarity matrices for clustering
- Create intuitive visualizations of gene sharing patterns

## Algorithm

### Jaccard Index Calculation

```mermaid
graph LR
    A[DE Results] --> B[Extract Significant Genes<br/>FDR < 0.05]
    B --> C[Create Gene Sets]
    C --> D[Calculate Intersection]
    C --> E[Calculate Union]
    D --> F[Jaccard Index = |A∩B| / |A∪B|]
    E --> F
    F --> G[Similarity Matrix]
```

### Mathematical Definition

For two sets A and B:
```
J(A,B) = |A ∩ B| / |A ∪ B|
```

Where:
- |A ∩ B| = number of genes in both sets
- |A ∪ B| = total unique genes across both sets
- J(A,B) ∈ [0,1], where 1 = identical sets

## Input Requirements

### Primary Input

`RESULTS/all_de_results.rds` from Module 01 containing:
- Gene symbols with FDR values
- Direction of regulation (up/down)

## Configuration

```r
# Significance threshold
FDR_THRESHOLD <- 0.05

# Analysis options
ANALYSIS_MODE <- "combined"  # "combined", "up_only", "down_only", "directional"

# Minimum gene set size
MIN_GENES <- 10

# Clustering parameters
CLUSTERING <- list(
  method = "complete",
  k = 5  # Number of clusters
)
```

## Methodology Details

### 1. Gene Set Extraction

```r
# Extract significant gene sets
get_sig_genes <- function(de_result, fdr_threshold = 0.05) {
  de_result$results %>%
    filter(FDR < fdr_threshold) %>%
    pull(gene_symbol)
}

# Directional extraction
get_directional_genes <- function(de_result, direction = "up") {
  de_result$results %>%
    filter(FDR < 0.05) %>%
    filter(if(direction == "up") logFC > 0 else logFC < 0) %>%
    pull(gene_symbol)
}
```

### 2. Jaccard Matrix Construction

```r
# Calculate pairwise Jaccard indices
calculate_jaccard <- function(gene_sets) {
  n <- length(gene_sets)
  jaccard_matrix <- matrix(0, n, n)
  
  for(i in 1:n) {
    for(j in i:n) {
      if(i == j) {
        jaccard_matrix[i,j] <- 1
      } else {
        intersection <- length(intersect(gene_sets[[i]], gene_sets[[j]]))
        union <- length(union(gene_sets[[i]], gene_sets[[j]]))
        jaccard_matrix[i,j] <- jaccard_matrix[j,i] <- 
          ifelse(union > 0, intersection/union, 0)
      }
    }
  }
  
  return(jaccard_matrix)
}
```

### 3. Directional Analysis

The module supports four modes:

| Mode | Description | Use Case |
|------|-------------|----------|
| combined | All significant genes | Overall similarity |
| up_only | Only upregulated genes | Activation patterns |
| down_only | Only downregulated genes | Suppression patterns |
| directional | Separate up/down analysis | Complete characterization |

### 4. Statistical Significance

```r
# Hypergeometric test for overlap significance
test_overlap <- function(set1, set2, universe_size) {
  overlap <- length(intersect(set1, set2))
  size1 <- length(set1)
  size2 <- length(set2)
  
  # Hypergeometric p-value
  phyper(overlap - 1, size1, universe_size - size1, 
         size2, lower.tail = FALSE)
}
```

## Output Files

### Primary Output

`RESULTS/jaccard_results.rds` containing:

```r
list(
  jaccard_matrix = jaccard_mat,           # Similarity values
  gene_sets = sig_gene_sets,              # Gene sets used
  overlap_matrix = overlap_mat,           # Raw overlap counts
  union_matrix = union_mat,               # Union sizes
  clustering = hclust_result,             # Hierarchical clustering
  p_values = pval_matrix                  # Overlap significance
)
```

### Tables

Located in `DATA/tables/jaccard/`:

1. **Jaccard Matrix**: `jaccard_matrix.csv`
2. **Overlap Counts**: `overlap_counts.csv`
3. **Top Pairs**: `top_similar_pairs.csv`
4. **Cluster Assignments**: `cluster_assignments.csv`

### Visualizations

Located in `DATA/plots/jaccard/`:

- `jaccard_heatmap.pdf` - Similarity heatmap with clustering
- `upset_plot.pdf` - UpSet plot showing overlaps
- `network_graph.html` - Interactive network visualization
- `cluster_dendrogram.pdf` - Hierarchical clustering tree

## Visualization Examples

### Heatmap with Annotations

```r
# Create annotated heatmap
library(pheatmap)
pheatmap(jaccard_matrix,
         clustering_method = "complete",
         annotation_col = metadata,
         color = colorRampPalette(c("white", "red"))(50),
         breaks = seq(0, 1, length.out = 51),
         display_numbers = TRUE,
         number_format = "%.2f")
```

### UpSet Plot

```r
# Visualize set intersections
library(UpSetR)
upset(fromList(gene_sets),
      order.by = "freq",
      nsets = 20,
      nintersects = 40)
```

### Network Visualization

```r
# Create similarity network
library(igraph)
# Keep edges with Jaccard > 0.3
edges <- which(jaccard_matrix > 0.3, arr.ind = TRUE)
g <- graph_from_edgelist(edges)
E(g)$weight <- jaccard_matrix[edges]
plot(g, edge.width = E(g)$weight * 5)
```

## Interpretation Guide

### Jaccard Index Ranges

| Jaccard Index | Interpretation | Biological Meaning |
|--------------|----------------|-------------------|
| 0.8 - 1.0 | Very high similarity | Nearly identical response |
| 0.5 - 0.8 | High similarity | Strong overlap, similar mechanisms |
| 0.3 - 0.5 | Moderate similarity | Partial overlap, related pathways |
| 0.1 - 0.3 | Low similarity | Minor overlap, different responses |
| 0 - 0.1 | Very low similarity | Distinct mechanisms |

### Biological Insights

- **High Jaccard + High Spearman**: Consistent response pattern
- **High Jaccard + Low Spearman**: Same genes, different magnitudes
- **Low Jaccard + High Spearman**: Different genes, similar patterns
- **Tissue clusters**: Similar tissue responses group together

## Advanced Usage

### Multi-level Analysis

```r
# Analyze at different stringency levels
fdr_levels <- c(0.01, 0.05, 0.1)
jaccard_by_fdr <- lapply(fdr_levels, function(fdr) {
  gene_sets <- extract_gene_sets(de_results, fdr)
  calculate_jaccard(gene_sets)
})
```

### Gene Set Size Normalization

```r
# Normalize by expected overlap
normalize_jaccard <- function(jaccard, set_sizes, total_genes) {
  expected <- outer(set_sizes, set_sizes) / total_genes
  (jaccard - expected) / (1 - expected)
}
```

### Bootstrap Confidence Intervals

```r
# Bootstrap Jaccard indices
bootstrap_jaccard <- function(genes1, genes2, n_boot = 1000) {
  boot_indices <- numeric(n_boot)
  
  for(i in 1:n_boot) {
    # Resample genes
    g1_boot <- sample(genes1, replace = TRUE)
    g2_boot <- sample(genes2, replace = TRUE)
    
    # Calculate Jaccard
    boot_indices[i] <- length(intersect(g1_boot, g2_boot)) / 
                       length(union(g1_boot, g2_boot))
  }
  
  # Return CI
  quantile(boot_indices, c(0.025, 0.975))
}
```

## Quality Control

### Diagnostic Checks

```r
# Check gene set sizes
plot_set_sizes <- function(jaccard_results) {
  sizes <- sapply(jaccard_results$gene_sets, length)
  
  ggplot(data.frame(size = sizes), aes(x = size)) +
    geom_histogram(bins = 30) +
    geom_vline(xintercept = 10, color = "red", linetype = "dashed") +
    labs(title = "Distribution of Gene Set Sizes",
         x = "Number of Significant Genes",
         y = "Number of Comparisons")
}

# Identify outlier comparisons
identify_outliers <- function(jaccard_matrix) {
  avg_similarity <- rowMeans(jaccard_matrix, na.rm = TRUE)
  outliers <- which(avg_similarity < quantile(avg_similarity, 0.1))
  names(outliers)
}
```

### Validation

1. **Minimum overlap**: Check for comparisons with very few overlapping genes
2. **Clustering stability**: Use bootstrap to assess cluster robustness
3. **Biological validation**: Verify similar treatments cluster together

## Troubleshooting

!!! warning "Empty Gene Sets"
    **Issue**: Some comparisons have no significant genes
    
    **Solutions**:
    - Adjust FDR threshold (e.g., use 0.1)
    - Remove comparisons with < MIN_GENES
    - Check Module 01 filtering parameters

!!! warning "Memory Issues with Large Matrices"
    **Issue**: Out of memory with many comparisons
    
    **Solutions**:
    - Use sparse matrix representation
    - Calculate in blocks
    - Reduce to representative comparisons

## Performance Optimization

### Parallel Computation

```r
library(parallel)
# Parallelize Jaccard calculation
cl <- makeCluster(4)
jaccard_parallel <- parLapply(cl, 1:n_comparisons, 
                              calculate_jaccard_row)
stopCluster(cl)
```

### Sparse Matrix for Large Sets

```r
library(Matrix)
# Use sparse matrix for large, sparse overlaps
sparse_jaccard <- sparseMatrix(i = edges[,1], 
                               j = edges[,2], 
                               x = similarities)
```

## Integration with Other Modules

- **Module 02a**: Combine with Spearman for comprehensive similarity
- **Module 02c**: Compare gene-level vs pathway-level similarity
- **Downstream**: Use for meta-analysis stratification

## References

- Jaccard P (1912). "The distribution of the flora in the alpine zone." New Phytologist, 11(2), 37-50.
- Lex A, et al. (2014). "UpSet: Visualization of Intersecting Sets." IEEE Transactions on Visualization and Computer Graphics, 20(12), 1983-1992.
