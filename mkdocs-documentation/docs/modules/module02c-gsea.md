# Module 02c: GSEA Hallmark Pathway Analysis

## Overview

Module 02c performs Gene Set Enrichment Analysis (GSEA) using MSigDB Hallmark gene sets to identify enriched biological pathways and processes. It calculates pathway-level similarity between comparisons and provides a functional interpretation of the differential expression patterns.

## Purpose

- Identify enriched pathways using GSEA methodology
- Calculate Normalized Enrichment Scores (NES) for each pathway
- Generate pathway similarity matrices between comparisons
- Provide biological context for expression changes
- Create pathway-focused visualizations

## Algorithm

### GSEA Workflow

```mermaid
graph TD
    A[Ranked Gene List] --> B[Hallmark Gene Sets]
    B --> C[Calculate Enrichment Score]
    C --> D[Permutation Testing]
    D --> E[Normalize ES → NES]
    E --> F[Calculate FDR]
    F --> G[Pathway Matrix]
    G --> H[Similarity Analysis]
```

## Input Requirements

### Primary Input

`RESULTS/all_de_results.rds` from Module 01 containing:
- Gene symbols with logFC values
- P-values for ranking

### Gene Set Database

Hallmark gene sets from MSigDB:
- 50 gene sets representing well-defined biological states
- Curated from multiple sources
- Reduced redundancy

## Configuration

```r
# GSEA Parameters
GSEA_PARAMS <- list(
  minSize = 15,        # Minimum gene set size
  maxSize = 500,       # Maximum gene set size
  nperm = 10000,       # Number of permutations
  nproc = 4,           # Parallel processes
  scoreType = "std",   # Enrichment score type
  eps = 1e-10         # Boundary for p-values
)

# Significance thresholds
FDR_THRESHOLD <- 0.25  # Standard GSEA threshold
NES_THRESHOLD <- 1.5   # Minimum |NES| for significance

# Visualization
PLOT_TOP_N <- 20      # Top pathways to plot
```

## Methodology Details

### 1. Gene Ranking

```r
# Create ranked gene list
create_ranked_list <- function(de_result) {
  # Calculate ranking metric
  ranking <- de_result$results %>%
    mutate(rank_metric = -log10(PValue) * sign(logFC)) %>%
    arrange(desc(rank_metric))
  
  # Create named vector
  ranks <- ranking$rank_metric
  names(ranks) <- ranking$gene_symbol
  
  return(ranks)
}
```

### 2. Load Hallmark Gene Sets

```r
library(msigdbr)
# Get hallmark gene sets
hallmark_sets <- msigdbr(species = "Homo sapiens", 
                         category = "H") %>%
  split(.$gene_symbol, .$gs_name)

# For mouse data, convert symbols
mouse_hallmark <- msigdbr(species = "Mus musculus", 
                          category = "H")
```

### 3. Run GSEA

```r
library(fgsea)
# Perform GSEA
run_gsea <- function(ranked_genes, gene_sets, params) {
  fgsea(pathways = gene_sets,
        stats = ranked_genes,
        minSize = params$minSize,
        maxSize = params$maxSize,
        nperm = params$nperm,
        nproc = params$nproc,
        scoreType = params$scoreType)
}
```

### 4. NES Matrix Construction

```r
# Build NES matrix (pathways × comparisons)
build_nes_matrix <- function(gsea_results_list) {
  # Get all pathways
  all_pathways <- unique(unlist(lapply(gsea_results_list, 
                                       function(x) x$pathway)))
  
  # Initialize matrix
  nes_matrix <- matrix(0, 
                       nrow = length(all_pathways),
                       ncol = length(gsea_results_list))
  
  # Fill matrix
  for(i in seq_along(gsea_results_list)) {
    result <- gsea_results_list[[i]]
    idx <- match(result$pathway, all_pathways)
    nes_matrix[idx, i] <- result$NES
  }
  
  rownames(nes_matrix) <- all_pathways
  colnames(nes_matrix) <- names(gsea_results_list)
  
  return(nes_matrix)
}
```

### 5. Pathway Similarity

```r
# Calculate pathway-based similarity
pathway_similarity <- function(nes_matrix) {
  # Correlation of NES profiles
  cor(nes_matrix, method = "pearson", 
      use = "pairwise.complete.obs")
}
```

## Output Files

### Primary Output

`RESULTS/gsea_results.rds` containing:

```r
list(
  gsea_results = gsea_list,        # GSEA results per comparison
  nes_matrix = nes_mat,            # Pathway × Comparison NES values
  fdr_matrix = fdr_mat,            # FDR values
  pathway_similarity = path_sim,   # Comparison similarity based on pathways
  leading_edge = le_genes,         # Leading edge genes per pathway
  summary_stats = summary          # Summary statistics
)
```

### Tables

Located in `DATA/tables/gsea/`:

1. **NES Matrix**: `nes_matrix.csv`
2. **Significant Pathways**: `significant_pathways.csv`
3. **Pathway Rankings**: `pathway_rankings.csv`
4. **Leading Edge Genes**: `leading_edge_genes.csv`

### Visualizations

Located in `DATA/plots/gsea/`:

- `nes_heatmap.pdf` - NES values across all comparisons
- `pathway_barplot.pdf` - Top enriched pathways
- `enrichment_plots/` - Individual GSEA enrichment plots
- `pathway_network.html` - Interactive pathway network
- `bubble_plot.pdf` - NES vs significance bubble plot

## Visualization Examples

### NES Heatmap

```r
# Heatmap of NES values
library(ComplexHeatmap)
Heatmap(nes_matrix,
        name = "NES",
        col = circlize::colorRamp2(c(-3, 0, 3), 
                                   c("blue", "white", "red")),
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_names_gp = gpar(fontsize = 8),
        column_names_gp = gpar(fontsize = 8),
        clustering_distance_rows = "euclidean",
        clustering_distance_columns = "euclidean")
```

### Enrichment Plot

```r
# GSEA enrichment plot
plotEnrichment <- function(pathway_genes, ranked_stats) {
  ggplot() +
    geom_line(aes(x = 1:length(ranked_stats), 
                  y = cumsum(names(ranked_stats) %in% pathway_genes))) +
    theme_minimal() +
    labs(x = "Gene Rank", y = "Enrichment Score")
}
```

### Bubble Plot

```r
# NES vs -log10(FDR) bubble plot
bubble_plot <- function(gsea_result) {
  gsea_result %>%
    mutate(significance = -log10(padj)) %>%
    ggplot(aes(x = NES, y = significance, 
               size = size, color = NES)) +
    geom_point(alpha = 0.7) +
    scale_color_gradient2(low = "blue", mid = "white", 
                          high = "red", midpoint = 0) +
    geom_hline(yintercept = -log10(0.25), 
               linetype = "dashed", color = "gray") +
    geom_vline(xintercept = c(-1.5, 1.5), 
               linetype = "dashed", color = "gray") +
    theme_minimal()
}
```

## Hallmark Gene Sets Overview

| Category | Gene Sets | Examples |
|----------|-----------|----------|
| Development | 8 | EPITHELIAL_MESENCHYMAL_TRANSITION, ANGIOGENESIS |
| DNA Damage | 6 | P53_PATHWAY, DNA_REPAIR, APOPTOSIS |
| Immune | 7 | INFLAMMATORY_RESPONSE, INTERFERON_GAMMA_RESPONSE |
| Metabolic | 15 | GLYCOLYSIS, OXIDATIVE_PHOSPHORYLATION, FATTY_ACID_METABOLISM |
| Proliferation | 7 | E2F_TARGETS, G2M_CHECKPOINT, MYC_TARGETS |
| Signaling | 7 | MTORC1_SIGNALING, PI3K_AKT_MTOR_SIGNALING, NOTCH_SIGNALING |

## Interpretation Guide

### NES Interpretation

| NES Range | Interpretation | Biological Meaning |
|-----------|---------------|-------------------|
| > 2.0 | Strong positive enrichment | Pathway highly upregulated |
| 1.5 to 2.0 | Moderate positive enrichment | Pathway activated |
| -1.5 to 1.5 | No clear enrichment | Pathway not significantly affected |
| -2.0 to -1.5 | Moderate negative enrichment | Pathway suppressed |
| < -2.0 | Strong negative enrichment | Pathway highly downregulated |

### FDR Thresholds

- **FDR < 0.25**: Standard GSEA significance (recommended)
- **FDR < 0.1**: More stringent threshold
- **FDR < 0.05**: Very stringent (may miss true positives)

## Advanced Analysis

### Leading Edge Analysis

```r
# Extract leading edge genes
get_leading_edge <- function(gsea_result, pathway_name) {
  pathway_result <- gsea_result[gsea_result$pathway == pathway_name,]
  leading_edge <- pathway_result$leadingEdge[[1]]
  
  # Get contribution scores
  contribution <- sapply(leading_edge, function(gene) {
    rank <- which(names(ranked_genes) == gene)
    abs(ranked_genes[rank])
  })
  
  data.frame(gene = leading_edge,
             contribution = contribution) %>%
    arrange(desc(contribution))
}
```

### Cross-comparison Meta-analysis

```r
# Identify consistently enriched pathways
consistent_pathways <- function(nes_matrix, fdr_matrix, 
                               nes_threshold = 1.5, 
                               fdr_threshold = 0.25,
                               min_comparisons = 0.5) {
  # Count significant enrichments
  n_sig <- rowSums((abs(nes_matrix) > nes_threshold) & 
                   (fdr_matrix < fdr_threshold), na.rm = TRUE)
  
  # Filter by minimum comparisons
  min_n <- ncol(nes_matrix) * min_comparisons
  consistent <- names(which(n_sig >= min_n))
  
  # Calculate median NES
  median_nes <- apply(nes_matrix[consistent,], 1, median, na.rm = TRUE)
  
  data.frame(pathway = consistent,
             n_significant = n_sig[consistent],
             median_nes = median_nes) %>%
    arrange(desc(n_significant))
}
```

### Pathway Correlation Network

```r
# Build pathway co-enrichment network
pathway_network <- function(nes_matrix, cor_threshold = 0.7) {
  # Calculate pathway correlations
  pathway_cor <- cor(t(nes_matrix), use = "pairwise.complete.obs")
  
  # Build network
  library(igraph)
  edges <- which(abs(pathway_cor) > cor_threshold & 
                 upper.tri(pathway_cor), arr.ind = TRUE)
  
  g <- graph_from_edgelist(cbind(rownames(pathway_cor)[edges[,1]],
                                 rownames(pathway_cor)[edges[,2]]))
  
  E(g)$weight <- pathway_cor[edges]
  V(g)$size <- rowMeans(abs(nes_matrix), na.rm = TRUE) * 10
  
  return(g)
}
```

## Quality Control

### Diagnostic Checks

```r
# Check GSEA quality metrics
check_gsea_quality <- function(gsea_result) {
  # Distribution of NES
  hist(gsea_result$NES, breaks = 30,
       main = "NES Distribution",
       xlab = "Normalized Enrichment Score")
  
  # P-value distribution
  hist(gsea_result$pval, breaks = 30,
       main = "P-value Distribution",
       xlab = "P-value")
  
  # Size distribution
  plot(gsea_result$size, gsea_result$NES,
       xlab = "Gene Set Size", ylab = "NES",
       main = "NES vs Gene Set Size")
}
```

### Validation

1. **Permutation adequacy**: Ensure nperm ≥ 1000 for reliable p-values
2. **Gene set coverage**: Check % of genes mapped to sets
3. **Biological coherence**: Verify related pathways cluster together

## Troubleshooting

!!! warning "Low Enrichment Scores"
    **Issue**: No pathways reach significance threshold
    
    **Solutions**:
    - Check gene symbol formatting and species
    - Verify sufficient differential expression in data
    - Consider using GO or KEGG gene sets for broader coverage

!!! warning "Species Mismatch"
    **Issue**: Poor enrichment in mouse data using human gene sets
    
    **Solutions**:
    - Use species-specific gene sets from msigdbr
    - Convert gene symbols using biomaRt
    - Use ortholog mappings for cross-species analysis

## Integration with Other Modules

### Combined Similarity Analysis

```r
# Integrate multiple similarity metrics
integrate_similarities <- function(spearman_cor, jaccard_sim, pathway_sim) {
  # Average similarities with weights
  weights <- c(0.3, 0.3, 0.4)  # Adjust based on importance
  
  combined <- (spearman_cor * weights[1] + 
               jaccard_sim * weights[2] + 
               pathway_sim * weights[3])
  
  return(combined)
}
```

## Performance Optimization

### Parallel GSEA

```r
library(parallel)
# Run GSEA in parallel
cl <- makeCluster(4)
clusterEvalQ(cl, library(fgsea))

gsea_results <- parLapply(cl, ranked_gene_lists, 
                          run_gsea, 
                          gene_sets = hallmark_sets)
stopCluster(cl)
```

### Pre-computed Rankings

```r
# Cache ranked lists for reuse
saveRDS(ranked_lists, "ranked_gene_lists.rds")

# Load for different gene set analyses
ranked_lists <- readRDS("ranked_gene_lists.rds")
```

## References

- Subramanian A, et al. (2005). "Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles." PNAS, 102(43), 15545-15550.
- Liberzon A, et al. (2015). "The Molecular Signatures Database (MSigDB) hallmark gene set collection." Cell Systems, 1(6), 417-425.
- Korotkevich G, et al. (2021). "Fast gene set enrichment analysis." bioRxiv.
