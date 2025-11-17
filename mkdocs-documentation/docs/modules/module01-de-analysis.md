# Module 01: Differential Expression Analysis

## Overview

Module 01 performs differential expression (DE) analysis on all comparisons defined in the master comparison file. It uses the EdgeR package with TMM normalization and handles both human and mouse data from ARCHS4 databases.

## Purpose

- Extract expression data from ARCHS4 h5 files
- Perform quality control and filtering
- Run EdgeR differential expression analysis
- Generate summary statistics and diagnostic plots

## Input Requirements

### Master Comparison File

`DATA/master_comparison_groups.csv` with columns:

| Column | Description | Example |
|--------|-------------|---------|
| comparison_id | Unique identifier | COMP001 |
| species | Species (human/mouse) | human |
| tissue | Tissue type | heart |
| treatment | Treatment condition | doxorubicin |
| control_samples | Comma-separated GSM IDs | GSM1234,GSM1235 |
| treated_samples | Comma-separated GSM IDs | GSM1236,GSM1237 |

### ARCHS4 Data Files

- `DATA/human_gene_v2.latest.h5` - Human expression data
- `DATA/mouse_gene_v2.latest.h5` - Mouse expression data

## Configuration Parameters

```r
# Minimum samples per group (control/treated)
MIN_SAMPLES_PER_GROUP = 2

# Filtering parameters
MIN_CPM = 1          # Minimum counts per million
MIN_SAMPLES = 2      # Minimum samples expressing gene
MAX_ZERO_PROP = 0.8  # Maximum proportion of zeros allowed
```

## Algorithm Details

### 1. Data Extraction

```r
# Extract expression matrix from h5 file
expression_data <- h5read(h5_file, "data/expression")
sample_ids <- h5read(h5_file, "meta/Sample_geo_accession")
gene_symbols <- h5read(h5_file, "meta/genes")
```

### 2. Quality Control

The module performs several QC steps:

- **Sample verification**: Ensures all requested samples exist
- **Group size check**: Minimum 2 samples per condition
- **Gene filtering**: Removes lowly expressed genes

### 3. EdgeR Analysis Pipeline

```mermaid
graph LR
    A[Raw Counts] --> B[Filter Genes]
    B --> C[Create DGEList]
    C --> D[TMM Normalization]
    D --> E[Estimate Dispersion]
    E --> F[Exact Test]
    F --> G[FDR Correction]
    G --> H[Results Table]
```

### 4. Statistical Testing

- **Method**: Exact test for two-group comparison
- **Normalization**: TMM (Trimmed Mean of M-values)
- **Dispersion**: Common and tagwise dispersion estimation
- **Multiple testing**: Benjamini-Hochberg FDR correction

## Output Files

### Primary Output

`RESULTS/all_de_results.rds` - R list object containing:

```r
de_results$COMP001 <- list(
  comparison_id = "COMP001",
  species = "human",
  tissue = "heart",
  treatment = "doxorubicin",
  n_control = 3,
  n_treated = 3,
  results = data.frame(
    gene_symbol,
    logFC,
    logCPM,
    PValue,
    FDR
  ),
  metadata = list(...)
)
```

### Secondary Outputs

1. **Combined Results Table**: `RESULTS/all_de_results_combined.csv`
   - All DE results in single table format
   - Columns: comparison_id, gene_symbol, logFC, PValue, FDR

2. **Summary Statistics**: `RESULTS/comparison_summary.csv`
   - Overview of each comparison
   - Number of significant genes (FDR < 0.05)
   - Direction of regulation statistics

## Code Examples

### Running the Module

```r
# Source and run
source("MODULES/MODULE_01_Differential_Expression_Analysis.r")

# Or run directly
Rscript MODULES/MODULE_01_Differential_Expression_Analysis.r
```

### Accessing Results

```r
# Load results
de_results <- readRDS("RESULTS/all_de_results.rds")

# Access specific comparison
comp1_results <- de_results[["COMP001"]]$results

# Get significant genes
sig_genes <- comp1_results %>%
  filter(FDR < 0.05, abs(logFC) > 1) %>%
  pull(gene_symbol)
```

### Custom Analysis

```r
# Extract data for specific comparison
extract_de_data <- function(h5_file, control_samples, treated_samples) {
  # Your custom extraction code
}

# Run EdgeR with custom parameters
run_custom_edger <- function(counts, groups, min_cpm = 0.5) {
  # Your custom EdgeR pipeline
}
```

## Troubleshooting

### Common Issues

!!! warning "Missing Samples"
    **Error**: "Sample GSMxxxx not found in h5 file"
    
    **Solution**: Verify sample IDs match exactly with ARCHS4 database

!!! warning "Low Sample Size"
    **Error**: "Insufficient samples per group"
    
    **Solution**: Ensure at least 2 samples per condition

!!! warning "Memory Issues"
    **Error**: "Cannot allocate vector of size..."
    
    **Solution**: Process comparisons in smaller batches or increase RAM

### Diagnostic Checks

```r
# Check filtering statistics
check_filtering <- function(de_result) {
  n_input <- nrow(de_result$raw_counts)
  n_filtered <- nrow(de_result$results)
  
  cat("Genes input:", n_input, "\n")
  cat("Genes after filtering:", n_filtered, "\n")
  cat("Genes removed:", n_input - n_filtered, "\n")
}

# Verify normalization
plotMDS(de_result$dge_object)
```

## Performance Optimization

### Memory Management

- Process comparisons in batches for large datasets
- Clear memory between iterations: `gc()`
- Use data.table for large result aggregation

### Parallel Processing

```r
# Enable parallel processing
library(parallel)
cl <- makeCluster(4)

# Process comparisons in parallel
de_results <- mclapply(comparison_list, 
                       run_de_analysis, 
                       mc.cores = 4)
```

## Best Practices

1. **Quality Control**: Always check sample clustering before DE analysis
2. **Filtering**: Adjust MIN_CPM based on sequencing depth
3. **Batch Effects**: Consider including batch as covariate if known
4. **Validation**: Verify key findings with independent datasets

## References

- Robinson MD, McCarthy DJ, Smyth GK (2010). "edgeR: a Bioconductor package for differential expression analysis of digital gene expression data." Bioinformatics, 26(1), 139-140.
- Lachmann A, et al. (2018). "Massive mining of publicly available RNA-seq data from human and mouse." Nature Communications, 9(1), 1366.
