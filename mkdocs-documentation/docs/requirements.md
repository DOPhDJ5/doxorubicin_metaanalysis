# Requirements

## System Requirements

### Hardware

| Component | Minimum | Recommended | Notes |
|-----------|---------|-------------|-------|
| RAM | 8 GB | 16-32 GB | More needed for large datasets |
| Storage | 20 GB | 50 GB | ARCHS4 files are ~5GB each |
| CPU | 4 cores | 8+ cores | For parallel processing |
| OS | Windows 10, macOS 10.14, Ubuntu 18.04 | Latest versions | 64-bit required |

### Software

| Software | Version | Required | Installation |
|----------|---------|----------|--------------|
| R | ≥ 4.0.0 | Yes | [Download R](https://www.r-project.org/) |
| RStudio | ≥ 2022.02 | No (but recommended) | [Download RStudio](https://www.rstudio.com/) |
| Python | ≥ 3.8 | For documentation only | [Download Python](https://www.python.org/) |
| Git | ≥ 2.0 | For version control | [Download Git](https://git-scm.com/) |

## R Package Dependencies

### Core Analysis Packages

```r
# Install from CRAN
install.packages(c(
  "tidyverse",     # Data manipulation and visualization
  "data.table",    # High-performance data operations
  "foreach",       # Parallel computing support
  "doParallel"     # Parallel backend
))

# Install from BioConductor
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c(
  "edgeR",         # Differential expression analysis
  "limma",         # Linear models for microarray/RNA-seq
  "rhdf5",         # HDF5 file interface for ARCHS4
  "fgsea",         # Fast gene set enrichment analysis
  "clusterProfiler" # Functional enrichment analysis
))
```

### Visualization Packages

```r
install.packages(c(
  "ggplot2",       # Grammar of graphics plotting
  "pheatmap",      # Pretty heatmaps
  "ComplexHeatmap", # Advanced heatmap features
  "RColorBrewer",  # Color palettes
  "viridis",       # Colorblind-friendly palettes
  "plotly",        # Interactive visualizations
  "networkD3",     # Network visualizations
  "circlize"       # Circular visualizations
))
```

### Data Source Packages

```r
BiocManager::install(c(
  "msigdbr",       # MSigDB gene sets
  "org.Hs.eg.db",  # Human gene annotations
  "org.Mm.eg.db",  # Mouse gene annotations
  "biomaRt"        # BioMart database access
))
```

### Statistical Packages

```r
install.packages(c(
  "metafor",       # Meta-analysis methods
  "robustrank",    # Robust rank aggregation
  "qvalue",        # Q-value estimation for FDR
  "corrplot",      # Correlation visualization
  "dendextend"     # Dendrogram manipulation
))
```

## Data Requirements

### ARCHS4 Database Files

Download the latest versions from [ARCHS4](https://maayanlab.cloud/archs4/download.html):

| File | Size | Description | Download Command |
|------|------|-------------|------------------|
| human_gene_v2.3.h5 | ~30 GB | Human gene expression | `wget https://s3.amazonaws.com/mssm-seq-matrix/human_gene_v2.3.h5` |
| mouse_gene_v2.3.h5 | ~25 GB | Mouse gene expression | `wget https://s3.amazonaws.com/mssm-seq-matrix/mouse_gene_v2.3.h5` |

### Input File Format

#### Master Comparison File (CSV)

Required columns:
- `comparison_id`: Unique identifier (e.g., COMP001)
- `species`: "human" or "mouse"
- `tissue`: Tissue type (e.g., heart, liver)
- `treatment`: Treatment condition (e.g., doxorubicin)
- `control_samples`: Comma-separated GSM IDs
- `treated_samples`: Comma-separated GSM IDs

Example:
```csv
comparison_id,species,tissue,treatment,control_samples,treated_samples
COMP001,human,heart,doxorubicin_1uM,"GSM123,GSM124","GSM125,GSM126"
COMP002,mouse,liver,doxorubicin_5uM,"GSM223,GSM224,GSM225","GSM226,GSM227,GSM228"
```

## Documentation Requirements

### For Building Documentation

```bash
pip install mkdocs==1.5.3
pip install mkdocs-material==9.4.14
pip install pymdown-extensions==10.5
pip install mkdocs-mermaid2-plugin==1.1.1
```

## Version Compatibility Matrix

| Pipeline Version | R Version | edgeR Version | rhdf5 Version |
|-----------------|-----------|---------------|---------------|
| 1.0.x | 4.0-4.2 | 3.34+ | 2.36+ |
| 1.1.x | 4.2-4.3 | 3.38+ | 2.40+ |
| 2.0.x | 4.3+ | 3.42+ | 2.44+ |

## Checking Your Installation

### R Package Verification Script

```r
# check_requirements.R
check_requirements <- function() {
  required_packages <- c(
    "tidyverse", "edgeR", "rhdf5", "fgsea", 
    "msigdbr", "pheatmap", "metafor"
  )
  
  missing_packages <- c()
  
  for (pkg in required_packages) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      missing_packages <- c(missing_packages, pkg)
    }
  }
  
  if (length(missing_packages) > 0) {
    cat("❌ Missing packages:\n")
    cat(paste("  -", missing_packages), sep = "\n")
    cat("\nInstall with:\n")
    cat("install.packages(c('", paste(missing_packages, collapse = "','"), "'))\n", sep = "")
    return(FALSE)
  } else {
    cat("✓ All required packages installed\n")
    
    # Check versions
    cat("\nPackage versions:\n")
    for (pkg in required_packages) {
      version <- packageVersion(pkg)
      cat(sprintf("  %s: %s\n", pkg, version))
    }
    return(TRUE)
  }
}

# Run check
check_requirements()
```

### System Information

```r
# Print system info
sessionInfo()

# Check memory
cat("Available memory:", memory.limit(), "MB\n")

# Check CPU cores
cat("CPU cores available:", parallel::detectCores(), "\n")
```

## Troubleshooting Installation

### Common Issues

#### BioConductor Installation Fails

```r
# Try alternative mirror
options(BioC_mirror = "https://cloud.r-project.org")
BiocManager::install("package_name")
```

#### rhdf5 Installation Issues

```bash
# Install system dependencies first (Ubuntu/Debian)
sudo apt-get install libhdf5-dev

# macOS
brew install hdf5
```

#### Memory Errors During Package Installation

```r
# Increase memory limit (Windows)
memory.limit(size = 16000)

# Install packages one at a time
for (pkg in required_packages) {
  install.packages(pkg)
  gc()  # Garbage collection
}
```

## Performance Optimization

### Parallel Processing Setup

```r
# Detect and use all available cores
library(doParallel)
n_cores <- detectCores() - 1  # Leave one core free
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# Remember to stop cluster when done
stopCluster(cl)
```

### Memory Management

```r
# Clear memory between analyses
gc()

# Process in chunks for large datasets
chunk_size <- 10  # Process 10 comparisons at a time
```

## Docker Alternative

For consistent environments, use our Docker image:

```dockerfile
FROM rocker/verse:4.3.1

RUN install2.r --error \
    tidyverse \
    edgeR \
    rhdf5 \
    fgsea \
    msigdbr \
    pheatmap \
    metafor

WORKDIR /analysis
```

Build and run:
```bash
docker build -t doxorubicin-pipeline .
docker run -v $(pwd):/analysis doxorubicin-pipeline
```

## Support

For package-specific issues:
- R packages: https://www.bioconductor.org/help/
- ARCHS4 data: https://maayanlab.cloud/archs4/help.html
- Pipeline issues: Open a GitHub issue
