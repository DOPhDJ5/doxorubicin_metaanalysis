# Getting Started

## Prerequisites

Before running the pipeline, ensure you have the following installed:

### System Requirements

- **R** (>= 4.0.0)
- **RStudio** (optional but recommended)
- **Git** for version control
- At least **16GB RAM** (32GB recommended for large datasets)
- **10GB free disk space** for ARCHS4 h5 files

### Required R Packages

```r
# Core packages
install.packages(c(
  "tidyverse",
  "edgeR",
  "rhdf5",
  "fgsea",
  "msigdbr"
))

# Additional visualization packages
install.packages(c(
  "pheatmap",
  "RColorBrewer",
  "viridis",
  "ggplot2",
  "plotly"
))

# BioConductor packages
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("edgeR", "rhdf5", "fgsea"))
```

## Installation

### 1. Clone the Repository

```bash
git clone https://github.com/your-username/doxorubicin-pipeline
cd doxorubicin-pipeline
```

### 2. Download ARCHS4 Data Files

The pipeline requires ARCHS4 h5 files for expression data. Download from [ARCHS4 Download Page](https://maayanlab.cloud/archs4/download.html):

```bash
# Create data directory
mkdir -p DATA

# Download human and mouse gene expression files
wget https://s3.amazonaws.com/mssm-seq-matrix/human_gene_v2.3.h5 -O DATA/human_gene_v2.latest.h5
wget https://s3.amazonaws.com/mssm-seq-matrix/mouse_gene_v2.3.h5 -O DATA/mouse_gene_v2.latest.h5
```

!!! warning "Large Files"
    These files are several GB each. Ensure you have sufficient disk space and a stable internet connection.

### 3. Prepare Input Data

Create your master comparison file (`DATA/master_comparison_groups.csv`) with the following structure:

```csv
comparison_id,species,tissue,treatment,control_samples,treated_samples
COMP001,human,heart,doxorubicin,"GSM1234,GSM1235","GSM1236,GSM1237"
COMP002,mouse,liver,doxorubicin,"GSM2234,GSM2235","GSM2236,GSM2237"
```

## Project Structure

```
doxorubicin-pipeline/
├── DATA/
│   ├── master_comparison_groups.csv     # Input comparison definitions
│   ├── human_gene_v2.latest.h5         # ARCHS4 human data
│   ├── mouse_gene_v2.latest.h5         # ARCHS4 mouse data
│   ├── tables/                          # Output tables
│   └── plots/                           # Output visualizations
├── RESULTS/
│   ├── all_de_results.rds              # Module 01 output
│   ├── spearman_results.rds            # Module 02a output
│   ├── jaccard_results.rds             # Module 02b output
│   └── gsea_results.rds                # Module 02c output
├── MODULES/
│   ├── MODULE_01_Differential_Expression_Analysis.r
│   ├── MODULE_02a_Spearman_Correlation_Analysis.r
│   ├── MODULE_02b_Jaccard_Similarity_Analysis.r
│   └── MODULE_02c_GSEA_Hallmark_Pathway_Analysis.r
└── docs/                                # Documentation
```

## Running the Pipeline

### Sequential Execution

Run each module in order:

```bash
# Module 01: Differential Expression Analysis
Rscript MODULES/MODULE_01_Differential_Expression_Analysis.r

# Module 02a: Spearman Correlation
Rscript MODULES/MODULE_02a_Spearman_Correlation_Analysis.r

# Module 02b: Jaccard Similarity
Rscript MODULES/MODULE_02b_Jaccard_Similarity_Analysis.r

# Module 02c: GSEA Analysis
Rscript MODULES/MODULE_02c_GSEA_Hallmark_Pathway_Analysis.r
```

### Using the Master Script

For convenience, use the provided pipeline runner:

```r
# run_pipeline.R
source("MODULES/MODULE_01_Differential_Expression_Analysis.r")
source("MODULES/MODULE_02a_Spearman_Correlation_Analysis.r")
source("MODULES/MODULE_02b_Jaccard_Similarity_Analysis.r")
source("MODULES/MODULE_02c_GSEA_Hallmark_Pathway_Analysis.r")
```

## Configuration

### Adjusting Parameters

Each module has a configuration section at the top. Key parameters to adjust:

```r
# Module 01 Parameters
PARAMS <- list(
  MIN_SAMPLES_PER_GROUP = 2,    # Minimum samples per condition
  MIN_CPM = 1,                   # Minimum counts per million
  MIN_SAMPLES = 2,               # Minimum samples for gene filtering
  MAX_ZERO_PROP = 0.8           # Maximum proportion of zeros
)

# Module 02 Parameters
FDR_THRESHOLD <- 0.05          # Significance threshold for all modules
```

### Path Configuration

Update paths in each module to match your directory structure:

```r
PROJECT_DIR <- "~/Desktop/path/to/your/project"
```

## Verification

After running Module 01, verify the output:

```r
# Load and inspect results
de_results <- readRDS("RESULTS/all_de_results.rds")
length(de_results)  # Should match number of comparisons
names(de_results)   # Should show comparison IDs

# Check summary statistics
summary_df <- read_csv("RESULTS/comparison_summary.csv")
View(summary_df)
```

## Next Steps

- Review [Module Documentation](modules/module01-de-analysis.md) for detailed parameter explanations
- Check [Output Files](documentation/output-files.md) for result interpretation
- See [Troubleshooting](documentation/troubleshooting.md) for common issues

## Getting Help

If you encounter issues:

1. Check the [Troubleshooting Guide](documentation/troubleshooting.md)
2. Review error logs in `RESULTS/error_log.txt`
3. Contact the team or open an issue on GitHub
