# Doxorubicin Cardiotoxicity Meta-Analysis Pipeline

A reproducible workflow for meta-analysis of doxorubicin-induced cardiotoxicity using transcriptomic data from ARCHS4.

## Overview

This pipeline performs:
- Differential expression analysis across multiple studies
- Meta-regression with tissue moderators
- Cross-species comparison (human vs mouse)
- Pathway enrichment and similarity analysis

## Repository Structure
```
doxorubicin_metaanalysis/
├── config.R              # Pipeline configuration
├── run_all.R             # Master execution script
├── scripts/              # Analysis modules
│   ├── 01_differential_expression.R
│   ├── 02_metareg_enrichment.R
│   ├── 02a_spearman_correlation.R
│   ├── 02b_leading_edge_jaccard.R
│   ├── 02c_cross_species_spearman.R
│   └── 03_figures_tables.R
├── R/                    # Helper functions
├── data/                 # Input data
├── results/              # Output files
├── tests/                # Unit tests
└── docs/                 # Data flow diagrams
```

## Usage

**Run entire pipeline:**
```bash
Rscript run_all.R
```

**Run from specific module:**
```bash
Rscript run_all.R --from 02
```

**Run single module:**
```bash
Rscript run_all.R --only 01
```

## Requirements

- R >= 4.0
- Required packages: edgeR, limma, metafor, fgsea, tidyverse

## Data Flow

See `docs/` folder for data flow diagrams.

![DFD Part 1](docs/dfd_part1.png)

## Author

Dimitri F. Joseph Michigan State University