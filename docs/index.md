# Doxorubicin Meta-Analysis Pipeline

## Overview

Welcome to the documentation for the **Doxorubicin Cardiotoxicity Meta-Analysis Pipeline**. This comprehensive bioinformatics workflow analyzes differential gene expression across multiple doxorubicin treatment studies to identify core transcriptional signatures and tissue-specific responses.

!!! info "Pipeline Highlights"
    - **77 comparisons** analyzed from public transcriptome databases
    - **Multi-species validation** between human and mouse models
    - **Novel 2-tier approach** combining REML and RRA methods
    - **Automated workflow** for reproducible meta-analysis

## Pipeline Architecture

```mermaid
graph TD
    A[Master Comparison Groups] --> B[Module 01: DE Analysis]
    B --> C[All DE Results]
    C --> D[Module 02a: Spearman Correlation]
    C --> E[Module 02b: Jaccard Similarity]
    C --> F[Module 02c: GSEA Analysis]
    D --> G[Similarity Matrices]
    E --> G
    F --> G
    G --> H[Meta-Analysis Results]
```

## Key Features

### 🧬 Differential Expression Analysis
- EdgeR-based DE analysis with robust filtering
- Automatic batch processing of multiple comparisons
- Quality control metrics and diagnostic plots

### 📊 Similarity Metrics
- **Spearman correlation** of log fold-changes
- **Jaccard similarity** for gene set overlap
- **Pathway-level concordance** via GSEA

### 🔍 Meta-Analysis Integration
- REML (Restricted Maximum Likelihood) for effect size estimation
- RRA (Robust Rank Aggregation) for consensus ranking
- Cross-species validation framework

## Quick Start

```bash
# Clone the repository
git clone https://github.com/your-username/doxorubicin-pipeline
cd doxorubicin-pipeline

# Install R dependencies
Rscript install_dependencies.R

# Run the complete pipeline
Rscript run_pipeline.R
```

## Project Team

This pipeline was developed in the **Chen Lab** at Michigan State University as part of ongoing research into doxorubicin-induced cardiotoxicity mechanisms.

### Citation

If you use this pipeline in your research, please cite:

> [Citation information will be added upon publication]

## Getting Help

- 📧 Contact: [your-email@msu.edu]
- 🐛 Issues: [GitHub Issues](https://github.com/your-username/doxorubicin-pipeline/issues)
- 💬 Discussions: [GitHub Discussions](https://github.com/your-username/doxorubicin-pipeline/discussions)

## License

This project is licensed under the MIT License - see the LICENSE file for details.
