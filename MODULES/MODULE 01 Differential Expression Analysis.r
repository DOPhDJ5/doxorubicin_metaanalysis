#!/usr/bin/env Rscript
# =============================================================================
# MODULE 01: Differential Expression Analysis
# =============================================================================
# Purpose: Perform DE analysis on all comparisons in master_comparison_groups.csv
# Input: master_comparison_groups.csv, ARCHS4 h5 files
# Output: all_de_results.rds (list object for downstream modules)
#         all_de_results_combined.csv (combined table)
#         comparison_summary.csv (summary statistics)
# =============================================================================

library(tidyverse)
library(edgeR)
library(rhdf5)

# =============================================================================
# CONFIGURATION
# =============================================================================
setwd("~/Desktop/Michigan State University/Chen Lab/DJ_doxorubicin_metaanalysis")
# Set project root
PROJECT_DIR <- "~/Desktop/Michigan State University/Chen Lab/DJ_doxorubicin_metaanalysis"

# Define paths relative to project root
PATHS <- list(
  # Input files
  COMPARISONS = file.path(PROJECT_DIR, "DATA", "master_comparison_groups.csv"),
  HUMAN_H5 = file.path(PROJECT_DIR, "DATA", "human_gene_v2.latest.h5"),
  MOUSE_H5 = file.path(PROJECT_DIR, "DATA", "mouse_gene_v2.latest.h5"),
  
  # Output directory
  RESULTS = file.path(PROJECT_DIR, "RESULTS")
)

# Analysis parameters
PARAMS <- list(
  MIN_SAMPLES_PER_GROUP = 2,
  MIN_CPM = 1,
  MIN_SAMPLES = 2,
  MAX_ZERO_PROP = 0.8
)

# Create results directory if needed
dir.create(PATHS$RESULTS, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# LOAD DATA
# =============================================================================

cat("Loading comparison groups...\n")
comparisons_df <- read_csv(PATHS$COMPARISONS, show_col_types = FALSE)

# Load ARCHS4 metadata
h5_human_samples <- h5read(PATHS$HUMAN_H5, "meta/samples/geo_accession")
h5_human_genes <- h5read(PATHS$HUMAN_H5, "meta/genes/symbol")
h5_mouse_samples <- h5read(PATHS$MOUSE_H5, "meta/samples/geo_accession")
h5_mouse_genes <- h5read(PATHS$MOUSE_H5, "meta/genes/symbol")

cat(sprintf("Loaded %d comparisons (%d human, %d mouse)\n", 
            nrow(comparisons_df),
            sum(comparisons_df$species == "human"),
            sum(comparisons_df$species == "mouse")))

# =============================================================================
# CORE FUNCTIONS
# =============================================================================

extract_expression_data <- function(gsm_ids, h5_file, h5_samples, h5_genes) {
  # Find sample indices
  sample_indices <- which(h5_samples %in% gsm_ids)
  
  if (length(sample_indices) == 0) return(NULL)
  
  # Extract expression matrix
  count_data <- t(h5read(h5_file, "data/expression", 
                         index = list(sample_indices, 1:length(h5_genes))))
  
  rownames(count_data) <- h5_genes
  colnames(count_data) <- h5_samples[sample_indices]
  
  # Basic QC
  count_data <- as.matrix(count_data)
  count_data <- count_data[rowSums(count_data) > 0, ]
  count_data <- round(pmax(count_data, 0))
  storage.mode(count_data) <- "integer"
  
  return(count_data)
}

filter_samples <- function(count_data, max_zero_prop = PARAMS$MAX_ZERO_PROP) {
  zero_props <- colSums(count_data == 0) / nrow(count_data)
  count_data[, zero_props < max_zero_prop, drop = FALSE]
}

run_edgeR <- function(count_data, case_samples, control_samples) {
  # Subset to samples that exist
  case_samples <- intersect(case_samples, colnames(count_data))
  control_samples <- intersect(control_samples, colnames(count_data))
  
  # Check minimum samples
  if (length(case_samples) < PARAMS$MIN_SAMPLES_PER_GROUP || 
      length(control_samples) < PARAMS$MIN_SAMPLES_PER_GROUP) {
    return(NULL)
  }
  
  # Prepare data
  count_data <- count_data[, c(case_samples, control_samples)]
  group <- factor(c(rep("Case", length(case_samples)), 
                    rep("Control", length(control_samples))),
                  levels = c("Control", "Case"))
  
  # EdgeR pipeline
  dge <- DGEList(counts = count_data, group = group)
  
  # Filter low-expression genes
  keep <- filterByExpr(dge, group = group,
                       min.count = PARAMS$MIN_CPM,
                       min.total.count = PARAMS$MIN_SAMPLES)
  
  if (sum(keep) < 100) return(NULL)
  
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  
  # Normalize and estimate dispersion
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~ group)
  
  dge <- tryCatch(
    estimateDisp(dge, design, robust = TRUE),
    error = function(e) {
      dge$common.dispersion <- 0.1
      dge$trended.dispersion <- rep(0.1, nrow(dge))
      dge$tagwise.dispersion <- rep(0.1, nrow(dge))
      return(dge)
    }
  )
  
  # Fit model and test
  fit <- glmQLFit(dge, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = 2)
  
  # Extract results
  results <- topTags(qlf, n = Inf, sort.by = "none")$table
  
  # Calculate SE
  results$SE <- ifelse(
    !is.na(results$F) & results$F > 0,
    abs(results$logFC) / sqrt(results$F),
    abs(results$logFC) / sqrt(abs(results$logCPM) + 1)
  )
  results$SE <- pmin(pmax(results$SE, 0.01), 10)
  
  results$Gene <- rownames(results)
  
  return(results)
}

# =============================================================================
# MAIN PROCESSING LOOP
# =============================================================================

cat("\nProcessing comparisons...\n")

all_de_results <- list()
comparison_summary <- list()

pb <- txtProgressBar(min = 0, max = nrow(comparisons_df), style = 3)

for (i in 1:nrow(comparisons_df)) {
  setTxtProgressBar(pb, i)
  
  comp <- comparisons_df[i, ]
  comp_id <- comp$comparison_id
  species <- comp$species
  
  # Parse sample IDs
  case_gsms <- str_split(comp$cases, ",")[[1]]
  control_gsms <- str_split(comp$controls, ",")[[1]]
  all_gsms <- c(case_gsms, control_gsms)
  
  # Select appropriate ARCHS4 data
  if (species == "human") {
    h5_data <- list(file = PATHS$HUMAN_H5, 
                    samples = h5_human_samples, 
                    genes = h5_human_genes)
  } else {
    h5_data <- list(file = PATHS$MOUSE_H5, 
                    samples = h5_mouse_samples, 
                    genes = h5_mouse_genes)
  }
  
  # Extract and process expression data
  count_data <- extract_expression_data(all_gsms, h5_data$file, 
                                        h5_data$samples, h5_data$genes)
  
  if (is.null(count_data)) {
    comparison_summary[[i]] <- data.frame(
      comparison_id = comp_id, status = "FAILED_EXTRACTION", 
      n_genes = NA, n_sig = NA, n_up = NA, n_down = NA
    )
    next
  }
  
  # Filter low-quality samples
  count_data <- filter_samples(count_data)
  
  # Run DE analysis
  de_results <- run_edgeR(count_data, case_gsms, control_gsms)
  
  if (is.null(de_results)) {
    comparison_summary[[i]] <- data.frame(
      comparison_id = comp_id, status = "FAILED_DE",
      n_genes = NA, n_sig = NA, n_up = NA, n_down = NA
    )
    next
  }
  
  # Add metadata
  de_results <- de_results %>%
    mutate(
      comparison = comp_id,
      gse = comp$gse,
      species = species,
      tissue = comp$tissue,
      dose_uM = comp$dose_uM,
      dose_category = comp$dose_category,
      duration_h = comp$duration_h,
      duration_category = comp$duration_category,
      class = comp$class,
      n_cases = comp$n_cases,
      n_controls = comp$n_controls
    )
  
  # Store results
  all_de_results[[comp_id]] <- de_results
  
  # Summary stats
  comparison_summary[[i]] <- data.frame(
    comparison_id = comp_id,
    gse = comp$gse,
    species = species,
    tissue = comp$tissue,
    status = "SUCCESS",
    n_genes = nrow(de_results),
    n_sig = sum(de_results$FDR < 0.05, na.rm = TRUE),
    n_up = sum(de_results$FDR < 0.05 & de_results$logFC > 0, na.rm = TRUE),
    n_down = sum(de_results$FDR < 0.05 & de_results$logFC < 0, na.rm = TRUE)
  )
}

close(pb)

# =============================================================================
# SAVE OUTPUTS
# =============================================================================

cat("\nSaving results...\n")

# Primary output: RDS file for downstream modules
saveRDS(all_de_results, file.path(PATHS$RESULTS, "all_de_results.rds"))

# Secondary outputs for inspection
all_de_combined <- bind_rows(all_de_results)
write_csv(all_de_combined, file.path(PATHS$RESULTS, "all_de_results_combined.csv"))

comparison_summary_df <- bind_rows(comparison_summary)
write_csv(comparison_summary_df, file.path(PATHS$RESULTS, "comparison_summary.csv"))

# Print summary
cat("\n=== SUMMARY ===\n")
summary_table <- comparison_summary_df %>%
  group_by(status) %>%
  summarise(n = n(), .groups = "drop")
print(summary_table)

successful <- comparison_summary_df %>% filter(status == "SUCCESS")
if (nrow(successful) > 0) {
  cat(sprintf("\nSuccessful: %d comparisons\n", nrow(successful)))
  cat(sprintf("Total significant genes: %d\n", sum(successful$n_sig, na.rm = TRUE)))
}

cat("\nDE analysis complete. Results saved to RESULTS/\n")