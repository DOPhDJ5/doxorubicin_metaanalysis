# tests/test_de_analysis.R
# Tests for differential expression module

library(testthat)

test_that("DE script exists and is readable", {
  script_path <- "scripts/01_differential_expression.R"
  expect_true(file.exists(script_path))
  
  # Check it's valid R code (parses without error)
  expect_no_error(parse(script_path))
})

test_that("DE results have expected structure", {
  # Skip if results don't exist yet
  skip_if_not(file.exists("results/intermediate/all_de_results.rds"))
  
  de_results <- readRDS("results/intermediate/all_de_results.rds")
  
  # Check expected columns exist

  expect_true("logFC" %in% names(de_results))
  expect_true("PValue" %in% names(de_results))
  expect_true("gene_symbol" %in% names(de_results))
})
