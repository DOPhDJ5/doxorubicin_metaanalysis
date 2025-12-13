# tests/test_pipeline.R
# Unit tests for doxorubicin meta-analysis pipeline

library(testthat)

# Test 1: Config loads without error
test_that("config.R loads successfully", {
  expect_no_error(source("config.R"))
})

# Test 2: Required scripts exist
test_that("all pipeline scripts exist", {
  expect_true(file.exists("scripts/01_differential_expression.R"))
  expect_true(file.exists("scripts/02_metareg_enrichment.R"))
  expect_true(file.exists("scripts/03_figures_tables.R"))
})

# Test 3: Output directories can be created
test_that("output directories are created", {
  source("config.R")
  expect_no_error(create_output_dirs())
})
