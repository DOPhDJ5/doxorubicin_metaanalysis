# tests/test_meta_regression.R
# Tests for meta-regression module

library(testthat)

test_that("meta-regression script exists and is readable", {
  script_path <- "scripts/02_metareg_enrichment.R"
  expect_true(file.exists(script_path))
  expect_no_error(parse(script_path))
})

test_that("similarity analysis scripts exist", {
  expect_true(file.exists("scripts/02a_spearman_correlation.R"))
  expect_true(file.exists("scripts/02b_leading_edge_jaccard.R"))
  expect_true(file.exists("scripts/02c_cross_species_spearman.R"))
})

test_that("figures script exists", {
  expect_true(file.exists("scripts/03_figures_tables.R"))
  expect_no_error(parse("scripts/03_figures_tables.R"))
})
