# Unit Tests for data-proc-funs.R
#
# This script contains unit tests for the data processing functions.
# Run this script to test the functions in R/data-proc-funs.R

# Load required libraries
library(testthat)
library(dplyr)
library(tidyr)
library(purrr)
library(magrittr)
library(lubridate)
library(readr)

# Source the functions to test
source("01-analysis/R/data-proc-funs.R")

# Set seed for reproducibility
set.seed(123)

# ==============================================================================
# Helper functions to create test data
# ==============================================================================

# Create a temporary CSV file for testing load_and_prep
create_test_csv <- function(file_path) {
  test_data <- tibble(
    ST_CD = rep(c("CA", "NY", "TX"), each = 2),
    YEAR = rep(c(2013, 2014), 3),
    ACA_DT = c("2014-01-01", "2014-01-01", "2014-01-01", "2014-01-01", NA, NA),
    CME_DT = c(NA, NA, "2013-06-01", "2013-06-01", NA, NA),
    BHC_DT = c(NA, NA, NA, NA, "2014-03-01", "2014-03-01"),
    MP_DT = c("2013-01-01", "2013-01-01", NA, NA, "2014-01-01", "2014-01-01"),
    HV = rnorm(6, 100, 10),
    RURAL = rbinom(6, 1, 0.3)
  )

  write_csv(test_data, file_path)
  return(file_path)
}

create_test_provider_data <- function() {
  tibble(
    st_cd = rep(c("CA", "NY", "TX"), each = 10),
    year = rep(c(2013, 2014), 15),
    hv = rbinom(30, 1, 0.1),
    rural = rbinom(30, 1, 0.3),
    mp = rep(c(1, 0, 1), each = 10),
    aca = rep(c(1, 0, 1), each = 10),
    bhc = rep(c(0, 1, 0), each = 10),
    cme = rep(c(1, 0, 0), each = 10)
  )
}

create_test_population_data <- function() {
  expand_grid(
    state = c("CA", "NY", "TX"),
    year = c(2013, 2014)
  ) %>%
    mutate(population = rnorm(6, 1000000, 100000))
}

# ==============================================================================
# Test suite for load_and_prep
# ==============================================================================
test_that("load_and_prep loads CSV file correctly", {
  # Create temporary file
  temp_file <- tempfile(fileext = ".csv")
  create_test_csv(temp_file)

  result <- load_and_prep(temp_file)

  expect_s3_class(result, "data.frame")
  expect_true(nrow(result) > 0)

  # Clean up
  unlink(temp_file)
})

test_that("load_and_prep converts column names to lowercase", {
  temp_file <- tempfile(fileext = ".csv")
  create_test_csv(temp_file)

  result <- load_and_prep(temp_file)

  expect_true(all(names(result) == tolower(names(result))))

  unlink(temp_file)
})

test_that("load_and_prep parses date columns", {
  temp_file <- tempfile(fileext = ".csv")
  create_test_csv(temp_file)

  result <- load_and_prep(temp_file)

  # Check that date columns are removed (replaced with year columns)
  expect_false(any(grepl("_dt$", names(result))))

  # Check that year columns exist
  expect_true("aca" %in% names(result))
  expect_true("cme" %in% names(result))
  expect_true("bhc" %in% names(result))
  expect_true("mp" %in% names(result))

  unlink(temp_file)
})

test_that("load_and_prep creates binary policy indicators", {
  temp_file <- tempfile(fileext = ".csv")
  create_test_csv(temp_file)

  result <- load_and_prep(temp_file)

  # Check that policy indicators are binary (0 or 1)
  if ("aca" %in% names(result)) {
    expect_true(all(result$aca %in% c(0, 1), na.rm = TRUE))
  }
  if ("cme" %in% names(result)) {
    expect_true(all(result$cme %in% c(0, 1), na.rm = TRUE))
  }
  if ("bhc" %in% names(result)) {
    expect_true(all(result$bhc %in% c(0, 1), na.rm = TRUE))
  }
  if ("mp" %in% names(result)) {
    expect_true(all(result$mp %in% c(0, 1), na.rm = TRUE))
  }

  unlink(temp_file)
})

test_that("load_and_prep handles missing dates correctly", {
  temp_file <- tempfile(fileext = ".csv")
  test_data <- tibble(
    ST_CD = c("CA", "NY"),
    YEAR = c(2013, 2014),
    ACA_DT = c(NA, NA),
    CME_DT = c(NA, NA),
    BHC_DT = c(NA, NA),
    MP_DT = c(NA, NA)
  )
  write_csv(test_data, temp_file)

  result <- load_and_prep(temp_file)

  expect_s3_class(result, "data.frame")
  # Policy indicators should be 0 when dates are missing
  expect_true(all(result$aca == 0))

  unlink(temp_file)
})

# ==============================================================================
# Test suite for state_year_means
# ==============================================================================
test_that("state_year_means aggregates data correctly", {
  test_data <- create_test_provider_data()

  result <- state_year_means(test_data)

  expect_s3_class(result, "data.frame")
  expect_true("state" %in% names(result))
  expect_true("year" %in% names(result))
  expect_true("hv_num" %in% names(result))
  expect_true("rural_num" %in% names(result))
  expect_true("num_providers" %in% names(result))
})

test_that("state_year_means sums counts correctly", {
  test_data <- create_test_provider_data()

  result <- state_year_means(test_data)

  # Check that hv_num is sum of hv
  original_sum <- test_data %>%
    group_by(st_cd, year) %>%
    summarise(hv_sum = sum(hv), .groups = "drop")

  merged <- result %>%
    left_join(original_sum, by = c("state" = "st_cd", "year"))

  expect_equal(merged$hv_num, merged$hv_sum)
})

test_that("state_year_means calculates means correctly", {
  test_data <- create_test_provider_data()

  result <- state_year_means(test_data)

  # Check that policy indicators are means (between 0 and 1)
  expect_true(all(result$mp >= 0 & result$mp <= 1))
  expect_true(all(result$aca >= 0 & result$aca <= 1))
  expect_true(all(result$bhc >= 0 & result$bhc <= 1))
  expect_true(all(result$cme >= 0 & result$cme <= 1))
})

test_that("state_year_means counts providers correctly", {
  test_data <- create_test_provider_data()

  result <- state_year_means(test_data)

  # Check that num_providers matches expected count
  expected_counts <- test_data %>%
    group_by(st_cd, year) %>%
    summarise(n = n(), .groups = "drop")

  merged <- result %>%
    left_join(expected_counts, by = c("state" = "st_cd", "year"))

  expect_equal(merged$num_providers, merged$n)
})

test_that("state_year_means renames st_cd to state", {
  test_data <- create_test_provider_data()

  result <- state_year_means(test_data)

  expect_false("st_cd" %in% names(result))
  expect_true("state" %in% names(result))
})

# ==============================================================================
# Test suite for construct_analysis
# ==============================================================================
test_that("construct_analysis returns data frame with correct structure", {
  state_data <- create_test_provider_data()
  population_data <- create_test_population_data()

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  expect_s3_class(result, "data.frame")
  expect_true("state" %in% names(result))
  expect_true("year" %in% names(result))
  expect_true("Y" %in% names(result))
  expect_true("lY" %in% names(result))
  expect_true("dY" %in% names(result))
})

test_that("construct_analysis creates outcome variables correctly", {
  state_data <- create_test_provider_data()
  population_data <- create_test_population_data()

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  # Check that dY = Y - lY (where lY exists)
  result_with_lag <- result %>%
    filter(!is.na(lY))

  if (nrow(result_with_lag) > 0) {
    expect_equal(result_with_lag$dY, result_with_lag$Y - result_with_lag$lY)
  }
})

test_that("construct_analysis creates treatment indicators", {
  state_data <- create_test_provider_data()
  population_data <- create_test_population_data()

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  expect_true("aca_ever" %in% names(result))
  expect_true("mp_ever" %in% names(result))
  expect_true("cme_ever" %in% names(result))

  # Check that ever indicators are binary
  expect_true(all(result$aca_ever %in% c(0, 1)))
  expect_true(all(result$mp_ever %in% c(0, 1)))
  expect_true(all(result$cme_ever %in% c(0, 1)))
})

test_that("construct_analysis creates analysis groups", {
  state_data <- create_test_provider_data()
  population_data <- create_test_population_data()

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  expect_true("group" %in% names(result))
  expect_true("analysis_group" %in% names(result))

  # Check that groups are character
  expect_type(result$group, "character")
  expect_type(result$analysis_group, "character")
})

test_that("construct_analysis filters to correct years", {
  state_data <- create_test_provider_data() %>%
    bind_rows(mutate(., year = 2015))  # Add year beyond 2014

  population_data <- create_test_population_data()

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  expect_true(all(result$year <= 2014))
})

test_that("construct_analysis filters out NH state", {
  state_data <- create_test_provider_data() %>%
    bind_rows(mutate(., st_cd = "NH", year = 2013))

  population_data <- create_test_population_data() %>%
    bind_rows(tibble(state = "NH", year = 2013, population = 1000000))

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  expect_false("NH" %in% result$state)
})

test_that("construct_analysis creates MP indicators correctly", {
  state_data <- create_test_provider_data() %>%
    mutate(
      mp = case_when(
        st_cd == "CA" & year == 2013 ~ 1,
        st_cd == "CA" & year == 2014 ~ 1,
        st_cd == "NY" & year == 2014 ~ 1,
        TRUE ~ 0
      )
    )

  population_data <- create_test_population_data()

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  # Check that mp11 and mp01 are created
  expect_true("mp11" %in% names(result))
  expect_true("mp01" %in% names(result))

  # mp11 should be 1 for states with MP in both 2013 and 2014
  # mp01 should be 1 for states with MP only in 2014
  expect_true(all(result$mp11 %in% c(0, 1)))
  expect_true(all(result$mp01 %in% c(0, 1)))
})

test_that("construct_analysis creates rural indicator", {
  state_data <- create_test_provider_data()
  population_data <- create_test_population_data()

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  expect_true("rural_ind_pmp" %in% names(result))
  expect_true(all(result$rural_ind_pmp %in% c(0, 1)))
})

test_that("construct_analysis creates post indicator", {
  state_data <- create_test_provider_data()
  population_data <- create_test_population_data()

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  expect_true("post" %in% names(result))
  expect_true(all(result$post %in% c(0, 1)))
  expect_equal(result$post, ifelse(result$year == 2014, 1, 0))
})

test_that("construct_analysis filters out rows with missing lY", {
  state_data <- create_test_provider_data()
  population_data <- create_test_population_data()

  result <- construct_analysis(state_data, population_data, "hv_num_p100k")

  # Should not have any NA values in lY (they're filtered out)
  # But first year for each state will be missing, so check that
  expect_false(any(is.na(result$lY)))
})

# Integration test
test_that("Data processing functions work together correctly", {
  # Create temporary CSV
  temp_file <- tempfile(fileext = ".csv")
  create_test_csv(temp_file)

  # Load and prep
  raw_data <- load_and_prep(temp_file)
  expect_s3_class(raw_data, "data.frame")

  # Aggregate to state-year
  state_data <- state_year_means(raw_data)
  expect_s3_class(state_data, "data.frame")
  expect_true("state" %in% names(state_data))

  # Create population data
  population_data <- create_test_population_data()

  # Construct analysis dataset
  analysis_data <- construct_analysis(raw_data, population_data, "hv_num")
  expect_s3_class(analysis_data, "data.frame")
  expect_true("Y" %in% names(analysis_data))
  expect_true("dY" %in% names(analysis_data))

  unlink(temp_file)
})

# Run all tests
# To run these tests, use: testthat::test_file("tests/test-data-proc-funs.R")
# Or in RStudio: Run Tests button
