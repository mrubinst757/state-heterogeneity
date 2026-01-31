# Unit Tests for sim-funs.R
#
# This script contains unit tests for the simulation functions.
# Run this script to test the functions in R/sim-funs.R

# Load required libraries
library(testthat)
library(MASS)
library(tidyverse)
library(data.table)
library(sandwich)

# Source the functions to test
source("R/sim-funs.R")

# Set seed for reproducibility
set.seed(123)

# Test suite for simulate_data
test_that("simulate_data returns correct structure", {
  result <- simulate_data(
    num_units = 10,
    num_time = 5,
    beta0 = 0.5,
    beta1 = 1,
    beta2 = 1.5,
    alpha0 = 0.5,
    alpha1 = 1,
    alpha2 = 1.5,
    tau1 = 1,
    tau2 = 2
  )

  # Check that result is a list
  expect_type(result, "list")

  # Check that list contains expected elements
  expect_true("data" %in% names(result))
  expect_true("catex_beta1" %in% names(result))
  expect_true("catex_beta2" %in% names(result))
  expect_true("catex_tau1" %in% names(result))
  expect_true("catex_tau2" %in% names(result))
  expect_true("ols_param" %in% names(result))
  expect_true("prob_k" %in% names(result))

  # Check data dimensions
  expect_equal(nrow(result$data), 10 * 5)  # num_units * num_time
  expect_equal(length(unique(result$data$id)), 10)
  expect_equal(length(unique(result$data$time)), 5)

  # Check that required columns exist
  expect_true("Y" %in% names(result$data))
  expect_true("A" %in% names(result$data))
  expect_true("X" %in% names(result$data))
  expect_true("K" %in% names(result$data))
  expect_true("dY" %in% names(result$data))
})

test_that("simulate_data handles different parameter values", {
  # Test with selx = FALSE
  result1 <- simulate_data(
    num_units = 5,
    num_time = 3,
    beta0 = 0,
    beta1 = 0,
    beta2 = 0,
    alpha0 = 0,
    alpha1 = 0,
    alpha2 = 0,
    tau1 = 0,
    tau2 = 0,
    selx = FALSE
  )
  expect_type(result1, "list")

  # Test with sigmahet > 0
  result2 <- simulate_data(
    num_units = 5,
    num_time = 3,
    beta0 = 0.5,
    beta1 = 1,
    beta2 = 1.5,
    alpha0 = 0.5,
    alpha1 = 1,
    alpha2 = 1.5,
    tau1 = 1,
    tau2 = 2,
    sigmahet = 1
  )
  expect_type(result2, "list")

  # Test with sdcoef > 0
  result3 <- simulate_data(
    num_units = 5,
    num_time = 3,
    beta0 = 0.5,
    beta1 = 1,
    beta2 = 1.5,
    alpha0 = 0.5,
    alpha1 = 1,
    alpha2 = 1.5,
    tau1 = 1,
    tau2 = 2,
    sdcoef = 0.25
  )
  expect_type(result3, "list")
})

test_that("simulate_data returns valid probability values", {
  result <- simulate_data(
    num_units = 20,
    num_time = 5,
    beta0 = 0.5,
    beta1 = 1,
    beta2 = 1.5,
    alpha0 = 0.5,
    alpha1 = 1,
    alpha2 = 1.5,
    tau1 = 1,
    tau2 = 2
  )

  # Check that probabilities sum to 1
  expect_equal(sum(result$prob_k), 1, tolerance = 0.01)

  # Check that probabilities are between 0 and 1
  expect_true(all(result$prob_k >= 0))
  expect_true(all(result$prob_k <= 1))
})

test_that("simulate_data returns valid OLS parameters", {
  result <- simulate_data(
    num_units = 20,
    num_time = 5,
    beta0 = 0.5,
    beta1 = 1,
    beta2 = 1.5,
    alpha0 = 0.5,
    alpha1 = 1,
    alpha2 = 1.5,
    tau1 = 1,
    tau2 = 2
  )

  # Check that OLS parameters have correct names
  expect_equal(names(result$ols_param), c("(Intercept)", "A", "X", "A:X"))

  # Check that OLS parameters are numeric
  expect_true(all(is.numeric(result$ols_param)))
})

# Test suite for calculate_ite
test_that("calculate_ite returns data with new columns", {
  # Create mock data
  set.seed(123)
  n_units <- 20
  n_time <- 2

  sim_result <- simulate_data(
    num_units = n_units,
    num_time = n_time,
    beta0 = 0.5,
    beta1 = 1,
    beta2 = 1.5,
    alpha0 = 0.5,
    alpha1 = 1,
    alpha2 = 1.5,
    tau1 = 1,
    tau2 = 2
  )

  # Prepare data for calculate_ite
  lm_data <- sim_result$data %>%
    filter(time %in% c(1, 2)) %>%
    arrange(id, time) %>%
    group_by(id) %>%
    mutate(lY = lag(Y),
           dY = Y - lY) %>%
    ungroup() %>%
    filter(time == max(time))

  # Test DiD method
  result_did <- calculate_ite(lm_data, method = "DiD")
  expect_true("cahat" %in% names(result_did))
  expect_true("itehat" %in% names(result_did))
  expect_false("cahatx" %in% names(result_did))
  expect_false("itehatx" %in% names(result_did))

  # Test DiD-X method
  result_didx <- calculate_ite(lm_data, method = "DiD-X")
  expect_true("cahatx" %in% names(result_didx))
  expect_true("itehatx" %in% names(result_didx))
  expect_false("cahat" %in% names(result_didx))
  expect_false("itehat" %in% names(result_didx))

  # Test both methods
  result_both <- calculate_ite(lm_data, method = c("DiD", "DiD-X"))
  expect_true("cahat" %in% names(result_both))
  expect_true("itehat" %in% names(result_both))
  expect_true("cahatx" %in% names(result_both))
  expect_true("itehatx" %in% names(result_both))
})

test_that("calculate_ite preserves original data dimensions", {
  set.seed(123)
  sim_result <- simulate_data(
    num_units = 10,
    num_time = 2,
    beta0 = 0.5,
    beta1 = 1,
    beta2 = 1.5,
    alpha0 = 0.5,
    alpha1 = 1,
    alpha2 = 1.5,
    tau1 = 1,
    tau2 = 2
  )

  lm_data <- sim_result$data %>%
    filter(time %in% c(1, 2)) %>%
    arrange(id, time) %>%
    group_by(id) %>%
    mutate(lY = lag(Y),
           dY = Y - lY) %>%
    ungroup() %>%
    filter(time == max(time))

  original_nrow <- nrow(lm_data)
  result <- calculate_ite(lm_data, method = c("DiD", "DiD-X"))

  expect_equal(nrow(result), original_nrow)
})

test_that("calculate_ite returns numeric ITE estimates", {
  set.seed(123)
  sim_result <- simulate_data(
    num_units = 10,
    num_time = 2,
    beta0 = 0.5,
    beta1 = 1,
    beta2 = 1.5,
    alpha0 = 0.5,
    alpha1 = 1,
    alpha2 = 1.5,
    tau1 = 1,
    tau2 = 2
  )

  lm_data <- sim_result$data %>%
    filter(time %in% c(1, 2)) %>%
    arrange(id, time) %>%
    group_by(id) %>%
    mutate(lY = lag(Y),
           dY = Y - lY) %>%
    ungroup() %>%
    filter(time == max(time))

  result <- calculate_ite(lm_data, method = c("DiD", "DiD-X"))

  expect_true(all(is.numeric(result$itehat)))
  expect_true(all(is.numeric(result$itehatx)))
  expect_true(all(is.finite(result$itehat)))
  expect_true(all(is.finite(result$itehatx)))
})

# Test suite for simulate_ite_bounds
test_that("simulate_ite_bounds returns list of correct length", {
  set.seed(123)
  result <- simulate_ite_bounds(
    num_units = 15,
    num_time = 5,
    num_simulations = 3,
    alpha = 1,
    beta = 1,
    tau = 1,
    M1 = 1,
    M0 = 1
  )

  expect_type(result, "list")
  expect_length(result, 3)
})

test_that("simulate_ite_bounds returns data frames with expected columns", {
  set.seed(123)
  result <- simulate_ite_bounds(
    num_units = 15,
    num_time = 5,
    num_simulations = 1,
    alpha = 1,
    beta = 1,
    tau = 1,
    M1 = 1,
    M0 = 1
  )

  expect_type(result, "list")
  expect_length(result, 1)

  if (nrow(result[[1]]) > 0) {
    expect_true("ub" %in% names(result[[1]]))
    expect_true("lb" %in% names(result[[1]]))
    expect_true("ubx" %in% names(result[[1]]))
    expect_true("lbx" %in% names(result[[1]]))
    expect_true("ite_captured" %in% names(result[[1]]))
    expect_true("ite_capturedx" %in% names(result[[1]]))
    expect_true("ite_var" %in% names(result[[1]]))
  }
})

test_that("simulate_ite_bounds handles different m_fun functions", {
  set.seed(123)

  # Test with max function
  result_max <- simulate_ite_bounds(
    num_units = 15,
    num_time = 5,
    num_simulations = 1,
    alpha = 1,
    beta = 1,
    tau = 1,
    m_fun = max
  )
  expect_type(result_max, "list")

  # Test with mean function
  result_mean <- simulate_ite_bounds(
    num_units = 15,
    num_time = 5,
    num_simulations = 1,
    alpha = 1,
    beta = 1,
    tau = 1,
    m_fun = mean
  )
  expect_type(result_mean, "list")
})

# Test suite for proc_res
test_that("proc_res aggregates results correctly", {
  set.seed(123)
  # Generate some mock results
  sim_result <- simulate_ite_bounds(
    num_units = 15,
    num_time = 5,
    num_simulations = 2,
    alpha = 1,
    beta = 1,
    tau = 1
  )

  # Bind results
  all_results <- bind_rows(sim_result)

  if (nrow(all_results) > 0) {
    # Test with default grouping
    summary1 <- proc_res(all_results)
    expect_s3_class(summary1, "data.frame")
    expect_true(nrow(summary1) > 0)

    # Test with custom grouping
    if ("ite_var" %in% names(all_results)) {
      summary2 <- proc_res(all_results, grp_vars = "ite_var")
      expect_s3_class(summary2, "data.frame")
    }
  }
})

test_that("proc_res returns columns with captured/rejected patterns", {
  set.seed(123)
  sim_result <- simulate_ite_bounds(
    num_units = 15,
    num_time = 5,
    num_simulations = 1,
    alpha = 1,
    beta = 1,
    tau = 1
  )

  all_results <- bind_rows(sim_result)

  if (nrow(all_results) > 0) {
    summary <- proc_res(all_results)

    # Check that summary contains columns matching "captured" or "rejected"
    captured_cols <- grep("captured", names(summary), value = TRUE)
    rejected_cols <- grep("rejected", names(summary), value = TRUE)

    expect_true(length(captured_cols) > 0 || length(rejected_cols) > 0)

    # Check that all values are between 0 and 1 (proportions)
    if (nrow(summary) > 0) {
      numeric_cols <- sapply(summary, is.numeric)
      if (any(numeric_cols)) {
        for (col in names(summary)[numeric_cols]) {
          if (grepl("captured|rejected", col)) {
            expect_true(all(summary[[col]] >= 0 & summary[[col]] <= 1, na.rm = TRUE))
          }
        }
      }
    }
  }
})

# Integration test
test_that("Functions work together correctly", {
  set.seed(123)

  # Simulate data
  sim_data <- simulate_data(
    num_units = 10,
    num_time = 3,
    beta0 = 0.5,
    beta1 = 1,
    beta2 = 1.5,
    alpha0 = 0.5,
    alpha1 = 1,
    alpha2 = 1.5,
    tau1 = 1,
    tau2 = 2
  )

  expect_type(sim_data, "list")

  # Prepare data for calculate_ite
  lm_data <- sim_data$data %>%
    filter(time %in% c(2, 3)) %>%
    arrange(id, time) %>%
    group_by(id) %>%
    mutate(lY = lag(Y),
           dY = Y - lY) %>%
    ungroup() %>%
    filter(time == max(time))

  # Calculate ITE
  ite_result <- calculate_ite(lm_data, method = c("DiD", "DiD-X"))
  expect_true(nrow(ite_result) > 0)

  # Run simulation bounds (small scale)
  bounds_result <- simulate_ite_bounds(
    num_units = 10,
    num_time = 3,
    num_simulations = 1,
    alpha = 1,
    beta = 1,
    tau = 1
  )

  expect_type(bounds_result, "list")

  # Process results
  if (length(bounds_result) > 0 && nrow(bounds_result[[1]]) > 0) {
    all_bounds <- bind_rows(bounds_result)
    processed <- proc_res(all_bounds)
    expect_s3_class(processed, "data.frame")
  }
})

# Run all tests
# To run these tests, use: testthat::test_file("tests/test-sim-funs.R")
# Or in RStudio: Run Tests button
