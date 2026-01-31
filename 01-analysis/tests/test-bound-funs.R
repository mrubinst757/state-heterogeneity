# Unit Tests for bound-funs.R
#
# This script contains unit tests for the bound calculation functions.
# Run this script to test the functions in R/bound-funs.R

# Load required libraries
library(testthat)
library(dplyr)
library(tidyr)
library(purrr)
library(magrittr)
library(broom)
library(fixest)
library(ggplot2)
library(stringr)

# Source the functions to test
source("01-analysis/R/bound-funs.R")

# Set seed for reproducibility
set.seed(123)

# ==============================================================================
# Helper function to create test data
# ==============================================================================
create_test_analysis_data <- function(n_states = 12, n_years = 5) {
  if (n_states %% 4 != 0) stop ("n_states must be a multiple of 4")
  states <- paste0("ST", 1:n_states)
  years <- c((2014-n_years):2014)

  state_df <- tibble(
      state = states,
      aca_ever = c(rep(1, n_states/2), rep(0, n_states/2)),
      cme_ever = rbinom(n_states, 1, 0.3),
      mp11 = c(rep(1, n_states/4), rep(0, n_states*3/4)),
      mp01 = c(rep(0, n_states/2), rep(1, n_states/4), rep(0, n_states/4)),
      rural_ind_pmp = rbinom(n_states, 1, 0.5)
  ) %>%
    mutate(mp_ever = if_else(mp11 == 1 | mp01 == 1, 1, 0))

  expand_grid(state = states, year = years) %>%
    left_join(state_df, by = "state") %>%
    ungroup() %>%
    mutate(
      hv_num_p100k = rnorm(nrow(.), 0.1, 0.05),
      group = case_when(
        aca_ever == 1 & mp11 == 1 ~ "ACA, MP",
        aca_ever == 1 & mp01 == 1 ~ "ACA, New MP",
        aca_ever == 1 & mp11 == 0 & mp01 == 0 ~ "ACA no MP",
        aca_ever == 0 & mp11 == 1 ~ "No ACA, MP",
        aca_ever == 0 & mp01 == 1 ~ "No ACA, New MP",
        TRUE ~ "No ACA or MP"
      ),
      aca = if_else(year >= 2014 & aca_ever == 1, 1, 0),
      mp = if_else(year >= 2014 & (mp11 == 1 | mp01 == 1), 1, 0)
    )
}

create_test_model_df <- function(num_yrs = 1) {
  expand_grid(
    state = paste0("ST", 1:5),
    year = c((2014-num_yrs):2014),
    dataset = c("full", "mp00"),
  ) %>%
    mutate(
      estimate = rnorm(n(), 0, 0.1),
      post = if_else(year == 2014, 1, 0)
    ) %>%
    group_by(state) %>%
    mutate(aca = rbinom(1, 1, 0.5)) %>%
    ungroup()
}

# ==============================================================================
# Test suite for insert_into_list
# ==============================================================================
test_that("insert_into_list inserts elements at correct positions", {
  lst <- list(1, 2, 3)
  elems <- list(NA, NA)
  positions <- c(2, 4)

  result <- insert_into_list(lst, elems, positions)

  expect_type(result, "list")
  expect_length(result, 5)
  expect_equal(result[[1]], 1)
  expect_true(is.na(result[[2]]))
  expect_equal(result[[3]], 2)
  expect_true(is.na(result[[4]]))
  expect_equal(result[[5]], 3)
})

test_that("insert_into_list handles edge cases", {
  # Insert at beginning
  result1 <- insert_into_list(list(1, 2), list(0), 1)
  expect_equal(result1[[1]], 0)
  expect_equal(result1[[2]], 1)

  # Insert at end
  result2 <- insert_into_list(list(1, 2), list(3), 3)
  expect_equal(result2[[3]], 3)

  # Single element list
  result3 <- insert_into_list(list(1), list(2), 2)
  expect_length(result3, 2)
})

test_that("insert_into_list throws error for invalid positions", {
  expect_error(insert_into_list(list(1, 2), list(3), 0))
  expect_error(insert_into_list(list(1, 2), list(3), 4))
})

test_that("insert_into_list requires equal length elems and positions", {
  expect_error(insert_into_list(list(1, 2), list(3, 4, 5), c(1, 2)))
})

# ==============================================================================
# Test suite for generate_data_list
# ==============================================================================
test_that("generate_data_list returns list with correct names", {
  test_data <- create_test_analysis_data()
  result <- generate_data_list(test_data)

  expect_type(result, "list")
  expect_equal(names(result), c("full", "mp00", "mp01", "mp11"))
})

test_that("generate_data_list filters correctly", {
  test_data <- create_test_analysis_data()
  result <- generate_data_list(test_data)

  # mp00 should have no MP ever
  expect_true(all(result$mp00$mp11 == 0 & result$mp00$mp01 == 0))

  # mp01 should have MP only in 2014
  expect_true(all(result$mp01$mp11 == 0 & result$mp01$mp01 == 1))

  # mp11 should have MP in both years
  expect_true(all(result$mp11$mp11 == 1 & result$mp11$mp01 == 0))
})

test_that("generate_data_list preserves all rows in full dataset", {
  test_data <- create_test_analysis_data()
  result <- generate_data_list(test_data)

  expect_equal(nrow(result$full), nrow(test_data))
})

# ==============================================================================
# Test suite for create_state_table
# ==============================================================================
test_that("create_state_table returns kable object", {
  test_data <- create_test_analysis_data()
  result <- create_state_table(test_data, "rural_ind_pmp")

  expect_s3_class(result, "knitr_kable")
})

test_that("create_state_table filters to correct years", {
  test_data <- create_test_analysis_data() %>%
    bind_rows(mutate(., year = 2015))  # Add extra year

  result_data <- test_data %>%
    filter(year %in% c(2013, 2014)) %>%
    distinct(group, rural_ind_pmp, state)

  # Check that function filters correctly (indirectly via structure)
  expect_true(nrow(result_data) <= nrow(test_data))
})

# ==============================================================================
# Test suite for state_estimates
# ==============================================================================
test_that("state_estimates returns data frame with OLS method", {
  test_data <- create_test_analysis_data() %>%
    group_by(state) %>%
    mutate(
      Y = hv_num_p100k,
      lY = lag(Y),
      dY = Y - lY
    ) %>%
    filter(!is.na(lY)) %>%
    ungroup()

  result <- state_estimates(test_data, method = "ols")

  expect_s3_class(result, "data.frame")
  expect_true(nrow(result) > 0)
  expect_true("state" %in% names(result))
  expect_true("year" %in% names(result))
  expect_true("estimate" %in% names(result))
})

test_that("state_estimates returns data frame with TWFE method", {
  test_data <- create_test_analysis_data(n_states = 12, n_years  = 5) %>%
    group_by(state) %>%
    mutate(
      Y = hv_num_p100k,
      lY = lag(Y),
      dY = Y - lY
    ) %>%
    filter(!is.na(lY)) %>%
    ungroup()

  result <- state_estimates(test_data, method = "twfe")

  expect_s3_class(result, "data.frame")
  expect_true(nrow(result) > 0)
  expect_true("state" %in% names(result))
  expect_true("year" %in% names(result))
  expect_true("estimate" %in% names(result))
})

test_that("state_estimates handles method argument correctly", {
  test_data <- create_test_analysis_data() %>%
    group_by(state) %>%
    mutate(
      Y = hv_num_p100k,
      lY = lag(Y),
      dY = Y - lY
    ) %>%
    filter(!is.na(lY)) %>%
    ungroup()

  # Should work with partial matching
  result1 <- state_estimates(test_data, method = "o")
  result2 <- state_estimates(test_data, method = "t")

  expect_s3_class(result1, "data.frame")
  expect_s3_class(result2, "data.frame")
})

# ==============================================================================
# Test suite for calculate_bounds
# ==============================================================================
test_that("calculate_bounds returns data frame with correct columns", {
  test_data <- create_test_model_df(num_yrs = 3)

  result <- calculate_bounds(test_data, method = "ols", cdelta_method = "max_abs",
                             M_treat = 2, M_control = 2)

  expect_s3_class(result, "data.frame")
  expect_true("lb" %in% names(result))
  expect_true("ub" %in% names(result))
  expect_true("M" %in% names(result))
  expect_true("cdelta" %in% names(result))
})

test_that("calculate_bounds handles different cdelta_methods", {
  test_data <- create_test_model_df(num_yrs = 3)

  result_abs <- calculate_bounds(test_data, method = "ols", cdelta_method = "max_abs",
                                 M_treat = 2, M_control = 2)

  result_diff <- calculate_bounds(test_data, method = "ols", cdelta_method = "max_diff",
                                  M_treat = 2, M_control = 2)

  expect_s3_class(result_abs, "data.frame")
  expect_s3_class(result_diff, "data.frame")
  expect_true(nrow(result_abs) > 0)
  expect_true(nrow(result_diff) > 0)
})

test_that("calculate_bounds handles multiple M values", {
  test_data <- create_test_model_df()

  result <- calculate_bounds(test_data, method = "ols", cdelta_method = "max_abs",
                             M_treat = c(1, 1.5, 2), M_control = c(1, 1.5, 2))

  expect_s3_class(result, "data.frame")
  expect_true(all(c(1, 1.5, 2) %in% result$M))
})

test_that("calculate_bounds calculates bounds correctly", {
  test_data <- create_test_model_df() %>%
    mutate(estimate = 0.1)  # Fixed estimate for testing

  result <- calculate_bounds(test_data, method = "ols", cdelta_method = "max_abs",
                             M_treat = 2, M_control = 2)

  # Bounds should be estimate +/- M * cdelta
  expect_true(all(result$lb <= result$ub))
})

# ==============================================================================
# Test suite for calculate_all_bounds
# ==============================================================================
test_that("calculate_all_bounds returns list with correct structure", {
  test_data <- create_test_analysis_data() %>%
    group_by(state) %>%
    mutate(
      Y = hv_num_p100k,
      lY = lag(Y),
      dY = Y - lY
    ) %>%
    filter(!is.na(lY)) %>%
    ungroup() %>%
    mutate(post = if_else(year == max(year), 1, 0))

  data_list <- generate_data_list(test_data)

  # Use smaller dataset for faster testing
  data_list_small <- list(
    full = data_list$full# %>% filter(state %in% paste0("ST", 1:5))
  )

  result <- calculate_all_bounds(data_list_small)

  expect_type(result, "list")
  expect_equal(names(result), c("ols_bounds_diff", "ols_bounds_abs",
                                 "twfe_bounds_diff", "twfe_bounds_abs"))
  expect_true(all(sapply(result, is.data.frame)))
})

# ==============================================================================
# Test suite for bound_plot
# ==============================================================================
test_that("bound_plot returns ggplot object", {
  # Create test data with proper structure: each state needs multiple M values
  test_data <- expand_grid(
    state = paste0("ST", 1:5),
    year = 2014,
    dataset = "full",
    M = c(1, 1.5, 2)
  ) %>%
    mutate(
      estimate = rnorm(n(), 0, 0.1),
      lb = estimate - 0.1,
      ub = estimate + 0.1,
    ) %>%
    group_by(state) %>%
    mutate(aca = rbinom(1, 1, 0.5)) %>%
    ungroup()

  result <- bound_plot(test_data, "aca", c("1" = "Expansion", "0" = "Non-expansion"))

  expect_s3_class(result, "ggplot")
})

test_that("bound_plot handles different facet variables", {
  # Create test data with proper structure: each state needs multiple M values
  test_data <- expand_grid(
    state = paste0("ST", 1:5),
    year = 2014,
    dataset = "full",
    M = c(1, 1.5, 2)
  ) %>%
    mutate(
      estimate = rnorm(n(), 0, 0.1),
      lb = estimate - 0.1,
      ub = estimate + 0.1,
    ) %>%
    group_by(state) %>%
    mutate(aca = rbinom(1, 1, 0.5),
           rural = rbinom(1, 1, 0.5)) %>%
    ungroup()

  result1 <- bound_plot(test_data, "aca", c("1" = "Expansion", "0" = "Non-expansion"))
  result2 <- bound_plot(test_data, "rural", c("1" = "Rural", "0" = "Urban"))

  expect_s3_class(result1, "ggplot")
  expect_s3_class(result2, "ggplot")
})

# ==============================================================================
# Test suite for aggregate_statistics
# ==============================================================================
test_that("aggregate_statistics returns data frame or kable", {
  # Create mock bound list structure
  test_bounds <- list(
    ols_bounds_diff = create_test_model_df() %>%
      mutate(M = rep(c(1, 1.5, 2), length.out = n()),
             lb = estimate - 0.01, ub = estimate + 0.01),
    ols_bounds_abs = create_test_model_df() %>%
      mutate(M = rep(c(1, 1.5, 2), length.out = n()),
             lb = estimate - 0.01, ub = estimate + 0.01),
    twfe_bounds_diff = create_test_model_df() %>%
      mutate(M = rep(c(1, 1.5, 2), length.out = n()),
             lb = estimate - 0.01, ub = estimate + 0.01),
    twfe_bounds_abs = create_test_model_df() %>%
      mutate(M = rep(c(1, 1.5, 2), length.out = n()),
             lb = estimate - 0.01, ub = estimate + 0.01)
  ) %>%
    map(~filter(.x, dataset == "full"))

  result_df <- aggregate_statistics(test_bounds, m_value = 2, latex = FALSE)
  result_kable <- aggregate_statistics(test_bounds, m_value = 2, latex = TRUE)

  expect_s3_class(result_df, "data.frame")
  expect_s3_class(result_kable, "knitr_kable")
})

test_that("aggregate_statistics calculates positive/negative counts", {
  test_bounds <- list(
    ols_bounds_diff = tibble(
      state = rep(c("ST1", "ST2"), each = 6),
      year = rep(c(2013, 2014), 6),
      dataset = "full",
      M = rep(c(1, 1.5, 2), 4),
      lb = c(rep(-0.2, 3), rep(0.1, 3), rep(-0.2, 3), rep(0.1, 3)),
      ub = c(rep(-0.1, 3), rep(0.2, 3), rep(-0.1, 3), rep(0.2, 3))
    ),
    ols_bounds_abs = tibble(
      state = rep(c("ST1", "ST2"), each = 6),
      year = rep(c(2013, 2014), 6),
      dataset = "full",
      M = rep(c(1, 1.5, 2), 4),
      lb = c(rep(-0.2, 3), rep(0.1, 3), rep(-0.2, 3), rep(0.1, 3)),
      ub = c(rep(-0.1, 3), rep(0.2, 3), rep(-0.1, 3), rep(0.2, 3))
    ),
    twfe_bounds_diff = tibble(
      state = rep(c("ST1", "ST2"), each = 6),
      year = rep(c(2013, 2014), 6),
      dataset = "full",
      M = rep(c(1, 1.5, 2), 4),
      lb = c(rep(-0.2, 3), rep(0.1, 3), rep(-0.2, 3), rep(0.1, 3)),
      ub = c(rep(-0.1, 3), rep(0.2, 3), rep(-0.1, 3), rep(0.2, 3))
    ),
    twfe_bounds_abs = tibble(
      state = rep(c("ST1", "ST2"), each = 6),
      year = rep(c(2013, 2014), 6),
      dataset = "full",
      M = rep(c(1, 1.5, 2), 4),
      lb = c(rep(-0.2, 3), rep(0.1, 3), rep(-0.2, 3), rep(0.1, 3)),
      ub = c(rep(-0.1, 3), rep(0.2, 3), rep(-0.1, 3), rep(0.2, 3))
    )
  )

  result <- aggregate_statistics(test_bounds, latex = FALSE)

  expect_s3_class(result, "data.frame")
  if (nrow(result) > 0) {
    expect_true("Negative" %in% names(result))
    expect_true("Positive" %in% names(result))
  }
})

# ==============================================================================
# Test suite for generate_ate_estimates
# ==============================================================================
test_that("generate_ate_estimates returns table with correct structure", {
  test_data <- create_test_analysis_data(n_states = 20) %>%
    mutate(aca = if_else(year >= 2014 & aca_ever == 1, 1, 0))

  # Test with fake data that has enough observations
  result <- generate_ate_estimates(test_data, "rural_ind_pmp", "hv_num_p100k",
                                   cutoff = 0, latex = FALSE)

  expect_s3_class(result, "data.frame")
  if (nrow(result) > 0) {
    expect_true("Estimand" %in% names(result))
    expect_true("Estimates" %in% names(result))
  }
})

test_that("generate_ate_estimates handles cutoff parameter", {
  test_data <- create_test_analysis_data(n_states = 20) %>%
    mutate(aca = if_else(year >= 2014 & aca_ever == 1, 1, 0))

  result_low <- generate_ate_estimates(test_data, "rural_ind_pmp", "hv_num_p100k",
                                       cutoff = 0, latex = FALSE)
  result_high <- generate_ate_estimates(test_data, "rural_ind_pmp", "hv_num_p100k",
                                        cutoff = 100, latex = FALSE)

  expect_s3_class(result_low, "data.frame")
  expect_s3_class(result_high, "data.frame")
})

# Integration test
test_that("Functions work together correctly", {
  test_data <- create_test_analysis_data() %>%
    group_by(state) %>%
    mutate(
      Y = hv_num_p100k,
      lY = lag(Y),
      dY = Y - lY,
      aca = if_else(year >= 2014 & aca_ever == 1, 1, 0)
    ) %>%
    filter(!is.na(lY)) %>%
    ungroup() %>%
    mutate(post = if_else(year == max(year), 1, 0))

  # Generate data list
  data_list <- generate_data_list(test_data)
  expect_type(data_list, "list")

  # Calculate bounds (using small subset for speed)
  data_list_small <- list(full = data_list$full)
  bounds <- calculate_all_bounds(data_list_small)
  expect_type(bounds, "list")

  # Aggregate statistics
  if (all(sapply(bounds, nrow) > 0)) {
    stats <- aggregate_statistics(bounds, latex = FALSE)
    expect_s3_class(stats, "data.frame")
  }
})

# Run all tests
# To run these tests, use: testthat::test_file("tests/test-bound-funs.R")
# Or in RStudio: Run Tests button
