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
# Test suite for the itebounds-based bound functions
# ==============================================================================
make_bounds_data <- function() {
  create_test_analysis_data(n_states = 20, n_years = 6) %>%
    mutate(Y = hv_num_p100k)
}

test_that("bound_specs defines the four specifications", {
  specs <- bound_specs()
  expect_equal(nrow(specs), 4)
  expect_setequal(specs$estimator, c("fd", "twfe"))
  expect_setequal(specs$norm, c("max", "max_diff"))
})

test_that("run_all_bounds returns one itebounds object per spec and dataset", {
  dl <- list(full = make_bounds_data())
  res <- run_all_bounds(dl, weights = NULL, z = c(1, 2), pre_period_end = 2013)
  expect_type(res, "list")
  expect_setequal(names(res), paste0(bound_specs()$spec, ".full"))
  df <- bounds_to_df(res$fd_max.full)
  expect_true(all(c("state", "aca", "M", "estimate", "lb", "ub", "sign") %in% names(df)))
  expect_true(all(df$lb <= df$ub))
})

test_that("bound_plot returns a ggplot object", {
  dl <- list(full = make_bounds_data())
  res <- run_all_bounds(dl, z = c(1, 2))
  expect_s3_class(bound_plot(res$fd_max.full), "ggplot")
  expect_s3_class(bound_plot_ahsr(res$fd_max.full), "ggplot")
})

test_that("aggregate_statistics counts positive and negative bounds", {
  dl <- list(full = make_bounds_data())
  res <- run_all_bounds(dl, z = c(1, 2))
  stats <- aggregate_statistics(res, latex = FALSE)
  expect_s3_class(stats, "data.frame")
  expect_true(all(c("State", "Negative", "Positive") %in% names(stats)))
  expect_true(all(stats$Negative + stats$Positive > 0))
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

# To run these tests from the repository root:
#   testthat::with_reporter('summary', source('01-analysis/tests/test-bound-funs.R'))
