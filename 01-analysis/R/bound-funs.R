library(dplyr)
library(tidyr)
library(purrr)
library(magrittr)
library(lubridate)
library(broom)
library(fixest)
library(ggplot2)
library(stringr)

#' Create State Table
#'
#' Creates a LaTeX-formatted table showing state characteristics including
#' Medicaid expansion status, mandatory PDMP status, and rural indicators.
#'
#' @param analysis_data A data frame containing analysis data with columns:
#'   year, group, state, and the rural indicator variable.
#' @param rural_ind Character string specifying the name of the rural indicator
#'   variable in analysis_data.
#'
#' @return A kable object formatted for LaTeX output showing state characteristics
#'   including Medicaid expansion status, mandatory PDMP status (2013 and 2014),
#'   rural indicator, and state names.
create_state_table <- function(analysis_data, rural_ind) {
  analysis_data %>%
    filter(year %in% c(2013, 2014)) %>%
    distinct(group, !!sym(rural_ind), mp01, mp11, state) %>%
    nest(cols = -c(group, !!sym(rural_ind), mp01, mp11)) %>%
    mutate(state = map(cols, ~paste0(.x$state))) %>%
    mutate(state = map_chr(state, ~paste0(.x, collapse = ", "))) %>%
    mutate(`Medicaid expansion` = if_else(grepl("^ACA", group), 1, 0),
           `Mandatory PDMP 2014` = if_else(mp01 == 1 | mp11 == 1, 1, 0),
           `Mandatory PDMP 2013` = if_else(mp11 == 1, 1, 0)) %>%
    select(`Medicaid expansion`, matches("PDMP"), Rural = !!sym(rural_ind), State = state) %>%
    arrange(-`Medicaid expansion`) %>%
    kableExtra::kable(format = "latex", booktabs = TRUE)
}

#' Insert Elements into List at Specified Positions
#'
#' Inserts elements into a list at specified positions, shifting existing
#' elements as needed. Useful for inserting NA values at specific indices
#' when some data subsets are filtered out.
#'
#' @param lst A list into which elements will be inserted.
#' @param elems A list of elements to insert (must have same length as positions).
#' @param positions Integer vector specifying positions where elements should
#'   be inserted (must be between 1 and length(lst) + length(elems)).
#'
#' @return A new list with elements inserted at the specified positions.
insert_into_list <- function(lst, elems, positions) {
  stopifnot(length(elems) == length(positions))
  n_old <- length(lst)
  n_new <- n_old + length(elems)

  # check range
  if (any(positions < 1 | positions > n_new)) {
    stop("Positions must be between 1 and length(lst) + length(elems)")
  }

  # prepare index map
  ord <- order(positions)
  positions <- positions[ord]
  elems <- elems[ord]

  result <- vector("list", n_new)

  # which indices are reserved for new elements
  new_locs <- positions
  old_locs <- setdiff(seq_len(n_new), new_locs)

  result[new_locs] <- elems
  result[old_locs] <- lst

  result
}

#' Generate Average Treatment Effect (ATE) Estimates
#'
#' Calculates ATE estimates using fixed effects regression models across
#' multiple data subsets defined by rural status and mandatory PDMP status.
#' Estimates are computed using fixest::feols with state and year fixed effects.
#'
#' @param analysis_data A data frame containing analysis data with columns:
#'   state, year, aca_ever, mp11, mp01, and the outcome variable.
#' @param rural_var Character string specifying the name of the rural indicator
#'   variable in analysis_data.
#' @param outcome Character string specifying the name of the outcome variable
#'   to use in the regression model.
#' @param cutoff Numeric threshold for minimum number of treated and control
#'   units required to estimate a model (default: 0).
#' @param latex Logical indicating whether to format output as LaTeX table
#'   (default: TRUE).
#'
#' @return A tibble or kable object containing ATE estimates, standard errors,
#'   and confidence intervals for multiple estimands stratified by rural status
#'   and PDMP status.
generate_ate_estimates <- function(analysis_data, rural_var, outcome, cutoff = 0, latex = TRUE) {
  analysis_data = analysis_data %>%
    rename(rural_ind = !!sym(rural_var))

  analysis_data.r1 = filter(analysis_data, rural_ind == 1)
  analysis_data.r0 = filter(analysis_data, rural_ind == 0)
  data_mp00 = filter(analysis_data, mp11 == 0 & mp01 == 0) # No MP ever
  data_mp00.r1 = filter(analysis_data, mp11 == 0 & mp01 == 0 & rural_ind == 1)
  data_mp00.r0 = filter(analysis_data, mp11 == 0 & mp01 == 0 & rural_ind == 0)
  data_mp11 = filter(analysis_data, mp11 == 1 & mp01 == 0) # MP >= 2013
  data_mp11.r1 = filter(analysis_data, mp11 == 1 & mp01 == 0 & rural_ind == 1) # MP >= 2013
  data_mp11.r0 = filter(analysis_data, mp11 == 1 & mp01 == 0 & rural_ind == 0) # MP >= 2013
  data_mp01 = filter(analysis_data, mp11 == 0 & mp01 == 1) # MP >= 2014
  data_mp01.r1 = filter(analysis_data, mp11 == 0 & mp01 == 1 & rural_ind == 1) # MP >= 2014
  data_mp01.r0 = filter(analysis_data, mp11 == 0 & mp01 == 1 & rural_ind == 0) # MP >= 2014

  data_list = list(analysis_data, analysis_data.r0, analysis_data.r1,
                   data_mp00, data_mp00.r0, data_mp00.r1,
                   data_mp11, data_mp11.r0, data_mp11.r1,
                   data_mp01, data_mp01.r0, data_mp01.r1)

  num_tx = map_dbl(data_list,
                   ~nrow(filter(.x, aca_ever == 1, year == 2014)))
  num_ct = map_dbl(data_list,
                   ~nrow(filter(.x, aca_ever == 0, year == 2014)))

  data_list_final = data_list[num_tx > cutoff & num_ct > cutoff]

  na_indices = grep(TRUE, (num_tx <= cutoff | num_ct <= cutoff))

  formula = paste0(outcome, "~ aca | state + year")

  mods = map(data_list_final, ~fixest::feols(as.formula(formula),
                                      .x,
                                      cluster = "state"))

  estimates = map(mods, coef)
  se_ests   = map(mods, ~sqrt(vcov(.x)))

  estimates = unlist(insert_into_list(estimates, rep(list(NA), length(na_indices)), na_indices))
  se_ests   = unlist(insert_into_list(se_ests, rep(list(NA), length(na_indices)), na_indices))

  res = tibble(
    estimand = c(
      "E[Y(1)-Y(0) | A = 1]",
      "E[Y(1)-Y(0) | A = 1, R = 0]",
      "E[Y(1)-Y(0) | A = 1, R = 1]",
      "E[Y(10)-Y(00) | A = 1, M1 = 0, M0 = 0]",
      "E[Y(10)-Y(00) | A = 1, M1 = 0, M0 = 0, R = 0]",
      "E[Y(10)-Y(00) | A = 1, M1 = 0, M0 = 0, R = 1]",
      "E[Y(11)-Y(01) | A = 1, M1 = 1, M0 = 1]",
      "E[Y(11)-Y(01) | A = 1, M1 = 1, M0 = 1, R = 0]",
      "E[Y(11)-Y(01) | A = 1, M1 = 1, M0 = 1, R = 1]",
      "E[Y(11)-Y(01) | A = 1, M1 = 1, M0 = 0]",
      "E[Y(11)-Y(01) | A = 1, M1 = 1, M0 = 0, R = 0]",
      "E[Y(11)-Y(01) | A = 1, M1 = 1, M0 = 0, R = 1]"
    ),
    N = num_tx + num_ct,
    NT = num_tx,
    estimates = estimates,
    se.ests   = se_ests,
    lci = estimates - 1.96 * se.ests,
    uci = estimates + 1.96 * se.ests
  ) %>%
    set_names(c("Estimand", "Total N", "Treated N", "Estimates", "Std Error", "Lower 95% CI", "Upper 95% CI")) %>%
    mutate_if(is.numeric, round, 3) %>%
    mutate(across(any_of(c("Std Error", "Lower 95% CI", "Upper 95% CI")),
                  ~ case_when(.data[["Std Error"]] == 0 ~ NA_real_,
                              TRUE ~ .)))
  if(latex) res = kableExtra::kable(res, format = "latex", booktabs = TRUE)
  res
}

# ===================================
# 4. Model running with multiple specs
# ===================================

#' Calculate State-Specific Treatment Effect Estimates
#'
#' Estimates treatment effects for each state using either OLS or two-way
#' fixed effects (TWFE) methods. For each state, compares it against all
#' states with opposite treatment status.
#'
#' @param data A data frame containing state-level panel data with columns:
#'   state, year, aca_ever, dY, Y, and rural indicator variables.
#' @param method Character string specifying estimation method: "ols" for
#'   year-by-year OLS regression on change outcomes, or "twfe" for two-way
#'   fixed effects regression (default: "ols").
#'
#' @return A tibble containing state-specific treatment effect estimates with
#'   columns: state, year, estimate, aca (treatment indicator), and covariates
#'   (rural indicators, cme_ever, mp_ever, mp).
state_estimates <- function(data,
                            method = c("ols", "twfe")) {

  method <- match.arg(method)

  treat_states    <- unique(data$state[data$aca_ever == 1])
  control_states  <- unique(data$state[data$aca_ever == 0])

  run_ols_by_year <- function(df) {
    df %>%
      nest(data = -year) %>%
      mutate(mod = map(data, ~lm(dY ~ aca_ever, data = .x)),
             tidy_mod = map(mod, broom::tidy)) %>%
      mutate(year = as.numeric(year)) %>%
      select(year, tidy_mod) %>%
      unnest(tidy_mod)
  }

  run_twfe <- function(df) {
    feols(Y ~ i(year, aca_ever, ref = "2013") | state + year, data = df) %>%
      broom::tidy() %>%
      mutate(year = as.numeric(stringr::str_extract(term, "\\d{4}")))
  }

  results <- list()

    # Treated states
    tx <- map(treat_states, function(st) {
      dat <- data %>% filter(state %in% c(st, control_states))

      if (method == "ols") {
        run_ols_by_year(dat) %>%
          mutate(state = st,
                 aca = 1) %>%
          filter(term == "aca_ever")
      } else {
        run_twfe(dat) %>%
          mutate(state = st,
                 aca = 1) %>%
          mutate(year  = as.numeric(stringr::str_extract(term, "\\d{4}")))
      }
    })

    # Control states
    ct <- map(control_states, function(st) {
      dat <- data %>% filter(state %in% c(st, treat_states))

      if (method == "ols") {
        dat <- mutate(dat, aca_ever = if_else(state == st, 0, 1))
        run_ols_by_year(dat) %>% mutate(state = st, aca = 0) %>% filter(term == "aca_ever")
      } else {
        run_twfe(dat) %>%
          mutate(state = st, aca = 0) %>%
          mutate(year  = as.numeric(stringr::str_extract(term, "\\d{4}")))
      }
    })

  bind_rows(tx, ct) %>%
    left_join(data %>%
                select(state, year, aca = aca_ever, matches("rural"), cme_ever, mp_ever, mp),
              by = c("state", "year", "aca")) %>%
    select(-std.error, -statistic, -p.value)
}

# =====================================
# 5. Bounds calculation with separate M
# =====================================

#' Calculate Bounds for Treatment Effect Estimates
#'
#' Calculates bounds for individual treatment effect estimates using sensitivity
#' analysis methods. Supports different methods for calculating cdelta (maximum
#' pre-treatment variation) and allows separate sensitivity parameters (M) for
#' treated and control groups.
#'
#' @param model_df A data frame containing model estimates with columns:
#'   state, year, dataset, estimate, and aca (treatment indicator).
#' @param method Character string specifying estimation method: "ols" or "twfe"
#'   (default: "ols"). Affects bias correction calculation.
#' @param cdelta_method Character string specifying how to calculate cdelta:
#'   "max_abs" for maximum absolute pre-treatment estimate, or "max_diff" for
#'   maximum absolute difference between consecutive pre-treatment estimates
#'   (default: "max_abs").
#' @param M_treat Numeric vector of sensitivity parameters for treated group
#'   (default: 2). Multiple values create multiple bound calculations.
#' @param M_control Numeric vector of sensitivity parameters for control group
#'   (default: 2). Must have same length as M_treat.
#'
#' @return A tibble containing bound calculations with columns: state, year,
#'   dataset, estimate, cdelta, M, lb (lower bound), ub (upper bound), and
#'   optionally bias_final (for OLS with max_diff method).
calculate_bounds <- function(model_df,
                             method = c("ols", "twfe"),
                             cdelta_method = c("max_abs", "max_diff"),
                             M_treat = 2, M_control = 2) {

  cdelta_method <- match.arg(cdelta_method)
  method <- match.arg(method)

  # Create post column first before checking
  model_df <- model_df %>%
    mutate(post = if_else(year == 2014, 1, 0))

  # Check number of pre-treatment periods
  num_pretx <- length(unique(model_df$year[model_df$post == 0]))

  if (num_pretx == 1 & cdelta_method == "max_diff") {
    warning("Not enough pre-treatment data for max_diff; switching cdelta_method to max_abs")
    cdelta_method = "max_abs"
  }

  model_df <- model_df %>%
    group_by(state, dataset) %>%
    mutate(
      cdelta = if (cdelta_method == "max_abs") {
        max(abs(estimate[post == 0]), na.rm = TRUE)
      } else {
        max(abs(estimate[post == 0] - lag(estimate[post == 0])), na.rm = TRUE)
      }
    )
  res = list()
  if (method == "ols" & cdelta_method == "max_diff") {
    for (i in seq_along(M_treat)) {
      res[[i]] <- model_df %>%
        mutate(
          bias_final = estimate[year == max(year[post == 0])]
        ) %>%
        ungroup() %>%
        filter(year == 2014) %>%
        mutate(M = if_else(aca == 1, M_control[i], M_treat[i])) %>%
        mutate(lb = estimate - bias_final - M * cdelta,
               ub = estimate - bias_final + M * cdelta)
    }
  } else {
    for (i in seq_along(M_treat)) {
      res[[i]] <- model_df %>%
        ungroup() %>%
        filter(year == 2014) %>%
        mutate(M = if_else(aca == 1, M_control[i], M_treat[i])) %>%
        mutate(lb = estimate - M * cdelta,
               ub = estimate + M * cdelta)
    }
  }
  res %>%
    exec(rbind, !!!.)
}

# ===================================
# 6. Bound plotting
# ===================================

#' Create Bound Plot
#'
#' Creates a horizontal bar plot showing treatment effect bounds for each state,
#' faceted by a categorical variable. Points are colored by sensitivity parameter
#' (M) and lines are colored by sign of the bounds (positive, negative, or unclear).
#'
#' @param data A data frame containing bound calculations with columns:
#'   state, M, lb, ub, and the facet variable.
#' @param facet_var Character string specifying the name of the variable to
#'   use for faceting the plot.
#' @param cat_labels Named character vector providing labels for the facet
#'   variable categories (e.g., c("1" = "Expansion", "0" = "Non-expansion")).
#'
#' @return A ggplot object showing state-specific bounds with faceting.
bound_plot <- function(data, facet_var, cat_labels) {
  facet_formula <- reformulate(facet_var)
  mapping <- setNames(list(cat_labels), facet_var)

  data %>%
    group_by(state, !!sym(facet_var)) %>%
    mutate(Sign = case_when(
      ub[M==2] < 0 ~ "Negative",
      lb[M==2] > 0 ~ "Positive",
      TRUE   ~ "Unclear"
    )) %>%
    ungroup() %>%
    arrange(!!sym(facet_var), -M, -ub) %>%
    mutate(Z = factor(M)) %>%
    tidyr::pivot_longer(lb:ub) %>%
    ggplot(aes(x = state, y = value, group = state)) +
    geom_point(aes(color = Z)) +
    scale_color_manual(values = c("1" = "lightblue", "1.5" = "blue", "2" = "darkblue")) +
    ggnewscale::new_scale_color() +
    geom_line(aes(color = Sign), linewidth = 1.1) +
    scale_color_manual(values = c(
      "Negative" = "firebrick",
      "Positive" = "forestgreen",
      "Unclear" = "grey50"
    )) +
    theme_minimal() +
    coord_flip() +
    geom_hline(yintercept = 0) +
    xlab("") +
    ylab("State specific bounds") +
    facet_wrap(facet_var, scales = "free",
               labeller = do.call(labeller, mapping))
}

#' Calculate All Bounds Across Multiple Specifications
#'
#' Calculates bounds for all combinations of estimation methods (OLS, TWFE)
#' and cdelta calculation methods (max_abs, max_diff) across multiple data
#' subsets. This is a convenience function that runs the full bounds analysis
#' pipeline.
#'
#' @param data_list A named list of data frames, each containing analysis data
#'   for different subsets (e.g., full data, mp00, mp01, mp11 subsets).
#'
#' @return A named list containing four tibbles:
#'   \item{ols_bounds_diff}{OLS estimates with max_diff cdelta method}
#'   \item{ols_bounds_abs}{OLS estimates with max_abs cdelta method}
#'   \item{twfe_bounds_diff}{TWFE estimates with max_diff cdelta method}
#'   \item{twfe_bounds_abs}{TWFE estimates with max_abs cdelta method}
calculate_all_bounds <- function(data_list,
                                 M_treat = c(1, 1.5, 2),
                                 M_control = c(1, 1.5, 2)) {
  # OLS Estimates across specs
  data_names = names(data_list)

  ols_est <- map(data_list,
                 ~state_estimates(data = .x, method = "ols")) %>%
    map2(data_names, ~mutate(.x, dataset = .y)) %>%
    exec(rbind, !!!.)

  # TWFE Estimates across specs
  twfe_est <- map(data_list,
                  ~state_estimates(data = .x, method = "twfe")) %>%
    map2(data_names, ~mutate(.x, dataset = .y)) %>%
    exec(rbind, !!!.)

  # Bounds with different M for treated vs control
  ols_bounds_diff <- calculate_bounds(
    ols_est,
    method = "ols",
    cdelta_method = "max_diff",
    M_treat = M_treat,
    M_control = M_control
  )

  ols_bounds_abs <- calculate_bounds(
    ols_est,
    cdelta_method = "max_abs",
    M_treat = M_treat,
    M_control = M_control
  )

  twfe_bounds_abs <- calculate_bounds(
    twfe_est,
    method = "twfe",
    cdelta_method = "max_abs",
    M_treat = M_treat,
    M_control = M_control
  )

  twfe_bounds_diff <- calculate_bounds(
    twfe_est,
    method = "twfe",
    cdelta_method = "max_diff",
    M_treat = M_treat,
    M_control = M_control
  )

  list(
    ols_bounds_diff = ols_bounds_diff,
    ols_bounds_abs = ols_bounds_abs,
    twfe_bounds_diff = twfe_bounds_diff,
    twfe_bounds_abs = twfe_bounds_abs
  )
}

#' Generate Data List for Bounds Analysis
#'
#' Creates a list of data subsets filtered by mandatory PDMP (MP) status
#' patterns. Used to analyze treatment effects under different MP regimes.
#'
#' @param analysis_data A data frame containing analysis data with columns:
#'   mp11 (MP in both 2013 and 2014) and mp01 (MP only in 2014).
#'
#' @return A named list containing four data frames:
#'   \item{full}{Complete analysis data}
#'   \item{mp00}{States with no MP in either year}
#'   \item{mp01}{States with MP only in 2014}
#'   \item{mp11}{States with MP in both 2013 and 2014}
generate_data_list <- function(analysis_data) {
  list(
    analysis_data,
    filter(analysis_data, mp11 == 0 & mp01 == 0),
    filter(analysis_data, mp11 == 0 & mp01 == 1),
    filter(analysis_data, mp11 == 1 & mp01 == 0)
  ) %>%
    set_names(c("full", "mp00", "mp01", "mp11"))
}

#' Aggregate Statistics Across Bound Specifications
#'
#' Aggregates bound statistics across different estimation methods and bound
#' calculation methods. Counts how many specifications show positive or negative
#' effects for each state.
#'
#' @param bound_list A named list containing bound calculation results, typically
#'   output from calculate_all_bounds(). Should contain elements: ols_bounds_diff,
#'   ols_bounds_abs, twfe_bounds_diff, twfe_bounds_abs.
#' @param latex Logical indicating whether to format output as LaTeX table
#'   (default: TRUE).
#'
#' @return A tibble or kable object summarizing, for each state, the number of
#'   specifications showing positive effects and the number showing negative
#'   effects (using M=2 bounds).
aggregate_statistics <- function(bound_list, m_value = 2, latex = TRUE) {
  res = map2(bound_list,
             c("fd", "twfe", "fe", "twfe"), ~mutate(.x, estimation_method = .y)) %>%
    map2(c("abs", "abs", "fd", "fd"), ~mutate(.x, bound_method = .y)) %>%
    map(~select(.x, -matches("bias_final"))) %>%
    exec(rbind, !!!.) %>%
    mutate(comparison_group = if_else(grepl("full", dataset), "full", "stratified")) %>%
    filter(year == 2014) %>%
    group_by(estimation_method, bound_method, comparison_group, state) %>%
    filter(M == m_value) %>%
    mutate(negative = if_else(ub < 0, 1, 0),
           positive = if_else(lb > 0, 1, 0)) %>%
    group_by(State = state) %>%
    summarize(Negative = sum(negative),
              Positive = sum(positive)) %>%
    arrange(-Negative, -Positive) %>%
    filter(Positive > 0 | Negative > 0)
  if (latex) res = kableExtra::kable(res, format = "latex", booktabs = TRUE)
  res
}
