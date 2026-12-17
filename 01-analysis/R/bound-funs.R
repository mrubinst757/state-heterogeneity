# ==============================================================================
# bound-funs.R
# ==============================================================================
# Helper functions for the application, rebuilt on top of the `itebounds`
# package. The bound calculations themselves (comparison-group estimates,
# placebo errors, sensitivity parameters) are done by itebounds::did_bounds();
# this file only contains
#   * the descriptive table and the conventional (TWFE) ATE/CATE table, which
#     are unrelated to the bounds and are carried over unchanged,
#   * a thin wrapper that runs all specifications of the paper, and
#   * the plotting / aggregation code, working on did_bounds() output.
#
# Correspondence with the earlier implementation (replaced; see git history):
#   state_estimates("ols") + calculate_bounds("max_abs")  -> estimator = "fd",   norm = "max"
#   state_estimates("ols") + calculate_bounds("max_diff") -> estimator = "fd",   norm = "max_diff"
#   state_estimates("twfe") + calculate_bounds("max_abs") -> estimator = "twfe", norm = "max"
#   state_estimates("twfe") + calculate_bounds("max_diff")-> estimator = "twfe", norm = "max_diff"
#   weight_by_population = TRUE                           -> weights = "population"
# (verified to agree to machine precision with the earlier implementation)
# ==============================================================================

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(fixest)
library(itebounds)

# ------------------------------------------------------------------------------
# Descriptive table and conventional estimates (unchanged)
# ------------------------------------------------------------------------------

#' Create State Table
#'
#' LaTeX table of state characteristics: Medicaid expansion, mandatory PDMP
#' status (2013 and 2014), rural indicator, and the states in each cell.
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

#' Insert elements into a list at given positions (used for NA placeholders)
insert_into_list <- function(lst, elems, positions) {
  stopifnot(length(elems) == length(positions))
  n_new <- length(lst) + length(elems)
  if (any(positions < 1 | positions > n_new)) {
    stop("Positions must be between 1 and length(lst) + length(elems)")
  }
  ord <- order(positions)
  positions <- positions[ord]
  elems <- elems[ord]
  result <- vector("list", n_new)
  result[positions] <- elems
  result[setdiff(seq_len(n_new), positions)] <- lst
  result
}

#' Average and conditional (TWFE) effect estimates
#'
#' Two-way fixed-effects estimates of the ATE and of CATEs stratified by rural
#' status and mandatory-PDMP status, with state-clustered standard errors.
generate_ate_estimates <- function(analysis_data, rural_var, outcome, cutoff = 0, latex = TRUE) {
  analysis_data = analysis_data %>%
    rename(rural_ind = !!sym(rural_var))

  analysis_data.r1 = filter(analysis_data, rural_ind == 1)
  analysis_data.r0 = filter(analysis_data, rural_ind == 0)
  data_mp00 = filter(analysis_data, mp11 == 0 & mp01 == 0) # No MP ever
  data_mp00.r1 = filter(analysis_data, mp11 == 0 & mp01 == 0 & rural_ind == 1)
  data_mp00.r0 = filter(analysis_data, mp11 == 0 & mp01 == 0 & rural_ind == 0)
  data_mp11 = filter(analysis_data, mp11 == 1 & mp01 == 0) # MP >= 2013
  data_mp11.r1 = filter(analysis_data, mp11 == 1 & mp01 == 0 & rural_ind == 1)
  data_mp11.r0 = filter(analysis_data, mp11 == 1 & mp01 == 0 & rural_ind == 0)
  data_mp01 = filter(analysis_data, mp11 == 0 & mp01 == 1) # MP >= 2014
  data_mp01.r1 = filter(analysis_data, mp11 == 0 & mp01 == 1 & rural_ind == 1)
  data_mp01.r0 = filter(analysis_data, mp11 == 0 & mp01 == 1 & rural_ind == 0)

  data_list = list(analysis_data, analysis_data.r0, analysis_data.r1,
                   data_mp00, data_mp00.r0, data_mp00.r1,
                   data_mp11, data_mp11.r0, data_mp11.r1,
                   data_mp01, data_mp01.r0, data_mp01.r1)

  num_tx = map_dbl(data_list, ~nrow(filter(.x, aca_ever == 1, year == 2014)))
  num_ct = map_dbl(data_list, ~nrow(filter(.x, aca_ever == 0, year == 2014)))

  data_list_final = data_list[num_tx > cutoff & num_ct > cutoff]
  na_indices = grep(TRUE, (num_tx <= cutoff | num_ct <= cutoff))

  formula = paste0(outcome, "~ aca | state + year")
  mods = map(data_list_final, ~fixest::feols(as.formula(formula), .x, cluster = "state"))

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
  if (latex) res = kableExtra::kable(res, format = "latex", booktabs = TRUE)
  res
}

# ------------------------------------------------------------------------------
# State-specific bounds (itebounds)
# ------------------------------------------------------------------------------

#' Data subsets by mandatory-PDMP pattern
generate_data_list <- function(analysis_data) {
  list(
    full = analysis_data,
    mp00 = filter(analysis_data, mp11 == 0 & mp01 == 0),
    mp01 = filter(analysis_data, mp11 == 0 & mp01 == 1),
    mp11 = filter(analysis_data, mp11 == 1 & mp01 == 0)
  )
}

#' The four specifications of the paper
#'
#' estimator: "fd" (first differences; the earlier "ols") or "twfe";
#' norm: "max" (largest absolute pre-treatment error; the earlier "max_abs") or
#' "max_diff" (Rambachan-Roth-type, largest pre-treatment change).
bound_specs <- function() {
  tibble::tribble(
    ~spec,        ~estimator, ~norm,
    "fd_max",      "fd",       "max",
    "fd_max_diff", "fd",       "max_diff",
    "twfe_max",    "twfe",     "max",
    "twfe_max_diff", "twfe",   "max_diff"
  )
}

#' Run every specification on every data subset
#'
#' @param data_list Named list of data frames (see [generate_data_list()]).
#' @param weights `NULL` or the name of a weight column (e.g. "population").
#' @param z Sensitivity parameters (same for treated and control states).
#'
#' @return A named list (names `"<spec>.<dataset>"`) of `itebounds` objects.
run_all_bounds <- function(data_list, weights = NULL, z = c(1, 1.5, 2),
                           pre_period_end = 2013) {
  specs <- bound_specs()
  grid <- tidyr::expand_grid(spec = seq_len(nrow(specs)), dataset = names(data_list))
  res <- pmap(grid, function(spec, dataset) {
    did_bounds(data_list[[dataset]],
               unit = "state", time = "year", outcome = "Y", treatment = "aca_ever",
               pre_period_end = pre_period_end,
               estimator = specs$estimator[spec], norm = specs$norm[spec],
               z_treated = z, z_control = z, weights = weights)
  })
  names(res) <- paste(specs$spec[grid$spec], grid$dataset, sep = ".")
  res
}

#' Long data frame of bounds, one row per state and Z, for plotting
bounds_to_df <- function(res) {
  as.data.frame(res) %>%
    transmute(state = unit, aca = if_else(group == "treated", 1, 0),
              M = z, estimate, lb = lower, ub = upper, sign)
}

#' Bound plot: dots at each Z, line coloured by the sign of the largest-Z bounds
#'
#' @param res An `itebounds` object (one specification, one dataset).
#' @param cat_labels Labels of the facets, e.g. c("1" = "Expansion", "0" = "Non-expansion").
bound_plot <- function(res, cat_labels = c("1" = "Expansion", "0" = "Non-expansion")) {
  bounds_to_df(res) %>%
    group_by(state, aca) %>%
    mutate(Sign = case_when(
      ub[M == max(M)] < 0 ~ "Negative",
      lb[M == max(M)] > 0 ~ "Positive",
      TRUE ~ "Unclear"
    )) %>%
    ungroup() %>%
    arrange(aca, -M, -ub) %>%
    mutate(Z = factor(M)) %>%
    tidyr::pivot_longer(lb:ub) %>%
    ggplot(aes(x = state, y = value, group = state)) +
    geom_point(aes(color = Z)) +
    scale_color_manual(values = c("1" = "lightblue", "1.5" = "blue", "2" = "darkblue")) +
    ggnewscale::new_scale_color() +
    geom_line(aes(color = Sign), linewidth = 1.1) +
    scale_color_manual(values = c(Negative = "firebrick", Positive = "forestgreen",
                                  Unclear = "grey50")) +
    theme_minimal() +
    coord_flip() +
    geom_hline(yintercept = 0) +
    xlab("") +
    ylab("State specific bounds") +
    facet_wrap("aca", scales = "free", labeller = labeller(aca = cat_labels))
}

#' Single-panel bound plot (largest Z only), states ordered by sign and lower bound
bound_plot_ahsr <- function(res) {
  bounds_to_df(res) %>%
    filter(M == max(M)) %>%
    mutate(Sign = case_when(ub < 0 ~ "Negative", lb > 0 ~ "Positive", TRUE ~ "Unclear"),
           Sign = factor(Sign, levels = c("Unclear", "Positive", "Negative"))) %>%
    group_by(Sign) %>%
    arrange(-lb) %>%
    mutate(state = factor(state, levels = state)) %>%
    ungroup() %>%
    tidyr::pivot_longer(lb:ub) %>%
    ggplot(aes(x = state, y = value, group = state)) +
    geom_point() +
    geom_line(aes(color = Sign), linewidth = 1.1) +
    scale_color_manual(values = c(Negative = "firebrick", Positive = "forestgreen",
                                  Unclear = "grey50")) +
    theme_minimal() +
    coord_flip() +
    geom_hline(yintercept = 0) +
    xlab("") +
    ylab("State specific bounds")
}

#' Count, for each state, in how many specifications the bounds are sign-conclusive
#'
#' Uses the bounds at the largest sensitivity parameter (Z = 2 by default) for
#' every specification and data subset in `bound_list`.
aggregate_statistics <- function(bound_list, latex = TRUE) {
  res <- sign_counts(bound_list) %>%
    transmute(State = unit, Negative = negative, Positive = positive) %>%
    arrange(-Negative, -Positive) %>%
    filter(Positive > 0 | Negative > 0)
  if (latex) res <- kableExtra::kable(res, format = "latex", booktabs = TRUE)
  res
}

# Larger text for presentation-ready figures
paper_theme <- theme(
  plot.title    = element_text(size = 18, face = "bold"),
  plot.subtitle = element_text(size = 14),
  axis.title    = element_text(size = 16),
  axis.text     = element_text(size = 14),
  legend.title  = element_text(size = 15),
  legend.text   = element_text(size = 14),
  strip.text    = element_text(size = 15, face = "bold")
)
