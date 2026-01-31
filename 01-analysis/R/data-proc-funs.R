library(dplyr)
library(tidyr)
library(purrr)
library(magrittr)
library(lubridate)
library(broom)
library(fixest)
library(ggplot2)
library(stringr)

# ===================================
# 1. Data load & prep
# ===================================

#' Load and Prepare Data
#'
#' Loads a CSV file and prepares it for analysis by converting column names
#' to lowercase, parsing date columns, and creating binary indicators for
#' policy implementation years (ACA, CME, BHC, MP).
#'
#' @param file_path Character string specifying the path to the CSV file to load.
#'
#' @return A tibble with lowercase column names, parsed dates, and binary
#'   indicators (aca, cme, bhc, mp) indicating whether each policy was
#'   implemented by the given year.
load_and_prep <- function(file_path) {
  readr::read_csv(file_path) %>%
    set_names(tolower(names(.))) %>%
    mutate(across(ends_with("_dt"), function(x) {
      # If already a Date object, return as is
      if (inherits(x, "Date")) {
        return(x)
      }
      # Try parsing with dmy format first, then ymd if that fails
      suppressWarnings({
        parsed <- lubridate::dmy(x)
        # If all failed, try ymd format (ISO format)
        if (all(is.na(parsed)) && !all(is.na(x))) {
          parsed <- lubridate::ymd(x)
        }
        return(parsed)
      })
    })) %>%
    mutate(
      aca = year(aca_dt),
      cme = year(cme_dt),
      bhc = year(bhc_dt),
      mp  = year(mp_dt)
    ) %>%
    select(-ends_with("dt")) %>%
    mutate(across(c("aca", "cme", "bhc", "mp"),
                  ~if_else(year >= replace_na(., Inf), 1, 0))) 
}

# ===================================
# 2. Aggregation
# ===================================

#' Calculate State-Year Level Aggregates
#'
#' Aggregates provider-level data to state-year level by summing counts
#' (hv_num, rural_num) and calculating means for policy indicators (mp, aca,
#' bhc, cme). Also counts the number of providers per state-year.
#'
#' @param df A data frame containing provider-level data with columns:
#'   st_cd, year, hv, rural, mp, aca, bhc, cme.
#'
#' @return A tibble with state-year level aggregates containing columns:
#'   state, year, hv_num, rural_num, num_providers, mp, aca, bhc, cme.
state_year_means <- function(df) {
  df %>%
    group_by(st_cd, year) %>%
    summarise(hv_num = sum(hv),
              rural_num = sum(rural),
              num_providers = n(),
              mp = mean(mp),
              aca = mean(aca),
              bhc = mean(bhc),
              cme = mean(cme)) %>%
    rename(state = st_cd)
}

# ===================================
# 3. Construct analysis variables
# ===================================

#' Construct Analysis Dataset
#'
#' Constructs the final analysis dataset by aggregating state data, merging
#' with population data, creating analysis groups based on ACA and MP status,
#' and constructing outcome variables and lags.
#'
#' @param state_data A data frame containing state-level aggregated data
#'   (typically output from state_year_means()).
#' @param population_data A data frame containing state population data with
#'   columns: state, year, population.
#' @param outcome Character string specifying the name of the outcome variable
#'   to use (e.g., "hv_num_p100k").
#'
#' @return A tibble containing the analysis dataset with columns including:
#'   state, year, outcome variables (Y, lY, dY), treatment indicators
#'   (aca_ever, mp_ever, cme_ever), analysis groups, and rural indicators.
construct_analysis <- function(state_data, population_data, outcome) {
  state_data %>% 
    state_year_means() %>%
    mutate(bhc = if_else(state == "FL", 1, bhc)) %>%
    left_join(population_data, by = c("state", "year")) %>%
    filter(year <= 2014, !state %in% "NH") %>%
    group_by(state) %>%
    mutate(hv_num_p100k = 10000 * hv_num / population,
           rural_ind_pmp = if_else(rural_num[year == 2013]/num_providers[year == 2013] > 0.25, 1, 0),
           mp01 = if_else(mp[year == 2014] == 1 & mp[year == 2013] == 0, 1, 0),
           mp11 = if_else(mp[year == 2014] == 1 & mp[year == 2013] == 1, 1, 0)) %>%
    ungroup() %>%
    filter(year <= 2014) %>%
    group_by(state) %>%
    mutate(
      mp_ever  = if_else(sum(mp) > 0, 1, 0),
      cme_ever = if_else(sum(cme) > 0, 1, 0),
      aca_ever = if_else(sum(aca) > 0, 1, 0)
    ) %>%
    ungroup() %>%
    group_by(state) %>%
    mutate(
      group = case_when(
        mp_ever == 0 & aca_ever == 0 ~ "No ACA or MP",
        mp_ever == 0 & aca_ever == 1 ~ "ACA no MP",
        mp01 == 1 & aca_ever == 1 ~ "ACA, New MP",
        mp11 == 1 & aca_ever == 1 ~ "ACA, MP",
        mp01 == 1 & aca_ever == 0 ~ "No ACA, New MP",
        mp11 == 1 & aca_ever == 0 ~ "No ACA, MP"
      )
    ) %>%
    ungroup() %>%
    mutate(
      analysis_group = case_when(
        group %in% c("ACA no MP") ~ "ACA only",
        group %in% c("ACA, MP")   ~ "ACA w/ MP",
        group == "No ACA or MP"   ~ "Control"
      )
    ) %>%
    group_by(state) %>%
    mutate(
      Y     = !!sym(outcome),
      lY    = lag(Y),
      dY    = Y - lY,
      post  = if_else(year == 2014, 1, 0)
    ) %>%
    ungroup() %>%
    filter(!is.na(lY))
}
