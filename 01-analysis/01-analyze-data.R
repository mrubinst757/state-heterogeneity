# ==============================================================================
# 01-analyze-data.R
# ==============================================================================
# This script performs the main analysis: calculates ATE estimates, computes
# individual treatment effect bounds, creates visualizations, and generates
# summary statistics tables.
# ==============================================================================

# Load helper functions
source("01-analysis/R/bound-funs.R")

# Load processed analysis data
analysis_data <- readRDS("01-analysis/_data/analysis-data-fake.RDS")

# Generate data list for bounds analysis --------------------------------------
# Creates subsets of data filtered by mandatory PDMP (MP) status patterns:
# full, mp00 (no MP), mp01 (MP only in 2014), mp11 (MP in both years)
data_list <- generate_data_list(analysis_data)

# Create state / treatment / covariate table -----------------------------------
# Generates a LaTeX table showing state characteristics including Medicaid
# expansion status, mandatory PDMP status, and rural indicators
create_state_table(analysis_data, "rural_ind_pmp")

# Create ATE estimate tables ---------------------------------------------------
# Calculates average treatment effect (ATE) estimates using fixed effects
# regression across multiple data subsets (by rural status and MP status).
# Returns estimates, standard errors, and confidence intervals.
generate_ate_estimates(analysis_data, "rural_ind_pmp", "hv_num_p100k")

# Calculate ITE bounds ---------------------------------------------------------
# Computes bounds for individual treatment effects (ITE) using sensitivity
# analysis. Calculates bounds for all combinations of:
# - Estimation methods: OLS and TWFE
# - Cdelta methods: max_abs and max_diff
# - Data subsets: full, mp00, mp01, mp11
bounds_v2 <- calculate_all_bounds(data_list, M_treat = 0, M_control = 0)

# Create bound plot ------------------------------------------------------------
# Generates a visualization showing state-specific treatment effect bounds,
# faceted by Medicaid expansion status (ACA). Points colored by sensitivity
# parameter (M) and lines colored by sign of bounds.
plot2 = bound_plot(filter(bounds_v2$ols_bounds_abs, dataset == "full"), "aca", c("1" = "Expansion", "0" = "Non-expansion"))

# Save plot
ggsave("_plots/bound-plot-strat-fd-abs-full.png", height = 7, width = 11)

# Aggregated statistics --------------------------------------------------------
# Summarizes bound results across all specifications, counting how many
# specifications show positive or negative effects for each state.
# First generates a data frame version, then LaTeX table version.
aggregate_statistics(bounds, latex = FALSE)
aggregate_statistics(bounds, latex = TRUE)

