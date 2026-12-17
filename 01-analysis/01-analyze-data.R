# ==============================================================================
# 01-analyze-data.R
# ==============================================================================
# Main analysis, built on the `itebounds` package.
# Calculates conventional ATE/CATE estimates, state-specific effect bounds,
# figures, and the cross-specification summary table.
#
# Requires: itebounds (>= 0.2.0, with the `weights` argument), dplyr, tidyr,
# purrr, ggplot2, ggnewscale, fixest, kableExtra.
# ==============================================================================

# Run from the repository root.
source("01-analysis/R/bound-funs.R")

analysis_data <- readRDS("01-analysis/_data/analysis-data-fake.RDS")  # synthetic outcomes; see README

# Subsets by mandatory PDMP pattern: full, mp00 (no PDMP), mp01 (PDMP only in
# 2014), mp11 (PDMP in both years)
data_list <- generate_data_list(analysis_data)

# State / treatment / covariate table ------------------------------------------
create_state_table(analysis_data, "rural_ind_pmp")

# Conventional ATE / CATE estimates (TWFE) -------------------------------------
generate_ate_estimates(analysis_data, "rural_ind_pmp", "hv_num_p100k")

# State-specific bounds --------------------------------------------------------
# Every specification x data subset: 2 estimators (first differences, TWFE) x
# 2 error summaries (max absolute error, Rambachan-Roth-type max change) x 4
# subsets. Unweighted comparison averages (v1) and population-weighted (v2).
bounds_v1 <- run_all_bounds(data_list, weights = NULL)
bounds_v2 <- run_all_bounds(data_list, weights = "population")

# Main figure: first differences, max absolute error, full comparison group
bound_plot(bounds_v1$fd_max.full) + paper_theme
ggsave("01-analysis/_plots/bound-plot-strat-fd-abs-full.png", height = 7, width = 11, dpi = 300)

# Population-weighted comparison averages
bound_plot(bounds_v2$fd_max.full) + paper_theme
ggsave("01-analysis/_plots/bound-plot-strat-fd-abs-full-pop-weight.png", height = 7, width = 11, dpi = 300)

# Single-panel version (AHSR / ICHPS slides)
bound_plot_ahsr(bounds_v1$fd_max.full) + paper_theme
ggsave("01-analysis/_plots/ahsr-plot.png", height = 9, width = 12, dpi = 300)

# Tipping points (smallest Z at which each state's bounds contain zero)
tipping_point(bounds_v1$fd_max.full)

# Package plot, with tipping points printed next to each interval
plot(bounds_v1$fd_max.full, show_tipping = TRUE)

# Cross-specification summary -------------------------------------------------
# For each state, in how many specifications (4 estimators/summaries x 4
# subsets) do the Z = 2 bounds exclude zero?
aggregate_statistics(bounds_v1, latex = FALSE)
aggregate_statistics(bounds_v1, latex = TRUE)
