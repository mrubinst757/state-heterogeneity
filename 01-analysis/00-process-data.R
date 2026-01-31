# ==============================================================================
# 00-process-data.R
# ==============================================================================
# This script processes raw data files and creates the analysis datasets.
# It loads provider-level data, merges with population data, constructs
# analysis variables, and saves both real and fake (synthetic) datasets.
# ==============================================================================

source("R/data-proc-funs.R"); library(haven); library(totalcensus)

# Reads state population data for 2009-2014 and removes rural indicator columns
# that are not needed for this analysis
population_data <- read_csv("_data/state_pop_2009_2014_long.csv") %>%
  select(-rural_ind, -pct_rural)

# Loads the provider-level CSV file, processes dates and policy indicators,
# aggregates to state-year level, merges with population data, and constructs
# all analysis variables including treatment indicators and outcome variables
analysis_data <- load_and_prep("_data/BUPHVPVD0918.csv") %>%
  construct_analysis(population_data, "hv_num_p100k")

# Save processed analysis data
write_rds(analysis_data, "_data/analysis-data.RDS")

# Create fake/synthetic data for testing ---------------------------------------
# Generates synthetic outcome data while preserving structure of real data.
# This is useful for testing and demonstration purposes without using real data.
analysis_data_fake <- analysis_data %>% 
  select(-hv_num) %>%
  mutate(hv_num_p100k = pmin(0.5, rexp(nrow(.), 10))) %>%
  group_by(state) %>%
  mutate(rural_ind_pmp = rbinom(1, 1, 0.26)) %>%
  ungroup()
  
# Save fake data
write_rds(analysis_data_fake, "_data/analysis-data-fake.RDS")