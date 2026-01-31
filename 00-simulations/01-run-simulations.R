source("00-simulations/R/sim-funs.R")
library(data.table)

################################################################################
############################ simulate bounds ###################################
################################################################################
arg_df = expand.grid(
  num_units = c(50, 25, 15),
  sdcoef = c(0, 0.25),
  m_fun_name = c("max", "mean"),
  stringsAsFactors = FALSE
) %>%
  as_tibble() %>%
  rowwise() %>%
  mutate(
    m_fun = list(get(m_fun_name)),
    name  = paste0("N", num_units, "_sdcoef", sdcoef, "_", m_fun_name)
  ) %>%
  ungroup() %>%
  select(num_units, sdcoef, m_fun, everything())

test = arg_df %>%
  pmap(~simulate_ite_bounds(num_units = ..1,
                           num_time = 10,
                           num_simulations = 1000,
                           alpha = 1,
                           beta = 1,
                           tau = 1,
                           gamma_scale = -1.5,
                           M1 = 2,
                           M0 = 2,
                           sigmahet = 1,
                           sdcoef = ..2,
                           m_fun = ..3)) %>%
  set_names(arg_df$name)

saveRDS(test, "00-simulations/_output/simulation-results-all.rds")

