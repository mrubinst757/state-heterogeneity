library(tidyverse); library(latex2exp)
source("00-simulations/R/sim-funs.R")

test = readRDS("00-simulations/_output/simulation-results-all.rds")

sdcoef = gsub("sdcoef", "", stringr::str_extract(names(test), "sdcoef[0]?\\.?[0-9]?[0-9]?"))

m_fun = if_else(grepl("max", names(test)), "max", "mean")

res_1 = map(test,
          ~proc_res(.x %>% exec(rbind, !!!.)) %>% t() %>%
            as.data.frame() %>%
            rownames_to_column())

res_2 = map(test,
            ~proc_res(.x %>% exec(rbind, !!!.), c("ite_var", "A")) %>% t() %>%
              as.data.frame() %>%
              rownames_to_column())

resp_1 = map2(res_1, rep(c(50, 25, 15), 4), ~.x %>%
              filter(rowname %in% c("ite_captured_star",
                                    "ite_captured_starx",
                                    "cate_captured",
                                    "ite_captured",
                                    "ite_capturedx",
                                    "ite_rejected",
                                    "ite_rejectedx",
                                    "ite_rejected_star",
                                    "ite_rejected_starx",
                                    "cate_rejected",
                                    "ite_rejected_sign_correct",
                                    "itex_rejected_sign_correct",
                                    "ite_rejected_star_sign_correct",
                                    "itex_rejected_star_sign_correct",
                                    "cate_rejected_sign_correct")) %>%
                mutate(n = .y)) %>%
  map2(sdcoef, ~mutate(.x, sdcoef = .y)) %>%
  map2(m_fun, ~mutate(.x, m_fun = .y)) %>%
  exec(rbind, !!!.) %>%
  pivot_longer(matches("V\\d{1}")) %>%
  mutate(Estimand = if_else(grepl("ite", rowname), "ITE", "CATE"),
         Statistic = case_when(
           grepl("rejected$|rejectedx$|rejected_star$|rejected_starx$", rowname) ~ "Power",
           grepl("captur", rowname) ~ "Coverage",
           grepl("correct$", rowname) ~ "Power and sign"
         ),
         name = case_when(
           name == "V1" ~ "Y(1) = Y(M(1))"
         ),
         Estimator = case_when(
           grepl("dx$|itex_rejected_sign", rowname) ~ "ITE: tau(x)",
           grepl("star$|ite_rejected_star_sign", rowname) ~ "ITE: tau*",
           grepl("starx$|itex_rejected_star_sign", rowname) ~ "ITE: tau(x)*",
           grepl("cate", rowname) ~ "CATE: OLS",
           TRUE ~ "ITE: tau"
         )) %>%
  mutate(value = as.numeric(value))

resp_2 = map2(res_2, rep(c(50, 25, 15), 4), ~.x %>%
                filter(rowname %in% c("ite_captured_star",
                                      "ite_captured_starx",
                                      "cate_captured",
                                      "ite_captured",
                                      "ite_capturedx",
                                      "ite_rejected",
                                      "ite_rejectedx",
                                      "ite_rejected_star",
                                      "ite_rejected_starx",
                                      "cate_rejected",
                                      "ite_rejected_sign_correct",
                                      "itex_rejected_sign_correct",
                                      "ite_rejected_star_sign_correct",
                                      "itex_rejected_star_sign_correct",
                                      "cate_rejected_sign_correct")) %>%
                mutate(n = .y)) %>%
  map2(sdcoef, ~mutate(.x, sdcoef = .y)) %>%
  map2(m_fun, ~mutate(.x, m_fun = .y)) %>%
  exec(rbind, !!!.) %>%
  pivot_longer(matches("V\\d{1}")) %>%
  mutate(Estimand = if_else(grepl("ite", rowname), "ITE", "CATE"),
         Statistic = case_when(
           grepl("rejected$|rejectedx$|rejected_star$|rejected_starx$", rowname) ~ "Power",
           grepl("captur", rowname) ~ "Coverage",
           grepl("correct$", rowname) ~ "Power and sign"
         ),
         treatment = if_else(name == "V1", "A = 0","A = 1"),
         name = case_when(
           name %in% c("V1", "V2") ~ "Y(1) = Y(M(1))"
         ),
         Estimator = case_when(
           grepl("dx$|itex_rejected_sign", rowname) ~ "ITE: tau(x)",
           grepl("star$|ite_rejected_star_sign", rowname) ~ "ITE: tau*",
           grepl("starx$|itex_rejected_star_sign", rowname) ~ "ITE: tau(x)*",
           grepl("cate", rowname) ~ "CATE: OLS",
           TRUE ~ "ITE: tau"
         )) %>%
  mutate(value = as.numeric(value))

plot1 = resp_1 %>%
  mutate(n = paste0("n = ", n)) %>%
  filter(sdcoef == "0", m_fun == "mean", Statistic != "Power") %>%
  ggplot(aes(x = Statistic, y = value, fill = Estimator)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  facet_grid(~n) +
  ylab("") + xlab("") +
  scale_fill_manual(values = c("firebrick", "darkblue", "skyblue", "lightblue", "green"))

plot2 = resp_2 %>%
  filter(!grepl("tau\\(x\\)", Estimator)) %>%
  mutate(n = paste0("n = ", n)) %>%
  filter(!grepl("\\*", Estimator)) %>%
  filter(sdcoef == "0", Statistic != "Power", m_fun == "mean") %>%
  mutate(tx = case_when(
    treatment == "A = 1" ~ "Treated Group",
    treatment == "A = 0" ~ "Untreated Group"
  )) %>%
  mutate(Estimator = paste0(Estimator, ", \n ", tx),
         Estimator = factor(Estimator, levels = c("CATE: OLS, \n Untreated Group",
                                        "CATE: OLS, \n Treated Group",
                                        "ITE: tau, \n Untreated Group",
                                        "ITE: tau, \n Treated Group"))) %>%
  ggplot(aes(x = Statistic, y = value, fill = Estimator)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  facet_grid(~n) +
  ylab("") + xlab("") +
  scale_fill_brewer(palette = "Paired")

plot3 = resp_2 %>%
  filter(!grepl("tau\\(x\\)", Estimator)) %>%
  mutate(n = paste0("n = ", n)) %>%
  filter(grepl("\\*|CATE", Estimator)) %>%
  filter(sdcoef == "0", m_fun == "mean", name == "Y(1) = Y(M(1))", Statistic != "Power") %>%
  mutate(tx = case_when(
    treatment == "A = 1" ~ "Treated Group",
    treatment == "A = 0" ~ "Untreated Group"
  )) %>%
  mutate(Estimator = paste0(Estimator, ", \n ", tx),
         Estimator = factor(Estimator, levels = c("CATE: OLS, \n Untreated Group",
                                                  "CATE: OLS, \n Treated Group",
                                                  "ITE: tau*, \n Untreated Group",
                                                  "ITE: tau*, \n Treated Group"))) %>%
  ggplot(aes(x = Statistic, y = value, fill = Estimator)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  facet_grid(~n) +
  ylab("") + xlab("") +
  scale_fill_brewer(palette = "Paired")

plot4_data = resp_2 %>%
  mutate(n = paste0("n = ", n)) %>%
  filter(sdcoef == "0", m_fun == "mean", name == "Y(1) = Y(M(1))", Statistic != "Power") %>%
  mutate(tx = case_when(
    treatment == "A = 1" ~ "Treated Group",
    treatment == "A = 0" ~ "Untreated Group"
  )) %>%
  mutate(Estimator = paste0(Estimator, ", \n ", tx),
         Estimator = factor(Estimator, levels = c("CATE: OLS, \n Untreated Group",
                                                  "CATE: OLS, \n Treated Group",
                                                  "ITE: tau*, \n Untreated Group",
                                                  "ITE: tau*, \n Treated Group",
                                                  "ITE: tau, \n Untreated Group",
                                                  "ITE: tau, \n Treated Group",
                                                  "ITE: tau(x), \n Untreated Group",
                                                  "ITE: tau(x), \n Treated Group",
                                                  "ITE: tau(x)*, \n Untreated Group",
                                                  "ITE: tau(x)*, \n Treated Group")))

plot4 = plot4_data %>%
  ggplot(aes(x = Statistic, y = value, fill = Estimator)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  facet_grid(~n) +
  ylab("") + xlab("") +
  scale_fill_brewer(palette = "Paired")

ggsave(plot1, filename = "00-simulations/_plots/sim-res-agg.png", height = 7, width = 10)
ggsave(plot2, filename = "00-simulations/_plots/sim-res-p1.png", height = 7, width = 10)
ggsave(plot3, filename = "00-simulations/_plots/sim-res-p2.png", height = 7, width = 10)
ggsave(plot4, filename = "00-simulations/_plots/sim-res-all.png", height = 7, width = 10)

plot4_data %>%
  dplyr::select(-sdcoef, -name, -m_fun, -Estimand) %>%
  mutate(Estimator = stringr::str_replace_all(Estimator, ",\\s*.*", ""),
         n = as.numeric(stringr::str_replace_all(n, "n = ", ""))) %>%
  dplyr::select(Estimator, `Tx Group` = treatment, Statistic, n, value) %>%
  pivot_wider(names_from = c(`Tx Group`, n), values_from = value) %>%
  dplyr::select(Estimator, Statistic, `A = 1_50`, `A = 1_25`, `A = 1_15`, `A = 0_50`, `A = 0_25`, `A = 0_15`) %>%
  kableExtra::kable(col.names = c("Estimator", "Statistic", rep(c("N = 50", "N = 25", "N = 15"), 2)),
                    format = "latex", digits = 3, booktabs = TRUE) %>%
  kableExtra::add_header_above(header = c(" " = 2, "Treatment" = 3, "Control" = 3))

################################################################################
####################### extract simulation parameters ##########################
################################################################################

parameters = simulate_data(num_units = 50,
                           num_time = 2,
                           beta0 = 0.5,
                           beta1 = 1,
                           beta2 = -1.5,
                           alpha0 = 0.5,
                           alpha1 = 1,
                           alpha2 = -1.5,
                           tau1 = 1,
                           tau2 = -1.5,
                           sigmahet = 0,
                           mu_x = 0,
                           mu_u = 0)
