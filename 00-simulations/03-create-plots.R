source("00-simulations/R/sim-funs.R"); library(data.table)

test = simulate_data(
  num_units = 1000,
  num_time = 2,
  beta0 = 0.5,
  alpha0 = 0.5,
  beta1 = 1,
  alpha1 = 1,
  beta2 = -1.5,
  alpha2 = -1.5,
  tau1 = 1,
  tau2 = -1.5,
  sigmahet = 1,
  sdcoef = 0,
  selx = TRUE,
  mu_u = 0,
  mu_x = 0,
  c_ux = 1/4
)

plot = test$data %>%
  filter(time == 2) %>%
  select(X, matches("cate|jte|ite[12]|ite\\.A1$")) %>%
  pivot_longer(cols = matches("cate|jte|ite")) %>%
  mutate(pooled = if_else(grepl("lumped|\\.A1", name), "Lumped", "By M"),
         Estimand = case_when(
           name == "ite1" ~ "ITE: Y(1,x)-Y(0,x)",
           name == "ite2" ~ "ITE: Y(2,x)-Y(0,x)",
           name == "ite.A1" ~ "ITE: Y(M(1),x)-Y(0,x)",
           name == "jte_m1" ~ "E[Y(1,x) - Y(0, x)]",
           name == "jte_m2" ~ "E[Y(2,x) - Y(0, x)]",
           name == "cate_m1" ~ "E[Y(1) - Y(0) | X = x]",
           name == "cate_m2" ~ "E[Y(2) - Y(0) | X = x]",
           name == "cate_lumped" ~ "E[Y(M(1)) - Y(0) | X = x]",
           name == "cate_lumped_ols" ~ "OLS projection: E[Y(M(1)) - Y(0) | X = x]"
         )) %>%
  mutate(ite = if_else(grepl("ite", name), 0.2, 1)) %>%
  ggplot(aes(x = X, y = value, fill = Estimand, group = Estimand, color = Estimand,
             alpha = ite)) +
  geom_point() +
  theme_minimal() +
  facet_wrap(~pooled) +
  scale_color_brewer(palette = "Paired") +
  ylab("Value") +
  guides(alpha = "none")

ggsave("00-simulations/_plots/estimands.png", plot, height = 7, width = 11)

pwr::pwr.t2n.test(n1 = 12, n2 = 13, power = 0.8)
