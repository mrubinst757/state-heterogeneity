library(MASS); library(tidyverse)

#' Simulate Panel Data with Treatment Effects
#'
#' Generates synthetic panel data for simulation studies involving treatment effects.
#' Creates unit-level covariates, treatment assignments, and outcomes over multiple
#' time periods with heterogeneous treatment effects.
#'
#' @param num_units Integer. Number of units (e.g., individuals, states) in the panel.
#' @param num_time Integer. Number of time periods in the panel.
#' @param beta0 Numeric. Baseline coefficient for covariate X.
#' @param beta1 Numeric. Coefficient for X in treatment level 1.
#' @param beta2 Numeric. Coefficient for X in treatment level 2.
#' @param alpha0 Numeric. Baseline coefficient for unobserved confounder U.
#' @param alpha1 Numeric. Coefficient for U in treatment level 1.
#' @param alpha2 Numeric. Coefficient for U in treatment level 2.
#' @param tau1 Numeric. Average treatment effect for treatment level 1.
#' @param tau2 Numeric. Average treatment effect for treatment level 2.
#' @param mu_x Numeric. Mean of covariate X. Default is 0.
#' @param mu_u Numeric. Mean of unobserved confounder U. Default is 0.
#' @param c_ux Numeric. Correlation between U and X. Default is 1/8.
#' @param sigmahet Numeric. Scale parameter for heteroskedastic error terms. Default is 0.
#' @param sdcoef Numeric. Standard deviation for time-varying coefficients. Default is 0.
#' @param selx Logical. If TRUE, treatment assignment depends on X. Default is TRUE.
#'
#' @return A list containing:
#'   \item{data}{A data.table with panel data including outcomes, treatment indicators, covariates, and various treatment effect measures.}
#'   \item{catex_beta1}{Numeric. Conditional average treatment effect coefficient for beta1.}
#'   \item{catex_beta2}{Numeric. Conditional average treatment effect coefficient for beta2.}
#'   \item{catex_tau1}{Numeric. Conditional average treatment effect for tau1.}
#'   \item{catex_tau2}{Numeric. Conditional average treatment effect for tau2.}
#'   \item{ols_param}{Named numeric vector. Population OLS parameters.}
#'   \item{prob_k}{Named numeric vector. Probabilities of treatment levels (pk0, pk1, pk2).}
simulate_data <- function(num_units,
                          num_time,
                          beta0,
                          beta1,
                          beta2,
                          alpha0,
                          alpha1,
                          alpha2,
                          tau1,
                          tau2,
                          mu_x = 0,
                          mu_u = 0,
                          c_ux = 1/8,
                          sigmahet = 0,
                          sdcoef = 0,
                          selx = TRUE) {

  delta_t = rnorm(num_time)
  beta0_t = rnorm(num_time, beta0, sdcoef)
  beta1_t = rnorm(num_time, beta1, sdcoef)
  beta2_t = rnorm(num_time, beta2, sdcoef)

  # Step 1: Draw unit-level means (same as before)
  Sigma <- matrix(c(1, c_ux, c_ux, 1), 2, 2)
  Z <- mvrnorm(num_units, c(mu_x, mu_u), Sigma)

  # Step 2: Expand to all unit–time combinations
  data <- expand_grid(unit = 1:num_units, time = 1:num_time)

  a <- qnorm(2/3) * sqrt(2)  # adjust so pk’s close to 1/3
  b <- qnorm(1/2) * sqrt(2)  # adjust so pk’s close to 1/3

  unit_tbl <- tibble(id = 1:num_units,
                     X = Z[,1],
                     U = Z[,2],
                     A = rbinom(num_units, 1, if(selx) pnorm(a + X) else 2/3),
                     K1 = rbinom(num_units, 1, pnorm(b + X)) + 1,
                     K  = A*K1)

  # Step 3: Generate conditional variables vectorized
  data <- data %>%
    mutate(
      delta = rep(delta_t, num_units),
      beta0t = rep(beta0_t, num_units),
      beta1t = rep(beta1_t, num_units),
      beta2t = rep(beta2_t, num_units),
      id = rep(1:num_units, each = num_time)
    ) %>%
    left_join(unit_tbl, by = "id")

  phi  <- function(x) dnorm(x, mean = mu_x, sd = 1)

  pi.a1  <- function(x) if(selx) pnorm(a + x) else 2/3
  pi2.a1 <- function(x) pnorm(b + x)
  pi2    <- function(x) pnorm(b + x) * pi.a1(x)
  pi1    <- function(x) 1 - (1 - pi.a1(x)) - pi2(x)

  den1  <- integrate(function(x) pi1(x) * phi(x),  -Inf, Inf)$value
  den2  <- integrate(function(x) pi2(x) * phi(x),  -Inf, Inf)$value

  pk1 = den1; pk2 = den2; pk0 = 1-pk1-pk2

  data = data %>%
    group_by(id) %>%
    mutate(K  = K[time == max(time)],
           K1 = K1[time == max(time)],
           A  = A[time == max(time)]) %>%
    ungroup() %>%
    mutate(selx = selx,
           pa1x = if_else(selx, pnorm(a + X), 2/3),
           pk0x = 1 - pa1x,
           pk2x.a1 = pnorm(b + X),
           pk2x = pk2x.a1 * pa1x,
           pk1x = 1 - pk0x - pk2x) %>%
    mutate(eps0 = rexp(nrow(.), 1) - 1,
           eps1 = sigmahet*(rexp(nrow(.), 1.5) - 2/3),
           eps2 = sigmahet*(rexp(nrow(.), 1.5) - 2/3),
           Y0X = delta + alpha0*U + beta0t*X + eps0,
           Y1X = Y0X + (tau1 + alpha1*U + beta1t*X + eps1)*(time == max(time)),
           Y2X = Y0X + (tau2 + alpha2*U + beta2t*X + eps2)*(time == max(time)),
           Y   = (K == 0) * Y0X + (K == 1) * Y1X + (K == 2) * Y2X,
           ite1  = Y1X - Y0X,
           ite2  = Y2X - Y0X,
           Y.A1  = (K1 == 1) * Y1X + (K1 == 2) * Y2X,
           ite.A1 = Y.A1 - Y0X,
           jte_m1 = tau1 + alpha1*mu_u + beta1t*X,
           jte_m2 = tau2 + alpha2*mu_u + beta2t*X,
           cate_m1 = (tau1 + alpha1*(mu_u - c_ux*mu_x) + X*(beta1+alpha1*c_ux)),
           cate_m2 = (tau2 + alpha2*(mu_u - c_ux*mu_x) + X*(beta2+alpha2*c_ux)),
           cate_lumped =  cate_m1*(1-pk2x.a1) + cate_m2*pk2x.a1,
           K = factor(K))

  data.table::setDT(data)

  data[, dY := Y - shift(Y), by = unit]
  data[, dY0 := Y0X - shift(Y0X), by = unit]
  data[, dY1 := Y1X - shift(Y1X), by = unit]
  data[, dY2 := Y2X - shift(Y2X), by = unit]
  data[, dY.A1 := Y.A1 - shift(Y.A1), by = unit]

  pK_given_A1 <- function(k, x) {if(k==2) pnorm(b + x) else 1 - pnorm(b + x) }

  E11  <- 1
  EA  <- integrate(function(x) pi.a1(x) * phi(x), -Inf, Inf, rel.tol = 1e-9)$value
  EX  <- integrate(function(x) x * phi(x), -Inf, Inf, rel.tol = 1e-9)$value
  EX2 <- integrate(function(x) x^2 * phi(x), -Inf, Inf, rel.tol = 1e-9)$value
  EAX <- integrate(function(x) x * pi.a1(x) * phi(x), -Inf, Inf, rel.tol = 1e-9)$value
  EAX2<- integrate(function(x) x^2 * pi.a1(x) * phi(x), -Inf, Inf, rel.tol = 1e-9)$value

  E_ZZ <- rbind(
    c(E11,   EA,    EX,      EAX),      # intercept orthogonalized
    c(EA,    EA,    EAX,     EAX),   # Cov(A,A)=Var(A), Cov(A,X)=Cov(A,AX)
    c(EX,    EAX,   EX2,    EAX2),  # Cov(X,X)=Var(X)
    c(EAX,   EAX,   EAX2,   EAX2)    # Cov(AX,AX)
  )

  fEDY0 <- function(x) {
    EY_0  <- delta_t[num_time-1] + alpha0*(mu_u - c_ux*mu_x) + (beta0_t[num_time-1] + c_ux * alpha0)*x
    EY_K0 <- delta_t[num_time] + alpha0*(mu_u - c_ux*mu_x) + (beta0_t[num_time] + c_ux * alpha0)*x
    EDY0  <- EY_K0 - EY_0
    EDY0
  }

  fEDY1 <- function(x) {
    EY_0  <- delta_t[num_time-1] + alpha0*(mu_u - c_ux*mu_x) + (beta0_t[num_time-1] + c_ux * alpha0)*x
    EY_K0 <- delta_t[num_time] + alpha0*(mu_u - c_ux*mu_x) + (beta0_t[num_time] + c_ux * alpha0)*x
    EY_K1 <- EY_K0 + (tau1 + alpha1*(mu_u - c_ux*mu_x) + (beta1_t[num_time] + c_ux * alpha1)*x)
    EY_K2 <- EY_K0 + (tau2 + alpha2*(mu_u - c_ux*mu_x) + (beta2_t[num_time] + c_ux * alpha2)*x)
    EDY1 <- (1-pnorm(b + x))*(EY_K1 - EY_0) + pnorm(b + x)*(EY_K2 - EY_0)
    EDY1
  }

  fEDY <- function(x) {
    EDY <- pi.a1(x)*fEDY1(x) + (1-pi.a1(x))*fEDY0(x)
    EDY
  }

  EDY <- integrate(function(x) fEDY(x) * phi(x), -Inf, Inf, rel.tol = 1e-9)$value
  EAY  <- integrate(function(x) pi.a1(x) * fEDY1(x) * phi(x), -Inf, Inf, rel.tol = 1e-9)$value
  EXY  <- integrate(function(x) x * ((1 - pi.a1(x)) * fEDY0(x) +
                                       pi.a1(x) * fEDY1(x)) * phi(x),    -Inf, Inf, rel.tol = 1e-9)$value
  EAXY <- integrate(function(x) x * pi.a1(x) * fEDY1(x) * phi(x), -Inf, Inf, rel.tol = 1e-9)$value

  E_ZY   <- c(EDY, EAY, EXY, EAXY)

  b_pop <- solve(E_ZZ, E_ZY)

  names(b_pop) <- c("(Intercept)", "A", "X", "A:X")

  data = mutate(data, cate_lumped_ols = b_pop["A"] + b_pop["A:X"]*X)

  res = list(data = data,
             catex_beta1 = beta1,
             catex_beta2 = beta2,
             catex_tau1 = tau1,
             catex_tau2 = tau2,
             ols_param = b_pop,
             prob_k = c("pk0" = pk0, "pk1" = pk1, "pk2" = pk2))

  res
}

#' Calculate Individual Treatment Effects
#'
#' Estimates individual treatment effects (ITEs) using difference-in-differences methods.
#' Supports both standard DiD and DiD with covariate adjustment (DiD-X).
#'
#' @param lm_data Data frame. Panel data containing at minimum: id, A (treatment indicator),
#'   Y (outcome), lY (lagged outcome), dY (first difference), and X (covariate).
#' @param method Character vector. Methods to use: "DiD" for standard difference-in-differences,
#'   "DiD-X" for DiD with covariate adjustment. Can specify both. Default is c("DiD", "DiD-X").
#'
#' @return Data frame. Original data with added columns:
#'   \item{cahat}{Numeric. Counterfactual outcome estimate from DiD method (if "DiD" in method).}
#'   \item{itehat}{Numeric. Individual treatment effect estimate from DiD method (if "DiD" in method).}
#'   \item{cahatx}{Numeric. Counterfactual outcome estimate from DiD-X method (if "DiD-X" in method).}
#'   \item{itehatx}{Numeric. Individual treatment effect estimate from DiD-X method (if "DiD-X" in method).}
calculate_ite <- function(lm_data, method = c("DiD", "DiD-X")) {
  ids = lm_data$id
  A   = lm_data$A
  C   = 1-A

  if ("DiD" %in% method) {
    mean_dY0 = coef(lm(dY~1, filter(lm_data, A == 0)))[1]
    mean_dY1 = coef(lm(dY~1, filter(lm_data, A == 1)))[1]

    lm_data$cahat  = lm_data$lY + A*mean_dY0 + (1-A)*mean_dY1
    lm_data$itehat = A*(lm_data$Y - lm_data$cahat) + (1-A)*(lm_data$cahat - lm_data$Y)
  }
  if ("DiD-X" %in% method) {
    mod = lm(dY ~ A + X + A:X, lm_data)
    lm_data$cahatx  = lm_data$lY + predict(mod, mutate(lm_data, A = C))
    lm_data$itehatx = A*(lm_data$Y - lm_data$cahatx) + (1-A)*(lm_data$cahatx - lm_data$Y)
  }
  lm_data
}

#' Simulate Individual Treatment Effect Bounds
#'
#' Runs multiple simulations to calculate bounds on individual treatment effects.
#' For each simulation, generates data, estimates ITEs using DiD methods, and computes
#' bounds with coverage statistics.
#'
#' @param num_units Integer. Number of units in each simulation.
#' @param num_time Integer. Number of time periods in each simulation.
#' @param num_simulations Integer or vector. Number of simulations to run. If vector,
#'   runs simulations for each element.
#' @param alpha Numeric. Coefficient for unobserved confounder U in treatment effects.
#' @param beta Numeric. Coefficient for covariate X in treatment effects.
#' @param tau Numeric. Average treatment effect.
#' @param sigmahet Numeric. Scale parameter for heteroskedastic errors. Default is 0.
#' @param M1 Numeric. Multiplier for treatment group bound calculations. Default is 1.
#' @param M0 Numeric. Multiplier for control group bound calculations. Default is 1.
#' @param gamma_scale Numeric. Scaling factor for treatment level 2 effects relative to level 1.
#'   Default is 1.
#' @param alpha0 Numeric. Baseline coefficient for U. Default is 0.5.
#' @param beta0 Numeric. Baseline coefficient for X. Default is 0.5.
#' @param m_fun Function. Function to aggregate residuals across time periods (e.g., max, mean).
#'   Default is max.
#' @param sdcoef Numeric. Standard deviation for time-varying coefficients. Default is 0.
#'
#' @return List. Each element corresponds to one simulation and contains a data frame with:
#'   \item{ub, lb}{Upper and lower bounds from DiD method.}
#'   \item{ubx, lbx}{Upper and lower bounds from DiD-X method.}
#'   \item{ite_captured, ite_capturedx}{Binary indicators for whether true ITE is within bounds.}
#'   \item{ite_rejected, ite_rejectedx}{Binary indicators for whether bounds exclude zero.}
#'   \item{cate_captured}{Binary indicator for whether true ITE is within CATE confidence interval.}
#'   \item{ite_sign_correct, itex_sign_correct}{Binary indicators for correct sign of ITE estimate.}
#'   And various other diagnostic and evaluation metrics.
simulate_ite_bounds <- function(num_units,
                                num_time,
                                num_simulations,
                                alpha,
                                beta,
                                tau,
                                sigmahet = 0,
                                M1 = 1,
                                M0 = 1,
                                gamma_scale = 1,
                                alpha0 = 0.5,
                                beta0  = 0.5,
                                m_fun = max,
                                sdcoef = 0) {

  final = list()
  for (s in 1:num_simulations) {
    d1 = d2 = d0 = 0
    while (d0 < 2 | d1 < 2 | d2 < 2) {
      data = simulate_data(num_units = num_units,
                           num_time = num_time,
                           beta0 = beta0,
                           alpha0 = alpha0,
                           beta1 = beta,
                           beta2 = beta*gamma_scale,
                           alpha1 = alpha,
                           alpha2 = alpha*gamma_scale,
                           tau1 = tau,
                           tau2 = tau*gamma_scale,
                           sigmahet = sigmahet,
                           sdcoef = sdcoef)$data

      max_time = max(data$time)
      d0 = sum(data$K[data$time == max_time]==0)
      d1 = sum(data$K[data$time == max_time]==1)
      d2 = sum(data$K[data$time == max_time]==2)
    }

    ite_vars = grep("ite\\.A", names(data), value = TRUE)

    time_seq = rev(sort(unique(data$time)))

    kvals = as.numeric(as.character(sort(unique(data$K))))
    kvals = kvals[kvals != 0]

    res = list()
    index = 1

    for (time_period in time_seq[-length(time_seq)]) {
      lm_data = filter(data, time %in% c(time_period, time_period - 1)) %>%
        arrange(id, time) %>%
        group_by(id) %>%
        mutate(lY = lag(Y),
               dY = Y - lY) %>%
        ungroup() %>%
        filter(time == max(time))

      form = "dY ~ A + X + A:X"
      mod = lm(as.formula(form), lm_data)
      covmat = sandwich::vcovHC(mod, "HC1")[c("A", "A:X"), c("A", "A:X")]

      lm_data$catehat = cbind(1, lm_data$X) %*% coef(mod)[c("A", "A:X")]
      lm_data$cate_se = sqrt(diag(cbind(1, lm_data$X) %*% covmat %*% t(cbind(1, lm_data$X))))

      lm_data = calculate_ite(lm_data, method = c("DiD", "DiD-X"))

      res[[index]] = lm_data
      index = index + 1
    }

    tauhat = map(res[-1], ~calculate_ite(.x, c("DiD", "DiD-X")) %>%
                   mutate(resid = Y - cahat,
                          residx = Y - cahatx)) %>%
      exec(rbind, !!!.) %>%
      group_by(id) %>%
      summarize(tauhat = m_fun(abs(resid)),
                tauhatx = m_fun(abs(residx)))

    final_data = res[[1]] %>%
      left_join(tauhat)

    cf_vars = grep("Y\\.A", names(final_data), value = TRUE)

    ite_res = list()

    for (k in seq_along(ite_vars)) {
      itevar = ite_vars[k]
      cfvar  = cf_vars[k]

      t_star_did  = abs(final_data[[cfvar]]*(1-final_data$A) +
                          final_data[["Y0X"]]*final_data$A - final_data[["cahat"]]) + 1e-5

      t_star_didx = abs(final_data[[cfvar]]*(1-final_data$A) +
                          final_data[["Y0X"]]*final_data$A - final_data[["cahatx"]]) + 1e-5

      ite_res[[k]] = final_data %>%
        ungroup() %>%
        mutate(ub = A*(Y - (cahat - M0*tauhat)) + (1-A)*(cahat + M1*tauhat - Y),
               lb = A*(Y - (cahat + M0*tauhat)) + (1-A)*(cahat - M1*tauhat - Y),
               ubx = A*(Y - (cahatx - M0*tauhatx)) + (1-A)*(cahatx + M1*tauhatx - Y),
               lbx = A*(Y - (cahatx + M0*tauhatx)) + (1-A)*(cahatx - M1*tauhatx - Y),
               cate_lower_ci = catehat - 1.96*cate_se,
               cate_upper_ci = catehat + 1.96*cate_se,
               itehat = A*(Y - cahat) + (1-A)*(cahat - Y),
               itehatx = A*(Y - cahatx) + (1-A)*(cahatx - Y),
               ub_star = A*(Y - (cahat - t_star_did)) + (1-A)*(cahat + t_star_did - Y),
               lb_star = A*(Y - (cahat + t_star_did)) + (1-A)*(cahat - t_star_did - Y),
               ub_starx = A*(Y - (cahatx - t_star_didx)) + (1-A)*(cahatx + t_star_didx - Y),
               lb_starx = A*(Y - (cahatx + t_star_didx)) + (1-A)*(cahatx - t_star_didx - Y),
               ite_captured = if_else(lb < !!sym(itevar) & ub > !!sym(itevar), 1, 0),
               ite_capturedx = if_else(lbx < !!sym(itevar) & ubx > !!sym(itevar), 1, 0),
               ite_captured_star = if_else(lb_star < !!sym(itevar) & ub_star > !!sym(itevar), 1, 0),
               ite_captured_starx = if_else(lb_starx < !!sym(itevar) & ub_starx > !!sym(itevar), 1, 0),
               cate_captured = if_else(cate_lower_ci < !!sym(itevar) & cate_upper_ci > !!sym(itevar), 1, 0),
               ite_rejected = if_else(lb > 0 | ub < 0, 1, 0),
               ite_rejectedx = if_else(lbx > 0 | ubx < 0, 1, 0),
               ite_rejected_star = if_else(lb_star > 0 | ub_star < 0, 1, 0),
               ite_rejected_starx = if_else(lb_starx > 0 | ub_starx < 0, 1, 0),
               cate_rejected = if_else(cate_lower_ci > 0 | cate_upper_ci < 0, 1, 0),
               ite_sign_correct = if_else(sign(!!sym(itevar)) == sign(itehat), 1, 0),
               itex_sign_correct = if_else(sign(!!sym(itevar)) == sign(itehatx), 1, 0),
               cate_sign_correct = if_else(sign(!!sym(itevar)) == sign(catehat), 1, 0)) %>%
        mutate(
          ite_rejected_sign_correct  = if_else(ite_rejected & ite_sign_correct, 1, 0),
          itex_rejected_sign_correct = if_else(ite_rejectedx & itex_sign_correct, 1, 0),
          ite_rejected_star_sign_correct  = if_else(ite_rejected_star  & ite_sign_correct, 1, 0),
          itex_rejected_star_sign_correct = if_else(ite_rejected_starx & itex_sign_correct, 1, 0),
          cate_rejected_sign_correct = if_else(cate_rejected & cate_sign_correct, 1, 0)
        )
    }
    final[[s]] = map2(ite_res, ite_vars, ~mutate(.x, ite_var = .y)) %>%
      exec(rbind, !!!.)
  }
  final
}

#' Process Simulation Results
#'
#' Aggregates simulation results by computing mean capture and rejection rates
#' across simulations, grouped by specified variables.
#'
#' @param res_df Data frame. Results from simulation studies, typically from
#'   \code{simulate_ite_bounds} after binding into a single data frame.
#' @param grp_vars Character vector. Variable names to group by when summarizing.
#'   Default is "ite_var".
#'
#' @return Data frame. Summarized results with mean capture and rejection rates
#'   for each group. Includes all columns matching "captured" or "rejected" patterns.
proc_res <- function(res_df, grp_vars = "ite_var") {
  res_df %>%
    group_by(across(any_of(grp_vars))) %>%
    summarize(across(matches("captured|rejected"), mean))
}

