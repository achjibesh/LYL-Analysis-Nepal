# ==============================================================================
# 02_logquad_smoothing.R
# Smooths age-specific death rates with the log-quadratic model (Wilmoth et al.
# 2012), fitted separately by place of residence and sex using two inputs:
#   5q0  : under-five probability of death (1q0 from m0 with Coale-Demeny a0;
#          4q1 from the grouped 4m1 with Coale-Demeny 4a1)
#   45q15: adult probability of death, 1 - exp(-5 * sum of 5mx, ages 15-59)
# k is solved by root-finding so that the model reproduces the observed 45q15
# given 5q0 ("Case 3a" in Wilmoth et al.). Single-year rates come from the
# authors' spline function mxfun().
# ==============================================================================
source("00_config.R")
source("00_functions_logquad.R")

# Coefficient array [age group, coefficient, sex] as in Wilmoth et al.
tmp1  <- read.csv(COEF_FILE)
ages.5x1 <- c("0", "1-4", paste(seq(5, 105, 5), seq(9, 109, 5), sep = "-"), "110+")
tmp2  <- array(c(as.matrix(tmp1[, 3:6])), dim = c(24, 3, 4),
               dimnames = list(ages.5x1, c("Female", "Male", "Total"), c("ax", "bx", "cx", "vx")))
coefs <- aperm(tmp2, c(1, 3, 2))

# ---- Model inputs from (observed or bootstrapped) deaths and exposure ----------
logquad_inputs <- function(deaths, pop, sex) {
  # deaths, pop: vectors for single ages 0..AGE_OPEN
  age <- 0:AGE_OPEN
  m0  <- deaths[age == 0] / pop[age == 0]
  a0  <- coale.demeny.a0(m0, sex)
  q0  <- m0 / (1 + (1 - a0) * m0)
  m14 <- sum(deaths[age %in% 1:4]) / sum(pop[age %in% 1:4])
  a41 <- coale.demeny.4a1(m0, sex)
  q14 <- 4 * m14 / (1 + (4 - a41) * m14)
  m5  <- sapply(seq(15, 55, 5), function(x) sum(deaths[age %in% x:(x + 4)]) / sum(pop[age %in% x:(x + 4)]))
  c(Q5 = 1 - (1 - q0) * (1 - q14), QQa = 1 - exp(-5 * sum(m5)))
}

# ---- Fit one stratum: returns k, e0 and smoothed single-year rates 0..AGE_OPEN ---
fit_logquad <- function(deaths, pop, sex) {
  inp <- logquad_inputs(deaths, pop, sex)
  fit <- lthat.any2.logquad(coefs, sex, Q5 = unname(inp["Q5"]), QQa = unname(inp["QQa"]))
  list(Q5 = unname(inp["Q5"]), QQa = unname(inp["QQa"]), k = fit$k, e0_model = fit$e0,
       mx = unname(fit$mx1x1[as.character(0:AGE_OPEN)]))
}

if (!exists("LQ_FUNCTIONS_ONLY")) {   # skipped when sourced by 04 for its functions
  death_pop <- readRDS(file.path(OUT_INT, "death_pop.rds"))
  fits <- list(); params <- list()
  for (pl in PLACES) for (sx in SEXES) {
    dp <- death_pop[place == pl & sex == sx][order(age)]
    f  <- fit_logquad(dp$deaths, dp$pop, sx)
    fits[[paste(pl, sx)]] <- data.table(place = pl, sex = sx, age = 0:AGE_OPEN,
                                        deaths = dp$deaths, pop = dp$pop, mx = dp$mx, mx_smooth = f$mx)
    params[[paste(pl, sx)]] <- data.table(place = pl, sex = sx, Q5 = f$Q5, QQa = f$QQa, k = f$k)
  }
  sm <- rbindlist(fits); par <- rbindlist(params)

  # ---- Goodness of fit (Table S6) --------------------------------------------------
  cond_q <- function(m, from, to) 1 - exp(-sum(m[(from:to) + 1]))   # single-year rates
  gof <- sm[, {
    ok <- age %in% 1:94 & deaths > 0
    .(rmse_log_mx = sqrt(mean((log(mx[ok]) - log(mx_smooth[ok]))^2)),
      obs_20q60 = cond_q(mx, 60, 79), fit_20q60 = cond_q(mx_smooth, 60, 79),
      obs_15q80 = cond_q(mx, 80, 94), fit_15q80 = cond_q(mx_smooth, 80, 94),
      obs_15q15 = cond_q(mx, 15, 29), fit_15q15 = cond_q(mx_smooth, 15, 29))
  }, by = .(place, sex)]
  tabS6 <- merge(par, gof, by = c("place", "sex"))
  fwrite(tabS6, file.path(OUT_TAB, "TableS6_logquad_inputs_fit.csv"))
  saveRDS(sm, file.path(OUT_INT, "mx_smoothed.rds"))
  fwrite(sm, file.path(OUT_TAB, "mx_observed_smoothed.csv"))
  print(tabS6, digits = 4)
  cat("02_logquad_smoothing.R finished\n")
}
