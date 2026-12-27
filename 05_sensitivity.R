# ==============================================================================
# 05_sensitivity.R
# Sensitivity analyses requested by the reviewers:
#   S9  : proportional redistribution of ill-defined causes ("Others")
#   S10 : alternative truncation ages (75, 85, 95, 100)
#   S11 : alternative mortality smoothing (P-spline GAM; observed rates)
#   S-a : cause/age alignment used in the original submission
#   S8  : untruncated life expectancy at birth (comparison with NSO)
# ==============================================================================
source("00_config.R")
source("00_functions_lyl_vcr.R")
source("00_functions_helpers.R")

sm <- readRDS(file.path(OUT_INT, "mx_smoothed.rds"))
dc <- readRDS(file.path(OUT_INT, "deaths_by_cause.rds"))
DEF <- setdiff(CAUSES4, "Others")

# P-spline Poisson GAM for log death rates (separate infant term)
gam_mx <- function(d) {
  d <- copy(d)[, infant := as.numeric(age == 0)]
  g <- gam(deaths ~ infant + s(age, bs = "ps", k = 30), offset = log(pop),
           family = quasipoisson(), data = d, method = "REML")
  as.numeric(exp(predict(g, newdata = d) ))
}

res <- list()
for (pl in PLACES) for (sx in SEXES) {
  d  <- sm[place == pl & sex == sx][order(age)]
  W4 <- cause_matrix(dc, pl, sx, CAUSES4)
  base <- run_lyl(d$mx_smooth, sx, W4)

  # S9: ill-defined causes redistributed proportionally within age (drop column)
  W3 <- cause_matrix(dc, pl, sx, DEF)
  red <- run_lyl(d$mx_smooth, sx, W3)
  res[[length(res) + 1]] <- data.table(analysis = "S9 redistribution", variant = c("Main", "Redistributed"),
    place = pl, sex = sx,
    Communicable = c(base$lyl["Communicable"], red$lyl["Communicable"]),
    Injuries = c(base$lyl["Injuries"], red$lyl["Injuries"]),
    NCD = c(base$lyl["NCD"], red$lyl["NCD"]),
    Others = c(base$lyl["Others"], 0),
    Total = c(sum(base$lyl), sum(red$lyl)), e_trunc = c(base$e_trunc, red$e_trunc))

  # S10: truncation ages
  for (a in AGEL_SENS) {
    r <- run_lyl(d$mx_smooth, sx, W4, agel = a)
    res[[length(res) + 1]] <- data.table(analysis = "S10 truncation age", variant = as.character(a),
      place = pl, sex = sx, Communicable = r$lyl["Communicable"], Injuries = r$lyl["Injuries"],
      NCD = r$lyl["NCD"], Others = r$lyl["Others"], Total = sum(r$lyl), e_trunc = r$e_trunc)
  }

  # S11: smoothing methods
  mxg <- gam_mx(d)
  mx_obs <- d$mx
  for (v in list(list("Log-quadratic (main)", d$mx_smooth), list("P-spline GAM", mxg),
                 list("Observed rates (unsmoothed)", mx_obs))) {
    r <- run_lyl(v[[2]], sx, W4)
    res[[length(res) + 1]] <- data.table(analysis = "S11 smoothing", variant = v[[1]],
      place = pl, sex = sx, Communicable = r$lyl["Communicable"], Injuries = r$lyl["Injuries"],
      NCD = r$lyl["NCD"], Others = r$lyl["Others"], Total = sum(r$lyl), e_trunc = r$e_trunc)
  }
  sm[place == pl & sex == sx, mx_gam := mxg]

  # Alignment used in the original submission (causes at age x+1)
  r2 <- run_lyl(d$mx_smooth, sx, W4, offset = 2)
  res[[length(res) + 1]] <- data.table(analysis = "Alignment", variant = c("Corrected (age x)", "Original (age x+1)"),
    place = pl, sex = sx,
    Communicable = c(base$lyl["Communicable"], r2$lyl["Communicable"]),
    Injuries = c(base$lyl["Injuries"], r2$lyl["Injuries"]),
    NCD = c(base$lyl["NCD"], r2$lyl["NCD"]), Others = c(base$lyl["Others"], r2$lyl["Others"]),
    Total = c(sum(base$lyl), sum(r2$lyl)), e_trunc = c(base$e_trunc, r2$e_trunc))

  # S8: conventional (untruncated) life expectancy at birth, open interval 100+
  res[[length(res) + 1]] <- data.table(analysis = "S8 e0", variant = "Untruncated e0",
    place = pl, sex = sx, e_trunc = base$LT$ex[1])
}
sens <- rbindlist(res, fill = TRUE)
fwrite(sens, file.path(OUT_TAB, "sensitivity_all.csv"))
saveRDS(sm, file.path(OUT_INT, "mx_smoothed_with_gam.rds"))
print(sens[analysis != "S10 truncation age"], digits = 4)
cat("05_sensitivity.R finished\n")
