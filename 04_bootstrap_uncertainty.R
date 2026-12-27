# ==============================================================================
# 04_bootstrap_uncertainty.R
# 95% uncertainty intervals by a household (cluster) bootstrap of the census
# sample deaths. In PCMS 2021 households are the sampling units, so each
# replicate gives every sampled household with a death a Poisson(1) multiplier
# (Poisson bootstrap), which resamples households - not individual deaths - and
# keeps deaths from the same household together. For every replicate:
#   deaths by age and cause are re-aggregated -> 5q0 and 45q15 recomputed ->
#   log-quadratic model REFITTED (k re-solved) -> life table -> LYL by cause.
# Population exposure (3.2 million sampled persons) is held fixed, as its
# sampling error is negligible relative to that of the deaths.
# Intervals are the 2.5th and 97.5th percentiles of the replicate estimates.
# ==============================================================================
source("00_config.R")
source("00_functions_logquad.R")
source("00_functions_lyl_vcr.R")
source("00_functions_helpers.R")
LQ_FUNCTIONS_ONLY <- TRUE
source("02_logquad_smoothing.R")            # fit_logquad() and coefs only

rec <- readRDS(file.path(OUT_INT, "deaths_records.rds"))
dp  <- readRDS(file.path(OUT_INT, "death_pop.rds"))
DETAIL <- c("Communicable", "NCD", "Road accident", "Other accident",
            "Natural disaster", "Suicide", "Crime/murder", "Others")
hh_id <- as.integer(factor(rec$hhid)); n_hh <- max(hh_id)

one_rep <- function(b) {
  set.seed(SEED + b)
  r   <- rpois(n_hh, 1)[hh_id]
  rb  <- rec[, .(dgub, sex, age, cause4, cause_detail, w = w * r)]
  dcb <- rbind(rb[, .(deaths = sum(w)), by = .(place = dgub, sex, age, cause_detail, cause4)],
               rb[, .(deaths = sum(w)), by = .(sex, age, cause_detail, cause4)][, place := "Nepal"])
  out <- list()
  for (pl in PLACES) for (sx in SEXES) {
    d  <- dcb[place == pl & sex == sx, .(deaths = sum(deaths)), by = age]
    p  <- dp[place == pl & sex == sx][order(age)]
    deaths <- merge(p[, .(age)], d, by = "age", all.x = TRUE)[order(age)][is.na(deaths), deaths := 0]$deaths
    f  <- tryCatch(fit_logquad(deaths, p$pop, sx), error = function(e) NULL)
    if (is.null(f)) next
    W4 <- cause_matrix(dcb, pl, sx, CAUSES4)
    r4 <- run_lyl(f$mx, sx, W4)
    Wd <- cause_matrix(dcb, pl, sx, DETAIL, cause_col = "cause_detail")
    rd <- run_lyl(f$mx, sx, Wd)
    out[[paste(pl, sx)]] <- data.table(rep = b, place = pl, sex = sx,
      measure = c(CAUSES4, "Total", "e_trunc", paste0("detail:", DETAIL), "k", "Q5", "QQa"),
      value = c(r4$lyl, sum(r4$lyl), r4$e_trunc, rd$lyl, f$k, f$Q5, f$QQa))
  }
  rbindlist(out)
}

t0 <- Sys.time()
boot <- rbindlist(parallel::mclapply(seq_len(N_BOOT), one_rep,
                                     mc.cores = if (.Platform$OS.type == "windows") 1L else max(1L, min(4L, parallel::detectCores()))))
cat("Bootstrap time:", format(Sys.time() - t0), "\n")
saveRDS(boot, file.path(OUT_INT, "bootstrap_replicates.rds"))

ci <- boot[, .(n_rep = .N, boot_mean = mean(value), boot_se = sd(value),
               lo = quantile(value, 0.025), hi = quantile(value, 0.975)), by = .(place, sex, measure)]
fwrite(ci, file.path(OUT_TAB, "bootstrap_intervals.csv"))
print(ci[measure %in% c("e_trunc", "Total", CAUSES4)], digits = 4)
cat("04_bootstrap_uncertainty.R finished\n")
