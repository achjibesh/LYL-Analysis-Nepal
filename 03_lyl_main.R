# ==============================================================================
# 03_lyl_main.R
# Truncated life expectancy (0-95) and cause-specific life years lost (LYL)
# before age 95 by place of residence and sex (point estimates).
# Uses Prof. Canudas-Romo's LifeTableMx(), RxiMatrix() and LostYears2()
# unchanged. Corrections relative to the original submission code:
#   (1) each place of residence uses its own smoothed death rates and its own
#       cause-of-death counts (the original loop used national rates for all);
#   (2) cause-of-death proportions at age x are matched with life-table deaths
#       at age x (the original code used row x+1, i.e. causes at age x+1);
#   (3) ages without any deaths in a stratum take the national cause
#       distribution for that sex and age (instead of adding 1 death per cell).
# ==============================================================================
source("00_config.R")
source("00_functions_lyl_vcr.R")
source("00_functions_helpers.R")

sm <- readRDS(file.path(OUT_INT, "mx_smoothed.rds"))
dc <- readRDS(file.path(OUT_INT, "deaths_by_cause.rds"))
DETAIL <- c("Communicable", "NCD", "Road accident", "Other accident",
            "Natural disaster", "Suicide", "Crime/murder", "Others")

main <- list(); by_age <- list(); detail <- list(); lts <- list()
for (pl in PLACES) for (sx in SEXES) {
  mx <- sm[place == pl & sex == sx][order(age)]$mx_smooth
  W4 <- cause_matrix(dc, pl, sx, CAUSES4)
  r  <- run_lyl(mx, sx, W4)
  main[[paste(pl, sx)]] <- data.table(place = pl, sex = sx, measure = c(CAUSES4, "Total", "e_trunc"),
                                      value = c(r$lyl, sum(r$lyl), r$e_trunc))
  by_age[[paste(pl, sx)]] <- data.table(place = pl, sex = sx, age = 0:(AGEL - 1), r$lyl_age)
  Wd <- cause_matrix(dc, pl, sx, DETAIL, cause_col = "cause_detail")
  rd <- run_lyl(mx, sx, Wd)
  detail[[paste(pl, sx)]] <- data.table(place = pl, sex = sx, cause = DETAIL, lyl = rd$lyl)
  lts[[paste(pl, sx)]] <- data.table(place = pl, sex = sx, r$LT)
}
main <- rbindlist(main); by_age <- rbindlist(by_age); detail <- rbindlist(detail); lts <- rbindlist(lts)
stopifnot(main[, abs(value[measure == "Total"] + value[measure == "e_trunc"] - AGEL) < 1e-6, by = .(place, sex)]$V1)

saveRDS(list(main = main, by_age = by_age, detail = detail, lt = lts), file.path(OUT_INT, "lyl_point.rds"))
fwrite(main,   file.path(OUT_TAB, "lyl_point_estimates.csv"))
fwrite(by_age, file.path(OUT_TAB, "lyl_by_single_age.csv"))
fwrite(detail, file.path(OUT_TAB, "lyl_injury_detail_point.csv"))
fwrite(lts,    file.path(OUT_TAB, "life_tables_smoothed.csv"))
print(dcast(main, measure ~ place + sex, value.var = "value"), digits = 4)
cat("03_lyl_main.R finished\n")
