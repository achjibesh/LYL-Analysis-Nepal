# ==============================================================================
# 06_tables_figures.R
# Final tables (CSV) and figures (PNG) for the revised manuscript and supplement.
# ==============================================================================
source("00_config.R")

pt   <- readRDS(file.path(OUT_INT, "lyl_point.rds"))
ci   <- fread(file.path(OUT_TAB, "bootstrap_intervals.csv"))
sens <- fread(file.path(OUT_TAB, "sensitivity_all.csv"))
sm   <- readRDS(file.path(OUT_INT, "mx_smoothed_with_gam.rds"))
rec  <- readRDS(file.path(OUT_INT, "deaths_records.rds"))
s6   <- fread(file.path(OUT_TAB, "TableS6_logquad_inputs_fit.csv"))
f2 <- function(x) formatC(x, format = "f", digits = 2)
ord_place <- c("Nepal", "Urban", "Peri-urban", "Rural")

# ---- Table 2: truncated life expectancy and LYL by cause, with 95% UI ----------------
est <- merge(pt$main, ci[, .(place, sex, measure, lo, hi)], by = c("place", "sex", "measure"))
est[, cell := sprintf("%s (%s–%s)", f2(value), f2(lo), f2(hi))]
lab <- c(e_trunc = "Truncated life expectancy", Communicable = "LYL Communicable diseases",
         Injuries = "LYL Injuries", NCD = "LYL Non-communicable diseases",
         Others = "LYL Other causes", Total = "LYL Total")
est[, row := factor(lab[measure], levels = lab)]
est[, col := factor(paste(place, sex, sep = "_"), levels = paste(rep(ord_place, each = 2), SEXES, sep = "_"))]
tab2 <- dcast(est, row ~ col, value.var = "cell")
fwrite(tab2, file.path(OUT_TAB, "Table2_e_trunc_LYL_with_UI.csv"))
fwrite(est, file.path(OUT_TAB, "Table2_long.csv"))

# ---- Table S3: LYL by 5-year age group, cause, place and sex --------------------------
ba <- melt(pt$by_age, id.vars = c("place", "sex", "age"), variable.name = "cause", value.name = "lyl")
ba[, grp := cut(age, c(-1, 0, 4, seq(9, 94, 5)), labels = c("0", "1-4", paste(seq(5, 90, 5), seq(9, 94, 5), sep = "-")))]
tS3 <- ba[, .(lyl = sum(lyl)), by = .(cause, grp, place, sex)]
fwrite(dcast(tS3, cause + grp ~ place + sex, value.var = "lyl"), file.path(OUT_TAB, "TableS3_LYL_by_age.csv"))

# ---- Supplementary sensitivity tables ----------------------------------------------
fwrite(sens[analysis == "S9 redistribution"], file.path(OUT_TAB, "TableS7_redistribution.csv"))
fwrite(sens[analysis == "S10 truncation age"], file.path(OUT_TAB, "TableS8_truncation_ages.csv"))
fwrite(sens[analysis == "S11 smoothing"], file.path(OUT_TAB, "TableS9_smoothing_methods.csv"))
fwrite(sens[analysis == "Alignment"], file.path(OUT_TAB, "TableS11_alignment.csv"))
det <- merge(pt$detail, ci[grepl("^detail:", measure), .(place, sex, cause = sub("detail:", "", measure), lo, hi)],
             by = c("place", "sex", "cause"))
fwrite(det, file.path(OUT_TAB, "TableS10_injury_detail.csv"))

# ---- Figure 1: distribution of deaths by cause, age group and sex ----------------------
rec[, grp := cut(age, c(-1, 0, 4, seq(9, 99, 5), 100), labels = c("0", "1-4", paste(seq(5, 95, 5), seq(9, 99, 5), sep = "-"), "100+"))]
rec[, cause_lab := h15caud]
rec[h15caud == "Natural calamities", cause_lab := "Natural disasters"]
rec[h15caud %in% c("Not reported", "Don't know", "Others"), cause_lab := "Others"]
f1 <- rec[, .(d = sum(w)), by = .(sex, grp, cause_lab)][, p := 100 * d / sum(d), by = .(sex, grp)]
cols1 <- c("Communicable disease" = "#009E73", "Crime/murder" = "#D55E00", "Natural disasters" = "#6A3D9A",
           "Non-communicable disease" = "#0072B2", "Other accident" = "#56B4E9", "Others" = "#BDBDBD",
           "Pregnancy/delivery complications" = "#CC79A7", "Road accident" = "#E69F00", "Suicide" = "#8C564B")
g1 <- ggplot(f1, aes(grp, p, fill = cause_lab)) + geom_col(width = 0.9) +
  facet_wrap(~sex, ncol = 1) + scale_fill_manual(values = cols1) +
  labs(x = "Age groups", y = "Percentage of total deaths", fill = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1), axis.title = element_text(face = "bold")) +
  guides(fill = guide_legend(ncol = 4))
ggsave(file.path(OUT_FIG, "Figure1_cause_distribution_by_age.png"), g1, width = 9, height = 9, dpi = 300)

# ---- Figure 2: life table deaths by place and sex ----------------------------------------
lt <- pt$lt[Age <= AGEL]
lab2 <- s6[, .(place, sex, txt = sprintf("%s: 5q0 = %.3f, 45q15 = %.3f", sex, Q5, QQa))][
  , .(txt = paste(txt, collapse = "\n")), by = place]
lt[, place := factor(place, ord_place)]; lab2[, place := factor(place, ord_place)]
g2 <- ggplot(lt, aes(Age, dx / 1000, colour = sex, linetype = sex)) + geom_line(linewidth = 0.7) +
  facet_wrap(~place) + geom_label(data = lab2, aes(x = 2, y = 4.2, label = txt), inherit.aes = FALSE,
                                  hjust = 0, size = 2.8, label.size = 0.3) +
  scale_x_continuous(breaks = seq(0, 90, 10)) + coord_cartesian(ylim = c(0, 4.6)) +
  labs(x = "Age (years)", y = "Life table deaths (in '000)", colour = "Sex", linetype = "Sex") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(OUT_FIG, "Figure2_life_table_deaths.png"), g2, width = 8, height = 8, dpi = 300)

# ---- Figure 3: LYL by age group, cause, sex and place (pyramid) ----------------------
f3 <- copy(tS3)[, val := ifelse(sex == "Female", -lyl, lyl)]
f3[, place := factor(place, ord_place)]
tot <- pt$main[measure == "Total", .(place = factor(place, ord_place), sex, value)]
tot[, `:=`(x = ifelse(sex == "Female", -1.9, 1.9), lab = sprintf("%s\n(LYL: %s years)", sex, f2(value)))]
g3 <- ggplot(f3, aes(val, grp, fill = cause)) + geom_col(width = 0.85) +
  geom_vline(xintercept = 0) + facet_wrap(~place) +
  geom_text(data = tot, aes(x = x, y = "25-29", label = lab), inherit.aes = FALSE, size = 2.6, fontface = "bold") +
  scale_x_continuous(labels = function(x) abs(x)) + scale_fill_manual(values = CAUSE_COLS) +
  labs(x = "Life years lost", y = "Age", fill = "Causes") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 12),
                                   axis.title = element_text(face = "bold"))
ggsave(file.path(OUT_FIG, "Figure3_LYL_by_age_cause.png"), g3, width = 8, height = 8, dpi = 300)

# ---- Figure S2: observed and fitted death rates ---------------------------------------------
fs <- melt(sm[age <= 95, .(place = factor(place, ord_place), sex, age, Observed = mx,
                         `Log-quadratic (main)` = mx_smooth, `P-spline GAM` = mx_gam)],
           id.vars = c("place", "sex", "age"))
gs2 <- ggplot() +
  geom_point(data = fs[variable == "Observed" & value > 0], aes(age, log(value)), size = 0.6, colour = "grey45") +
  geom_line(data = fs[variable != "Observed"], aes(age, log(value), colour = variable), linewidth = 0.7) +
  facet_grid(sex ~ place) + labs(x = "Age (years)", y = "log(mx)", colour = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(OUT_FIG, "FigureS2_observed_fitted_mx.png"), gs2, width = 10, height = 6, dpi = 300)
cat("06_tables_figures.R finished\n")
