# ==============================================================================
# run_all.R - runs the full revised analysis in order.
# Open this file with the working directory set to this R/ folder, then source it.
# Edit DATA_DIR and COEF_FILE in 00_config.R if your folders differ.
# Bootstrap (04) takes a few minutes; on Windows mclapply runs on one core.
# ==============================================================================
scripts <- c("01_data_prep.R", "02_logquad_smoothing.R", "03_lyl_main.R",
             "04_bootstrap_uncertainty.R", "05_sensitivity.R", "06_tables_figures.R")
for (s in scripts) {
  cat("\n================", s, "================\n")
  st <- system2(file.path(R.home("bin"), "Rscript"), shQuote(s))   # fresh R session per script
  if (st != 0) stop("Script failed: ", s)
}
sink(file.path("..", "output", "sessionInfo.txt")); print(sessionInfo()); sink()
