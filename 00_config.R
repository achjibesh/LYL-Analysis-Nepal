# ==============================================================================
# Nepalese life expectancy and cause-specific life years lost by subnational
# populations - REVISION 1 (Global Health Action, Ms. 269547459)
#
# 00_config.R : paths, packages and analysis settings used by all scripts.
# Run the scripts in order with run_all.R (from this R/ folder).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(haven)
  library(ggplot2)
  library(mgcv)        # alternative smoothing (sensitivity analysis S11)
  library(patchwork)
})
options(scipen = 999)

# ---- Paths -------------------------------------------------------------------
# Folder with the NSO census sample microdata (PCMS 2021).
# Can be overridden with the environment variable LYL_DATA_DIR.
DATA_DIR <- Sys.getenv("LYL_DATA_DIR",
                       "D:/khoj_nso/data/cen2021/SampleData2021/SampleData2021/Data")
# Project folder = parent of this R/ folder
PROJ_DIR <- Sys.getenv("LYL_PROJ_DIR", normalizePath(".."))
OUT_TAB  <- file.path(PROJ_DIR, "output", "tables")
OUT_FIG  <- file.path(PROJ_DIR, "output", "figures")
OUT_INT  <- file.path(PROJ_DIR, "output", "intermediate")
for (d in c(OUT_TAB, OUT_FIG, OUT_INT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Wilmoth et al. (2012) log-quadratic coefficients (HMD 719 life tables)
COEF_FILE <- Sys.getenv("LYL_COEF_FILE",
                        "D:/khoj_nso/Articles/Mortality differential/coefs.logquad.HMD719.csv")

# ---- Census totals (NPHC 2021, NSO) ---------------------------------------------
POP_TOTAL    <- 29164578   # enumerated population
DEATH_TOTAL  <- 198463     # deaths reported in the 12 months before the census

# ---- Analysis settings -----------------------------------------------------------
AGE_OPEN  <- 100           # open age interval 100+
AGEL      <- 95            # upper age for truncated life expectancy / LYL
AGEL_SENS <- c(75, 85, 95, 100)
N_BOOT    <- 1000          # bootstrap replications
SEED      <- 20261214
PLACES    <- c("Nepal", "Urban", "Peri-urban", "Rural")
SEXES     <- c("Female", "Male")
CAUSES4   <- c("Communicable", "Injuries", "NCD", "Others")

# Mapping of census cause categories (Q15.5) to the analytical groups.
# Pregnancy/delivery complications are grouped with communicable diseases,
# following the GBD Group I convention (communicable, maternal, neonatal and
# nutritional conditions).
CAUSE_MAP <- data.table(
  h15caud = c("Communicable disease", "Pregnancy/delivery complications",
              "Non-communicable disease",
              "Road accident", "Other accident", "Natural calamities", "Suicide", "Crime/murder",
              "Others", "Not reported", "Don't know"),
  cause4  = c("Communicable", "Communicable", "NCD",
              "Injuries", "Injuries", "Injuries", "Injuries", "Injuries",
              "Others", "Others", "Others"),
  cause_detail = c("Communicable", "Communicable", "NCD",
                   "Road accident", "Other accident", "Natural disaster", "Suicide", "Crime/murder",
                   "Others", "Others", "Others"))

PLACE_COLS <- c(Nepal = "black", Urban = "#d7191c", `Peri-urban` = "#fdae61", Rural = "#2c7bb6")
CAUSE_COLS <- c(Communicable = "#F8766D", Injuries = "#7CAE00", NCD = "#00BFC4", Others = "#C77CFF")
