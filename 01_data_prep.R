# ==============================================================================
# 01_data_prep.R
# Builds deaths, population exposure and mortality rates by place of residence
# (Degree of Urbanisation), sex, single year of age and cause of death from the
# NSO 2021 census sample microdata (PCMS 2021).
#
# PCMS 2021 (NSO Technical Note): stratified probability sample of households
# within each of the 753 municipalities (power allocation, FPC), all members of
# selected households included: 719,456 households (10.8%), 3,203,269 persons
# (11%) and 21,782 deaths in the previous 12 months (11% of 198,463).
# Weights are normalised to the sample size; here they are rescaled so that
# weighted totals equal the census totals.
# ==============================================================================
source("00_config.R")

# ---- 1. Deaths ---------------------------------------------------------------
dec <- as.data.table(as_factor(read_dta(file.path(DATA_DIR, "PCMS2021_Deceased.dta"))))
dec[, `:=`(prov = as.character(prov), mnid = as.character(mnid), mntp = as.character(mntp),
           dgub = as.character(dgub), sex = as.character(h15sex),
           h15age = as.character(h15age), h15caud = as.character(h15caud))]
dec[, w := deceased_wt * DEATH_TOTAL / sum(deceased_wt)]          # scale to census total

# Deaths with age not reported cannot enter age-specific rates -> excluded
excl <- dec[h15age == "Not Reported", .(records = .N, weighted = sum(w))]
dec  <- dec[h15age != "Not Reported"]
dec[, age := pmin(as.numeric(h15age), AGE_OPEN)]
dec  <- merge(dec, CAUSE_MAP, by = "h15caud", all.x = TRUE)
stopifnot(!anyNA(dec$cause4))

data_summary <- data.table(
  item  = c("Sampled death records", "Sampled death records with age not reported",
            "Weighted deaths with age not reported (excluded)",
            "Sampled death records analysed", "Weighted deaths analysed",
            "Sampled households with at least one death", "Municipalities with sampled deaths"),
  value = c(nrow(dec) + excl$records, excl$records, round(excl$weighted),
            nrow(dec), round(sum(dec$w)), uniqueN(dec$hhid), uniqueN(dec$mnid)))

# Death records kept for the household (cluster) bootstrap
deaths_rec <- dec[, .(hhid, mnid, dgub, mntp, sex, age, h15caud, cause4, cause_detail, w)]
saveRDS(deaths_rec, file.path(OUT_INT, "deaths_records.rds"))

# ---- 2. Population exposure ----------------------------------------------------
# mort_diff_indi_dt.rda: dgub, q04 (sex), q05 (age), wqnt, individual_wt extracted
# from PCMS2021_Individual.dta. Rebuilt from the .dta file if not present.
indi_file <- file.path(DATA_DIR, "mort_diff_indi_dt.rda")
if (file.exists(indi_file)) {
  indi <- readRDS(indi_file)
} else {
  indi <- as.data.table(as_factor(read_dta(file.path(DATA_DIR, "PCMS2021_Individual.dta"),
                                           col_select = c("dgub", "q04", "q05", "wqnt", "individual_wt"))))
  indi[, `:=`(dgub = as.character(dgub), q04 = as.character(q04), q05 = as.numeric(as.character(q05)))]
}
indi[, w := individual_wt * POP_TOTAL / sum(individual_wt)]
indi[, age := pmin(as.numeric(q05), AGE_OPEN)]
pop <- indi[, .(pop = sum(w), n_pop = .N), by = .(dgub, sex = q04, age)]
data_summary <- rbind(data_summary, data.table(
  item = c("Sampled persons (exposure)", "Weighted population"),
  value = c(nrow(indi), round(sum(indi$w)))))

# ---- 3. Deaths, exposure and rates by place, sex and age -------------------------
grid <- CJ(place = PLACES, sex = SEXES, age = 0:AGE_OPEN)
d_place <- rbind(dec[, .(deaths = sum(w), n_deaths = .N), by = .(place = dgub, sex, age)],
                 dec[, .(deaths = sum(w), n_deaths = .N), by = .(sex, age)][, place := "Nepal"])
p_place <- rbind(pop[, .(pop = sum(pop), n_pop = sum(n_pop)), by = .(place = dgub, sex, age)],
                 pop[, .(pop = sum(pop), n_pop = sum(n_pop)), by = .(sex, age)][, place := "Nepal"])
death_pop <- merge(grid, d_place, by = c("place", "sex", "age"), all.x = TRUE)
death_pop <- merge(death_pop, p_place, by = c("place", "sex", "age"), all.x = TRUE)
death_pop[is.na(deaths), `:=`(deaths = 0, n_deaths = 0)]
death_pop[, mx := deaths / pop]
saveRDS(death_pop, file.path(OUT_INT, "death_pop.rds"))
fwrite(death_pop, file.path(OUT_TAB, "death_pop_mx_by_place_sex_age.csv"))

# Deaths by cause (detailed and 4 groups) by place, sex and single age
cause_detail_levels <- c("Communicable", "NCD", "Road accident", "Other accident",
                         "Natural disaster", "Suicide", "Crime/murder", "Others")
dc <- rbind(dec[, .(deaths = sum(w)), by = .(place = dgub, sex, age, cause_detail, cause4)],
            dec[, .(deaths = sum(w)), by = .(sex, age, cause_detail, cause4)][, place := "Nepal"])
saveRDS(dc, file.path(OUT_INT, "deaths_by_cause.rds"))

# ---- 4. Descriptive tables -------------------------------------------------------
pct <- function(x) sprintf("%s (%.2f%%)", format(round(x), big.mark = ","), 100 * x / sum(x))
t1 <- dcast(dec[, .(deaths = sum(w)), by = .(h15caud, sex)], h15caud ~ sex, value.var = "deaths", fill = 0)
t1 <- t1[order(-(Female + Male))]
t1_out <- t1[, .(`Causes of death` = h15caud, Female = pct(Female), Male = pct(Male))]
fwrite(t1_out, file.path(OUT_TAB, "Table1_deaths_by_cause_sex.csv"))

tS2 <- dec[, .(deaths = sum(w)), by = .(h15caud, dgub, sex)]
tS2[, share := 100 * deaths / sum(deaths), by = .(dgub, sex)]
fwrite(dcast(tS2, h15caud ~ sex + dgub, value.var = c("deaths", "share")),
       file.path(OUT_TAB, "TableS2_deaths_by_cause_place_sex.csv"))

# ---- 5. Degree of Urbanisation vs administrative classification -------------------
hh <- as.data.table(as_factor(read_dta(file.path(DATA_DIR, "PCMS2021_Household.dta"),
                                       col_select = c("mntp", "dgub", "household_wt"))))
hh[, `:=`(mntp = as.character(mntp), dgub = as.character(dgub))]
hh[, w := household_wt * 6666937 / sum(household_wt)]
hh_tab <- hh[, .(households = sum(w)), by = .(dgub, mntp)]
de_tab <- dec[, .(deaths = sum(w)), by = .(dgub, mntp)]
cmp <- merge(hh_tab, de_tab, by = c("dgub", "mntp"), all = TRUE)
fwrite(cmp, file.path(OUT_TAB, "TableS5_degurba_vs_admin_crosstab.csv"))
tS5 <- rbind(
  cmp[, .(Classification = "Degree of Urbanisation", Category = dgub, households, deaths)][
    , .(households = sum(households), deaths = sum(deaths)), by = .(Classification, Category)],
  cmp[, .(Classification = "Administrative", Category = mntp, households, deaths)][
    , .(households = sum(households), deaths = sum(deaths)), by = .(Classification, Category)])
tS5[, `:=`(households_pct = 100 * households / sum(households), deaths_pct = 100 * deaths / sum(deaths)),
    by = Classification]
fwrite(tS5, file.path(OUT_TAB, "TableS5_degurba_vs_admin.csv"))

fwrite(data_summary, file.path(OUT_TAB, "data_summary.csv"))
print(data_summary)
cat("01_data_prep.R finished\n")
