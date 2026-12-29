# =============================================================================
# 00_prepare_lasa_data.R  - only for users with approved access to LASA data
# Builds the three analysis files from the LASA data objects used in the original analyses.
# LASA data cannot be shared: data/lasa/ is excluded from the repository (.gitignore).
#
# Input (set lasa_dir): inputs.RData, R_results.RData (H_complete: LPA indicators and posteriors of
#   step 1) and disability_inputs.RData (functional limitation items at waves H-K).
# Output (data/lasa/): lpa_indicators.rds, covariates.rds, outcomes.rds (same structure as data/simulated/)
# Run with IC_DATA_SOURCE=lasa (see README).
# =============================================================================

source("R/setup.R")
library(haven)
lasa_dir <- Sys.getenv("LASA_DIR", "path/to/LASA/objects")    # folder with the .RData files
out <- "data/lasa"; dir.create(out, recursive = TRUE, showWarnings = FALSE)

load(file.path(lasa_dir, "inputs.RData"))
load(file.path(lasa_dir, "R_results.RData"))
load(file.path(lasa_dir, "disability_inputs.RData"))
neg_na <- function(x) ifelse(x < 0, NA, x)                     # LASA missing-value codes are negative
num <- function(x) as.numeric(zap_labels(x))

# ---- LPA indicators and reference posteriors of step 1 --------------------------------------
lpa <- H_complete %>% transmute(RespNr = num(RespNr), across(all_of(unname(ind_vars)), as.numeric),
                                prob_low_H, prob_intermediate_H, prob_high_H)

# ---- Covariates at T1 (wave H) ---------------------------------------------------------------
calc_bmi <- function(weight, height) { b <- neg_na(weight) / (neg_na(height) / 100)^2; ifelse(b < 10 | b > 80, NA, b) }
bmi_cat <- function(b) factor(case_when(b < 25 ~ "Normal", b < 30 ~ "Overweight", b >= 30 ~ "Obese"), levels = c("Normal", "Overweight", "Obese"))
smoking_cat <- function(yn, bef) { yn <- neg_na(yn); bef <- neg_na(bef)
  factor(case_when(yn == 2 ~ "Current", yn == 1 & bef == 2 ~ "Former", yn == 1 & bef == 1 ~ "Never"), levels = c("Never", "Former", "Current")) }
alcohol_cat <- function(yn, freq, amount) {
  yn <- neg_na(yn); freq <- neg_na(freq); amount <- neg_na(amount)
  f <- case_when(freq %in% 1:2 ~ "5-7d", freq == 3 ~ "3-4d", freq == 4 ~ "1-2d", freq %in% 5:6 ~ "<1d")
  a <- case_when(amount %in% 1:3 ~ "6plus", amount == 4 ~ "4to5", amount == 5 ~ "2to3", amount == 6 ~ "0to1")
  factor(case_when(yn == 1 ~ "Light", is.na(f) | is.na(a) ~ NA_character_,
    (f == "5-7d" & a %in% c("6plus", "4to5")) | (f %in% c("3-4d", "1-2d") & a == "6plus") ~ "Excessive+",
    (f == "5-7d" & a == "2to3") | (f == "3-4d" & a %in% c("4to5", "2to3")) | (f == "1-2d" & a == "4to5") | (f == "<1d" & a == "6plus") ~ "Moderate",
    TRUE ~ "Light"), levels = c("Light", "Moderate", "Excessive+"))
}
covs <- H_complete %>% transmute(RespNr = num(RespNr), hage = as.numeric(hage),
                                 cohort = if ("cohort" %in% names(H_complete)) num(cohort) else NA_real_) %>%
  mutate(cohort = factor(cohort, levels = 1:3, labels = c("1992", "2002", "2012"))) %>%
  left_join(Z_Sex_data %>% transmute(RespNr = num(RespNr), sex = factor(as.character(as_factor(sex)), levels = c("male", "female")),
              education_cat = factor(case_when(neg_na(aeducat) %in% 1:3 ~ "Low", neg_na(aeducat) %in% 4:5 ~ "Medium",
                                               neg_na(aeducat) %in% 6:9 ~ "High"), levels = c("Low", "Medium", "High"))), by = "RespNr") %>%
  left_join(H_Sum_chronic_diseases_aggregated %>% transmute(RespNr = num(RespNr), HNOCHROT = neg_na(HNOCHROT)), by = "RespNr") %>%
  left_join(H_Loneliness_data %>% transmute(RespNr = num(RespNr), Hlo = neg_na(Hlo)), by = "RespNr") %>%
  left_join(H_BMI_data %>% transmute(RespNr = num(RespNr), bmi_cat = bmi_cat(calc_bmi(hmweight, hmheight))), by = "RespNr") %>%
  left_join(H_Smoking_data %>% transmute(RespNr = num(RespNr), smoking = smoking_cat(hmsmokeyn, hmsmokebef)), by = "RespNr") %>%
  left_join(H_Alcohol_data %>% transmute(RespNr = num(RespNr), alcohol = alcohol_cat(hmalcyn, hmalcd, hmalcnr)), by = "RespNr") %>%
  left_join(H_Physical_Activity_score %>% transmute(RespNr = num(RespNr), PA_H = PA_MET_week), by = "RespNr")

# ---- Outcomes ----------------------------------------------------------------------------------
# Disability: severe difficulty or inability (1-2 on a 5-point scale) in at least one of 7 functional limitation items
disab_from_items <- function(df, wave) {
  r <- sapply(paste0(wave, "ADL", 1:7, "A"), function(v) { x <- num(df[[v]]); ifelse(x %in% 1:5, x, NA) })
  tibble(RespNr = num(df$RespNr), !!paste0("disab_", wave) := case_when(rowSums(r <= 2, na.rm = TRUE) > 0 ~ 1,
                                                                         rowSums(is.na(r)) == 0 ~ 0, TRUE ~ NA_real_))
}
disab_wide <- disab_from_items(H_Functional_limitations_items, "H") %>%
  full_join(disab_from_items(I_Functional_limitations_items, "I"), by = "RespNr") %>%
  full_join(disab_from_items(J_Functional_limitations_items, "J"), by = "RespNr") %>%
  full_join(disab_from_items(K_Functional_limitations_items, "K"), by = "RespNr")
fieldwork_end <- c(I = max(Z_Age_data$t9_dat, na.rm = TRUE), J = max(Z_Age_data$t10_dat, na.rm = TRUE), K = max(Z_Age_data$t11_dat, na.rm = TRUE))

outcomes <- lpa %>% select(RespNr) %>%
  left_join(Z_Mortality_data %>% transmute(RespNr = num(RespNr), deceas = num(deceas), de_date = as.Date(de_date)), by = "RespNr") %>%
  left_join(Z_Age_data %>% transmute(RespNr = num(RespNr), date_H = as.Date(t8_dat)), by = "RespNr") %>%
  mutate(vital_known = deceas %in% c(0, 1),
         date_ok = vital_known & !(deceas %in% 1 & is.na(de_date)),          # deaths without a date: no survival time
         died = ifelse(date_ok, as.integer(deceas %in% 1 & de_date <= end_mortality), NA),
         time = ifelse(date_ok, as.numeric(if_else(died == 1, de_date, end_mortality) - date_H) / 365.25, NA),
         time = ifelse(time > 0, time, NA),
         dead_by_I = deceas %in% 1 & !is.na(de_date) & de_date <= as.Date(fieldwork_end["I"]),
         dead_by_J = deceas %in% 1 & !is.na(de_date) & de_date <= as.Date(fieldwork_end["J"]),
         dead_by_K = deceas %in% 1 & !is.na(de_date) & de_date <= as.Date(fieldwork_end["K"])) %>%
  left_join(disab_wide, by = "RespNr") %>%
  select(RespNr, vital_known, died, time, disab_H, disab_I, disab_J, disab_K, dead_by_I, dead_by_J, dead_by_K)

saveRDS(lpa, file.path(out, "lpa_indicators.rds"))
saveRDS(covs, file.path(out, "covariates.rds"))
saveRDS(outcomes, file.path(out, "outcomes.rds"))
cat("LASA analysis files written to", out, ": n =", nrow(lpa), "\n")
