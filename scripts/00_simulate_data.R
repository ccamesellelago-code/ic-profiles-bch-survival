# =============================================================================
# 00_simulate_data.R
# Synthetic data with the same structure as the prepared LASA analysis files, so that the full
# pipeline can be run without access to LASA. The values are generated from simple parametric
# models: they are NOT LASA data and the results obtained with them have no substantive meaning.
#
# Output (data/simulated/):
#   lpa_indicators.rds  RespNr + 5 standardised LPA indicators at T1 (wave H)
#   covariates.rds      RespNr + covariates at T1
#   outcomes.rds        RespNr + vital status, time to death, disability at H, I, J, K and death before each wave
# =============================================================================

source("R/setup.R")
set.seed(20261229)
n <- 1098
dir.create("data/simulated", recursive = TRUE, showWarnings = FALSE)

# ---- Latent profile and LPA indicators -------------------------------------------------
true_class <- sample(lev3, n, replace = TRUE, prob = c(0.09, 0.42, 0.49))
mu <- rbind(                                     # profile means (rows: Low, Intermediate, High)
  `Low IC`          = c(gait_wind = -1.8, grip = -1.3, hads_a =  1.0, mmse = -1.6, senses_score = -1.2),
  `Intermediate IC` = c(gait_wind = -0.3, grip = -0.3, hads_a =  0.2, mmse = -0.2, senses_score = -0.2),
  `High IC`         = c(gait_wind =  0.6, grip =  0.5, hads_a = -0.4, mmse =  0.4, senses_score =  0.5))
sdv <- rbind(c(0.8, 0.9, 1.3, 1.4, 1.1), c(0.6, 0.8, 1.0, 0.7, 0.9), c(0.6, 0.8, 0.6, 0.4, 0.6))   # VVI
k <- match(true_class, lev3)
ind <- sapply(seq_along(ind_vars), function(j) rnorm(n, mu[k, j], sdv[k, j]))
ind <- scale(ind); colnames(ind) <- unname(ind_vars)
lpa <- tibble(RespNr = 100000 + seq_len(n)) %>% bind_cols(as_tibble(ind))

# ---- Covariates at T1 ---------------------------------------------------------------
age_mu <- c(`Low IC` = 82, `Intermediate IC` = 76, `High IC` = 71)[true_class]
hage <- pmin(pmax(round(rnorm(n, age_mu, 6.5), 1), 64), 99)
covs <- tibble(
  RespNr = lpa$RespNr, hage = hage,
  sex = factor(ifelse(runif(n) < c(0.65, 0.57, 0.50)[k], "female", "male"), levels = c("male", "female")),
  education_cat = factor(sapply(k, function(j) sample(c("Low", "Medium", "High"), 1,
                                prob = list(c(.55, .30, .15), c(.40, .35, .25), c(.25, .40, .35))[[j]])),
                         levels = c("Low", "Medium", "High")),
  HNOCHROT = rpois(n, c(2.4, 1.8, 1.2)[k]),
  Hlo = pmin(11, rpois(n, c(3.5, 2.5, 1.8)[k])),
  bmi_cat = factor(sample(c("Normal", "Overweight", "Obese"), n, TRUE, c(.38, .44, .18)), levels = c("Normal", "Overweight", "Obese")),
  smoking = factor(sample(c("Never", "Former", "Current"), n, TRUE, c(.35, .53, .12)), levels = c("Never", "Former", "Current")),
  alcohol = factor(sample(c("Light", "Moderate", "Excessive+"), n, TRUE, c(.70, .20, .10)), levels = c("Light", "Moderate", "Excessive+")),
  PA_H = round(rgamma(n, shape = 2, rate = 2 / c(1200, 2000, 2800)[k])),
  cohort = factor(ifelse(hage >= 75, sample(c("1992", "2002"), n, TRUE, c(.8, .2)),
                         sample(c("1992", "2002", "2012"), n, TRUE, c(.15, .45, .40))), levels = c("1992", "2002", "2012")))
miss <- function(x, p) { x[runif(length(x)) < p] <- NA; x }   # item non-response
covs <- covs %>% mutate(education_cat = miss(education_cat, .005), HNOCHROT = miss(HNOCHROT, .01), Hlo = miss(Hlo, .05),
                        bmi_cat = miss(bmi_cat, .04), smoking = miss(smoking, .01), alcohol = miss(alcohol, .02), PA_H = miss(PA_H, .03))

# ---- Mortality: Weibull proportional hazards, administrative censoring at 13.2-14.2 years -----------
lp_m <- c(1.25, 0.55, 0)[k] + 0.095 * (hage - 75) + 0.35 * (covs$sex == "male") +
  0.08 * coalesce(covs$HNOCHROT, 1) + 0.15 * (covs$education_cat %in% "Low")
shape <- 1.15; scale0 <- 0.012
t_death <- (-log(runif(n)) / (scale0 * exp(lp_m)))^(1 / shape)
fu_end  <- runif(n, 13.2, 14.2)
vital_known <- runif(n) > 0.005
died <- as.integer(t_death <= fu_end)
time <- pmin(t_death, fu_end)

# ---- Disability: at T1 (logistic) and incident at I, J, K (discrete-time cloglog) ---------------------
wave_t <- c(I = 4.0, J = 7.2, K = 10.2)            # time from H to the end of fieldwork of each wave (years)
disab_H <- as.integer(runif(n) < plogis(c(0.4, -1.9, -3.2)[k] + 0.08 * (hage - 75)))
lp_d <- c(1.4, 1.1, 0)[k] + 0.07 * (hage - 75) + 0.3 * (covs$sex == "female") + 0.1 * coalesce(covs$HNOCHROT, 1)
h0 <- c(I = 0.07, J = 0.07, K = 0.08)
disab <- matrix(NA_real_, n, 3, dimnames = list(NULL, waves_fu)); dead_by <- disab
disabled <- disab_H == 1
for (w in waves_fu) {
  dead_by[, w] <- as.numeric(t_death <= wave_t[w])
  alive <- t_death > wave_t[w]
  new <- !disabled & alive & runif(n) < 1 - exp(-h0[w] * exp(lp_d))
  disabled <- disabled | new
  responds <- alive & runif(n) > 0.08               # wave-level non-response among survivors
  disab[, w] <- ifelse(responds, as.numeric(disabled), NA)
}

outcomes <- tibble(RespNr = lpa$RespNr, vital_known = vital_known,
                   died = ifelse(vital_known, died, NA), time = ifelse(vital_known, time, NA),
                   disab_H = miss(disab_H, .01),
                   disab_I = disab[, "I"], disab_J = disab[, "J"], disab_K = disab[, "K"],
                   dead_by_I = dead_by[, "I"] == 1 & vital_known, dead_by_J = dead_by[, "J"] == 1 & vital_known,
                   dead_by_K = dead_by[, "K"] == 1 & vital_known)

saveRDS(lpa, "data/simulated/lpa_indicators.rds")
saveRDS(covs, "data/simulated/covariates.rds")
saveRDS(outcomes, "data/simulated/outcomes.rds")
cat("Simulated data written to data/simulated/: n =", n, "| deaths =", sum(outcomes$died, na.rm = TRUE),
    "| disability at T1 =", sum(outcomes$disab_H, na.rm = TRUE), "\n")
