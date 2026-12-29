# =============================================================================
# Project settings shared by all scripts and reports
# Run every script from the repository root (the folder that contains this R/ folder).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(purrr); library(stringr)
  library(ggplot2); library(survival); library(splines)
})

# ---- Data source ---------------------------------------------------------------
# "simulated": synthetic data shipped in data/simulated/ (anyone can run the code)
# "lasa":      real LASA data, prepared with scripts/00_prepare_lasa_data.R into data/lasa/ (never shared)
data_source <- Sys.getenv("IC_DATA_SOURCE", "simulated")
stopifnot(data_source %in% c("simulated", "lasa"))
data_dir <- file.path("data", data_source)
out_dir  <- file.path("output", data_source)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Analysis constants --------------------------------------------------------
quick <- Sys.getenv("IC_QUICK", "0") == "1"      # IC_QUICK=1: few simulations/replicates, only to test the code
horizon <- 10                                     # years: absolute risks and discrimination (mortality)
n_sim   <- if (quick) 100 else 1000               # coefficient simulations for g-computation CIs
n_boot  <- if (quick) 20 else 2000                # bootstrap replicates for disability discrimination CIs
seed    <- 2026
end_mortality <- as.Date("2025-09-12")           # end of mortality follow-up (LASA linkage)

lev3  <- c("Low IC", "Intermediate IC", "High IC"); ref3 <- c("High IC", "Intermediate IC", "Low IC")
prob3 <- c("prob_low_H", "prob_intermediate_H", "prob_high_H"); bch3 <- c("bch_low", "bch_intermediate", "bch_high")
lev2  <- c("Intermediate IC", "High IC"); ref2 <- c("High IC", "Intermediate IC")
prob2 <- c("p2_intermediate", "p2_high"); bch2 <- c("bch2_intermediate", "bch2_high")
waves_fu <- c("I", "J", "K")                     # follow-up waves (T2 2015-16, T3 2018-19, T4 2021-22)
ind_vars <- c(`Gait speed` = "gait_wind", `Grip strength` = "grip", `HADS-A` = "hads_a",
              MMSE = "mmse", `Sensory function` = "senses_score")   # LPA indicators (standardised)

# Adjustment sets. M1 = main model; M2 and M3 = sensitivity (complete-case sample for all covariates)
m1_covs  <- c("hage", "sex", "education_cat", "HNOCHROT")
all_covs <- c(m1_covs, "Hlo", "bmi_cat", "smoking", "alcohol", "pa_cat")

ic_colours <- c("High IC" = "#1a9850", "Intermediate IC" = "#f39c12", "Low IC" = "#d73027")

# ---- Small helpers -------------------------------------------------------------
kt <- function(x, digits = 3, ...) {
  x %>% mutate(across(any_of(c("p_value", "p")), ~ format.pval(.x, digits = 2, eps = 0.001))) %>%
    knitr::kable(digits = digits, ...)
}
fmt <- function(e, l, h) sprintf("%.2f (%.2f-%.2f)", e, l, h)
fmt_pct <- function(e, l, h) sprintf("%.1f (%.1f-%.1f)", 100 * e, 100 * l, 100 * h)
