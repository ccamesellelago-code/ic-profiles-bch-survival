# =============================================================================
# 04_bootstrap_full_pipeline.R  - sensitivity analysis
# Propagates the uncertainty of step 1 (LPA) into the main BCH hazard ratios (model M1).
# The sandwich standard errors of the reports treat the classification matrix D as known.
#
# Each replicate: resample participants with replacement -> re-estimate the LPA by EM (3 profiles, VVI),
# started from the original posteriors -> match profile labels -> recompute posteriors, D and BCH weights
# -> refit mortality PEM BCH (Intermediate and Low vs High; 3 x 3 matrix) and disability cloglog BCH
# (Intermediate vs High; 2 x 2 matrix). The percentile CI of the log-HR is compared with the sandwich CI.
#
# Why EM from the original posteriors: mclust's default hierarchical initialisation fails with the
# duplicated rows of a bootstrap sample ("no solution" in about 1 in 5 replicates).
#
# Run time: about 2-4 s per replicate and core (monthly intervals). It saves a checkpoint every
# `chunk_size` replicates and resumes from it if stopped.
# Output: output/<source>/bootstrap_full_pipeline.rds and bootstrap_full_pipeline_summary.csv
# =============================================================================

source("R/setup.R"); source("R/functions.R")
library(parallel)
suppressPackageStartupMessages(library(mclust))   # mstep()/em() need it attached; detached at the end (it masks purrr::map)

B          <- if (quick) 20 else 2000   # >= 1000-2000 replicates for percentile CIs
step_y     <- 1 / 12                    # PEM interval length in years (monthly, as in the main analysis)
n_cores    <- max(1, detectCores() - 1)
chunk_size <- 50

base <- read_base()

# ---- Data that do not depend on the profile: built once ------------------------------------
mort_base <- base %>% filter(vital_known %in% TRUE, !is.na(time), time > 0) %>% filter(if_all(all_of(m1_covs), ~ !is.na(.x)))
sp_all <- survSplit(Surv(time, died) ~ ., data = mort_base %>% select(RespNr, time, died, all_of(m1_covs)),
                    cut = seq(step_y, max(mort_base$time), by = step_y)) %>%
  mutate(expo = time - tstart, t_mid = (tstart + time) / 2) %>% select(RespNr, died, expo, t_mid, all_of(m1_covs))
age_knots_m <- attr(ns(mort_base$hage, df = 3), "knots"); age_bk_m <- range(mort_base$hage)
time_knots <- quantile(mort_base$time[mort_base$died == 1], c(.25, .5, .75)); time_bk <- c(0, max(sp_all$t_mid))
f_mort <- died ~ ns(t_mid, knots = time_knots, Boundary.knots = time_bk) + true_class +
  ns(hage, knots = age_knots_m, Boundary.knots = age_bk_m) + sex + education_cat + HNOCHROT

# Disability: everyone without disability at T1 (any profile); the profile is attached in each replicate
elig_all <- base %>% filter(disab_H %in% 0, vital_known %in% TRUE) %>% filter(if_all(all_of(m1_covs), ~ !is.na(.x)))
pp_all <- make_pp(elig_all) %>% select(RespNr, period, event, all_of(m1_covs))
ar_orig <- elig_all %>% filter(class_H %in% lev2, RespNr %in% pp_all$RespNr)     # age knots as in the report
age_knots_d <- attr(ns(ar_orig$hage, df = 3), "knots"); age_bk_d <- range(ar_orig$hage)
f_dis <- event ~ period + true_class + ns(hage, knots = age_knots_d, Boundary.knots = age_bk_d) + sex + education_cat + HNOCHROT

# ---- Outcome models given a set of posteriors (original data and every replicate) -----------------
# post: one row per (possibly duplicated) participant, with .bid (bootstrap id), RespNr and prob3
fit_outcomes <- function(post) {
  post <- post %>% mutate(class_H = lev3[max.col(as.matrix(post[, prob3]), ties.method = "first")])
  w3 <- bch_weights(post, lev3, prob3, bch3)
  spb <- w3 %>% select(.bid, RespNr, all_of(bch3)) %>% inner_join(sp_all, by = "RespNr", relationship = "many-to-many") %>%
    expand_bch(lev3, bch3, ref3)
  fm <- bch_glm(f_mort, spb, poisson(), offset = log(spb$expo), cluster = ".bid")
  w2 <- make_post2(post)                                               # 2 x 2 matrix from all assigned to Intermediate/High
  ppb <- w2 %>% select(.bid, RespNr, all_of(bch2)) %>% inner_join(pp_all, by = "RespNr", relationship = "many-to-many") %>%
    expand_bch(lev2, bch2, ref2)
  fd <- bch_glm(f_dis, ppb, binomial("cloglog"), cluster = ".bid")
  k <- c(mort_int = "true_classIntermediate IC", mort_low = "true_classLow IC")
  list(coef = c(setNames(fm$coef[k], names(k)), dis_int = unname(fd$coef["true_classIntermediate IC"])),
       se = c(setNames(sqrt(diag(fm$vcov))[k], names(k)), dis_int = sqrt(fd$vcov["true_classIntermediate IC", "true_classIntermediate IC"])),
       D_diag = unname(diag(attr(w3, "D"))))
}

# ---- Original solution ----------------------------------------------------------------------
lpa <- readRDS(file.path(data_dir, "lpa_posteriors.rds"))
X  <- as.matrix(lpa[, unname(ind_vars)]); storage.mode(X) <- "double"
P0 <- as.matrix(lpa[, prob3])
mu_ref <- sapply(seq_along(lev3), function(s) colSums(P0[, s] * X) / sum(P0[, s]))      # indicators x profiles
orig <- fit_outcomes(lpa %>% select(RespNr, all_of(prob3)) %>% mutate(.bid = row_number()))
cat("Original BCH HRs (M1):", round(exp(orig$coef), 2), "\n")

# ---- One replicate ----------------------------------------------------------------------------
out_names <- c("b", "mort_int", "mort_low", "dis_int", "D_low", "D_int", "D_high")
na_row <- function(b) setNames(c(b, rep(NA_real_, 6)), out_names)
boot_once <- function(b) {
  set.seed(seed + b)
  idx <- sample(nrow(X), replace = TRUE); Xb <- X[idx, ]
  fit <- tryCatch({
    ms <- mclust::mstep(modelName = "VVI", data = Xb, z = P0[idx, ])          # starting parameters from the original posteriors
    mclust::em(modelName = "VVI", data = Xb, parameters = ms$parameters)     # EM re-estimates the LPA in the replicate
  }, error = function(e) NULL)
  if (is.null(fit) || is.null(fit$z) || anyNA(fit$z)) return(na_row(b))
  z <- fit$z[, match_labels(fit, mu_ref)]                            # safety check on the label order
  post <- tibble(.bid = seq_along(idx), RespNr = lpa$RespNr[idx], prob_low_H = z[, 1], prob_intermediate_H = z[, 2], prob_high_H = z[, 3])
  res <- tryCatch(fit_outcomes(post), error = function(e) NULL)
  if (is.null(res)) return(na_row(b))
  setNames(c(b, res$coef[c("mort_int", "mort_low", "dis_int")], res$D_diag), out_names)
}

# ---- Run in parallel with checkpoints ---------------------------------------------------------
t1 <- system.time(boot_once(1))["elapsed"]
cat(sprintf("About %.1f s per replicate: %d replicates on %d cores ~ %.1f h\n", t1, B, n_cores, t1 * B / n_cores / 3600))
out_file <- file.path(out_dir, "bootstrap_full_pipeline.rds")
res <- if (file.exists(out_file)) readRDS(out_file) else NULL
todo <- setdiff(seq_len(B), if (is.null(res)) integer(0) else res[, "b"])
if (length(todo) > 0) {
  cl <- makeCluster(n_cores)
  clusterCall(cl, setwd, getwd())
  clusterEvalQ(cl, { source("R/setup.R"); source("R/functions.R"); library(mclust) })
  clusterExport(cl, c("X", "P0", "lpa", "mu_ref", "fit_outcomes", "boot_once", "sp_all", "pp_all", "f_mort", "f_dis",
                      "time_knots", "time_bk", "age_knots_m", "age_bk_m", "age_knots_d", "age_bk_d", "out_names", "na_row"), envir = environment())
  for (ch in split(todo, ceiling(seq_along(todo) / chunk_size))) {
    res <- rbind(res, do.call(rbind, parLapply(cl, ch, boot_once))); saveRDS(res, out_file)
    cat(format(Sys.time(), "%H:%M"), "- replicates done:", nrow(res), "of", B, "\n")
  }
  stopCluster(cl)
}

# ---- Summary: sandwich CI (D treated as known) vs full-pipeline bootstrap CI ------------------------
ok <- complete.cases(res)
cat("Valid replicates:", sum(ok), "of", nrow(res), "\n")
lab <- c(mort_int = "Mortality, Intermediate IC", mort_low = "Mortality, Low IC", dis_int = "Disability, Intermediate IC")
summary_tab <- tibble(
  term = lab[names(orig$coef)], HR = exp(orig$coef),
  CI_sandwich = sprintf("%.2f-%.2f", exp(orig$coef - 1.96 * orig$se), exp(orig$coef + 1.96 * orig$se)),
  CI_bootstrap = sapply(names(orig$coef), function(k) { q <- exp(quantile(res[ok, k], c(.025, .975))); sprintf("%.2f-%.2f", q[1], q[2]) }),
  SE_sandwich = orig$se, SE_bootstrap = apply(res[ok, names(orig$coef), drop = FALSE], 2, sd), ratio_SE = SE_bootstrap / SE_sandwich,
  n_valid = sum(ok))
print(summary_tab, width = Inf)
write.csv(summary_tab, file.path(out_dir, "bootstrap_full_pipeline_summary.csv"), row.names = FALSE)
detach("package:mclust", unload = FALSE)
