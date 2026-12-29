# =============================================================================
# 01_lpa.R  - Step 1 of the three-step approach: latent profile analysis of intrinsic capacity at T1
# Three profiles, VVI (diagonal covariance, variances free across profiles), mclust (EM algorithm).
# The outcome plays no role in this step: the profiles are defined by the five IC indicators only.
#
# Input : data/<source>/lpa_indicators.rds  (RespNr + standardised indicators; for LASA also the
#         reference posteriors of the published LPA, columns prob_low_H, prob_intermediate_H, prob_high_H)
# Output: data/<source>/lpa_posteriors.rds  (RespNr, indicators, class_H and posteriors in lev3 order)
#         output/<source>/lpa_classification_quality.txt
#
# With reference posteriors (LASA, step 1 of the published LPA), these are kept, so every analysis uses
# the published profiles; EM restarted from them is reported only as a check. Without them (simulated data), mclust's default initialisation is used and the profiles are
# labelled Low/Intermediate/High by their mean on a composite of the indicators.
# =============================================================================

source("R/setup.R"); source("R/functions.R")
suppressPackageStartupMessages(library(mclust))   # detached after fitting: it masks purrr::map

lpa_in <- readRDS(file.path(data_dir, "lpa_indicators.rds"))
X <- as.matrix(lpa_in[, unname(ind_vars)]); storage.mode(X) <- "double"
stopifnot(!anyNA(X))
has_ref <- all(prob3 %in% names(lpa_in))

if (has_ref) {
  P0 <- as.matrix(lpa_in[, prob3])
  ms <- mstep(modelName = "VVI", data = X, z = P0)
  fit <- em(modelName = "VVI", data = X, parameters = ms$parameters)
  cat("Reference posteriors found and kept (they define the profiles used in all analyses).\n",
      "Check, EM restarted from them: agreement of modal profile =", round(mean(max.col(fit$z) == max.col(P0)), 3),
      "| max abs difference in posteriors =", signif(max(abs(fit$z - P0)), 3), "\n")
  z <- P0
} else {
  fit <- Mclust(X, G = 3, modelNames = "VVI", verbose = FALSE)
  composite <- colSums(fit$parameters$mean * c(1, 1, -1, 1, 1))   # higher = better (HADS-A reversed)
  z <- fit$z[, order(composite)]                                    # Low, Intermediate, High
  cat("LPA fitted with mclust default initialisation. BIC =", round(fit$bic, 1), "\n")
}
detach("package:mclust", unload = FALSE)
colnames(z) <- prob3

post <- lpa_in %>% select(RespNr, all_of(unname(ind_vars))) %>%
  bind_cols(as_tibble(z)) %>% mutate(class_H = factor(lev3[max.col(z, ties.method = "first")], levels = lev3))
saveRDS(post, file.path(data_dir, "lpa_posteriors.rds"))

cq <- classification_quality(post)
sink(file.path(out_dir, "lpa_classification_quality.txt"))
cat("Profile sizes (modal assignment):", paste(lev3, cq$n, sep = " = ", collapse = "; "), "\n")
cat("Relative entropy:", round(cq$entropy, 3), "\n\nMean posterior probability by assigned profile\n")
print(round(cq$avepp, 3)); cat("\nClassification matrix D (rows: true; columns: assigned)\n"); print(round(cq$D, 3))
cat("\nD^-1 = BCH weights (row: assigned profile; column: true profile of the replicate)\n"); print(round(cq$Dinv, 3))
sink()
cat(readLines(file.path(out_dir, "lpa_classification_quality.txt")), sep = "\n")
