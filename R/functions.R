# =============================================================================
# Functions for the BCH three-step approach with survival outcomes
#   - weighted-likelihood estimation that accepts the negative BCH weights (GLM and multinomial)
#   - clustered sandwich standard errors (one cluster per participant)
#   - BCH weights from the classification matrix D
#   - g-computation of standardised absolute risks
# Requires R/setup.R (constants lev3, ref3, prob3, ..., n_sim, horizon, waves_fu).
# =============================================================================

# ---- Estimation ------------------------------------------------------------------

#' Weighted GLM by iteratively reweighted least squares, allowing negative weights.
#' glm() refuses negative weights, so the score equations are solved directly.
#' Returns coefficients, clustered sandwich covariance and the formula.
bch_glm <- function(formula, data, family, offset = NULL, weight = "bch_weight",
                    cluster = "RespNr", maxit = 100, tol = 1e-9) {
  mf <- model.frame(formula, data, na.action = na.fail); X <- model.matrix(formula, mf)
  y <- as.numeric(model.response(mf)); w <- data[[weight]]
  off <- if (is.null(offset)) rep(0, nrow(X)) else offset
  cl <- data[[cluster]]; G <- length(unique(cl))
  # starting values: ordinary GLM with negative weights set to zero
  beta <- suppressWarnings(glm.fit(X, y, weights = pmax(w, 0), offset = off, family = family)$coefficients)
  for (it in seq_len(maxit)) {
    eta <- drop(X %*% beta) + off; mu <- family$linkinv(eta); d <- family$mu.eta(eta); v <- family$variance(mu)
    beta_new <- drop(solve(crossprod(X, (w * d^2 / v) * X), crossprod(X, (w * d^2 / v) * ((eta - off) + (y - mu) / d))))
    if (max(abs(beta_new - beta)) < tol) { beta <- beta_new; break }
    beta <- beta_new
  }
  if (it == maxit) warning("bch_glm: no convergence in ", maxit, " iterations")
  eta <- drop(X %*% beta) + off; mu <- family$linkinv(eta); d <- family$mu.eta(eta); v <- family$variance(mu)
  bread <- solve(crossprod(X, (w * d^2 / v) * X))
  U <- rowsum((w * (y - mu) * d / v) * X, cl)                 # score contributions summed within participant
  V <- (G / (G - 1)) * bread %*% crossprod(U) %*% bread
  names(beta) <- colnames(X); dimnames(V) <- list(colnames(X), colnames(X))
  list(coef = beta, vcov = V, formula = formula)
}

#' Weighted multinomial logit (reference category `ref`) by Newton-Raphson, allowing negative weights.
#' Coefficient names are "<category>:<term>".
bch_multinom <- function(formula, data, ref = "None", weight = "bch_weight", cluster = "RespNr",
                         maxit = 100, tol = 1e-9) {
  mf <- model.frame(formula, data, na.action = na.fail); X <- model.matrix(formula, mf)
  yf <- relevel(factor(model.response(mf)), ref = ref); cats <- levels(yf)[-1]
  Y <- sapply(cats, function(k) as.numeric(yf == k)); w <- data[[weight]]
  cl <- data[[cluster]]; G <- length(unique(cl)); p <- ncol(X); C1 <- length(cats)
  idx <- function(a) ((a - 1) * p + 1):(a * p)
  info <- function(P) { H <- matrix(0, p * C1, p * C1)
    for (a in 1:C1) for (b in 1:C1) H[idx(a), idx(b)] <- crossprod(X, (w * P[, a] * ((a == b) - P[, b])) * X); H }
  probs <- function(B) { E <- exp(X %*% B); E / (1 + rowSums(E)) }
  B <- matrix(0, p, C1)
  for (it in seq_len(maxit)) {
    P <- probs(B); step <- solve(info(P), as.vector(crossprod(X, w * (Y - P))))
    B <- B + matrix(step, p, C1); if (max(abs(step)) < tol) break
  }
  if (it == maxit) warning("bch_multinom: no convergence in ", maxit, " iterations")
  P <- probs(B); bread <- solve(info(P))
  U <- rowsum(do.call(cbind, lapply(1:C1, function(a) (w * (Y[, a] - P[, a])) * X)), cl)
  V <- (G / (G - 1)) * bread %*% crossprod(U) %*% bread
  nm <- as.vector(outer(colnames(X), cats, function(x, k) paste0(k, ":", x)))
  beta <- as.vector(B); names(beta) <- nm; dimnames(V) <- list(nm, nm)
  list(coef = beta, vcov = V, formula = formula)
}

# ---- BCH weights -------------------------------------------------------------------

#' Classification matrix D (rows: true profile; columns: assigned profile) and BCH weights.
#' d_st = sum_i p_is 1(c_i = t) / sum_i p_is. Each person gets the row of D^-1 of their assigned profile:
#' one weight per possible true profile (columns `cols`, in the order of `lev`).
bch_weights <- function(post, lev, probs, cols) {
  P <- as.matrix(post[, probs]); W <- sapply(lev, function(s) as.integer(post$class_H == s))
  D <- t(P) %*% W / colSums(P); dimnames(D) <- list(paste("True", lev), paste("Assigned", lev))
  w <- solve(D)[match(post$class_H, lev), , drop = FALSE]; colnames(w) <- cols
  out <- bind_cols(post %>% select(-any_of(cols)), as_tibble(w)); attr(out, "D") <- D; out
}

#' Expand the data to one row per person and possible true profile, with the BCH weight of that profile.
expand_bch <- function(d, lev, cols, ref) {
  bind_rows(lapply(seq_along(lev), function(k) d %>% mutate(true_class = lev[k], bch_weight = .data[[cols[k]]]))) %>%
    mutate(true_class = factor(true_class, levels = ref))
}

#' Modal assignment: the assigned profile with weight 1 (true_class must already hold the assigned profile).
modal_w <- function(d) d %>% mutate(bch_weight = 1)

#' Posteriors renormalised within Intermediate and High IC and 2 x 2 BCH weights (disability analysis).
make_post2 <- function(post) post %>% filter(class_H %in% lev2) %>%
  select(any_of(".bid"), RespNr, class_H, all_of(prob3)) %>%
  mutate(class_H = as.character(class_H),
         p2_intermediate = prob_intermediate_H / (prob_intermediate_H + prob_high_H), p2_high = 1 - p2_intermediate) %>%
  bch_weights(lev2, prob2, bch2)

#' Classification quality of the LPA: mean posteriors by assigned profile, entropy, D and D^-1.
classification_quality <- function(post) {
  P <- as.matrix(post[, prob3]); modal <- as.character(post$class_H)
  avepp <- t(sapply(lev3, function(s) colMeans(P[modal == s, , drop = FALSE])))
  dimnames(avepp) <- list(paste("Assigned", lev3), paste("Mean prob.", lev3))
  D <- attr(bch_weights(post, lev3, prob3, bch3), "D")
  list(n = as.vector(table(factor(modal, levels = lev3))), avepp = avepp,
       entropy = 1 - sum(-P * log(pmax(P, 1e-300))) / (nrow(P) * log(ncol(P))), D = D, Dinv = solve(D))
}

# ---- Result tables and tests -----------------------------------------------------------

hr_table <- function(fit, label, pattern = "^true_class") {
  b <- fit$coef; se <- sqrt(diag(fit$vcov)); k <- grepl(pattern, names(b))
  tibble(model = label, term = sub(".*true_class", "", names(b)[k]),
         HR = exp(b[k]), ci_low = exp(b[k] - 1.96 * se[k]), ci_high = exp(b[k] + 1.96 * se[k]),
         p_value = 2 * pnorm(abs(b[k] / se[k]), lower.tail = FALSE))
}
cox_table <- function(fit, label) {
  s <- summary(fit)$coefficients; s <- s[grepl("^true_class", rownames(s)), , drop = FALSE]
  tibble(model = label, term = sub("true_class", "", rownames(s)), HR = exp(s[, "coef"]),
         ci_low = exp(s[, "coef"] - 1.96 * s[, "se(coef)"]), ci_high = exp(s[, "coef"] + 1.96 * s[, "se(coef)"]),
         p_value = s[, "Pr(>|z|)"])
}
#' Wald test of L beta = 0.
wald_test <- function(fit, L) {
  Lb <- L %*% fit$coef; chi2 <- drop(t(Lb) %*% solve(L %*% fit$vcov %*% t(L)) %*% Lb)
  c(chi2 = chi2, df = nrow(L), p_value = pchisq(chi2, nrow(L), lower.tail = FALSE))
}
#' Contrast matrix: one row per pair c(a, b) testing beta_a - beta_b = 0 (or beta_a = 0 if length 1).
L_of <- function(fit, pairs) { nm <- names(fit$coef)
  t(sapply(pairs, function(pr) { l <- setNames(numeric(length(nm)), nm); l[pr[1]] <- 1; if (length(pr) > 1) l[pr[2]] <- -1; l })) }
#' Wald test of the coefficients of `big` that are not in `small` (nested models).
step_wald <- function(big, small) { nm <- names(big$coef); k <- which(!nm %in% names(small$coef))
  wald_test(big, diag(length(nm))[k, , drop = FALSE]) }

wilson <- function(x, n, z = 1.96) {
  p <- x / n; den <- 1 + z^2 / n; c0 <- p + z^2 / (2 * n); hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  cbind(low = (c0 - hw) / den, high = (c0 + hw) / den)
}

# ---- Data -------------------------------------------------------------------------

#' Analysis data set: LPA posteriors + covariates + outcomes (one row per person of the LPA sample).
read_base <- function(dir = data_dir) {
  lpa  <- readRDS(file.path(dir, "lpa_posteriors.rds"))
  covs <- readRDS(file.path(dir, "covariates.rds"))
  outc <- readRDS(file.path(dir, "outcomes.rds"))
  base <- lpa %>% select(RespNr, class_H, all_of(prob3), any_of(unname(ind_vars))) %>%
    left_join(covs, by = "RespNr") %>% left_join(outc, by = "RespNr") %>%
    mutate(class_H = factor(as.character(class_H), levels = lev3))
  pa_breaks <- unique(quantile(base$PA_H, c(0, 1/3, 2/3, 1), na.rm = TRUE))
  base %>% mutate(pa_cat = cut(PA_H, pa_breaks, include.lowest = TRUE,
                               labels = c("Low", "Middle", "High")[seq_len(length(pa_breaks) - 1)]),
                  age_group5 = cut(hage, c(-Inf, 70, 75, 80, 85, Inf), right = FALSE,
                                   labels = c("<70", "70-74", "75-79", "80-84", "85+")))
}

#' Person-interval data for incident disability (intervals H-I, I-J, J-K).
#' State at the end of each interval: Disability, None, Death (without observed disability) or Lost.
#' Follow-up stops at the first disability, death or wave without information (no re-entry).
make_pp <- function(ar, waves = waves_fu) {
  vars <- c(paste0("disab_", waves), paste0("dead_by_", waves))
  ar %>% select(RespNr, all_of(vars)) %>%
    pivot_longer(-RespNr, names_to = c(".value", "period"), names_pattern = "^(disab|dead_by)_(.+)$") %>%
    mutate(period = factor(period, levels = waves),
           state = case_when(disab == 1 ~ "Disability", disab == 0 ~ "None", dead_by %in% TRUE ~ "Death", TRUE ~ "Lost")) %>%
    arrange(RespNr, period) %>% group_by(RespNr) %>%
    filter(!lag(cumsum(state != "None") > 0, default = FALSE)) %>% ungroup() %>% filter(state != "Lost") %>%
    mutate(state = factor(state, levels = c("None", "Disability", "Death")),
           event = as.integer(state == "Disability"), event2 = as.integer(state != "None")) %>%
    select(RespNr, period, state, event, event2) %>%
    left_join(ar %>% select(-all_of(vars)), by = "RespNr")
}

# ---- G-computation: mortality (piecewise exponential model) --------------------------------

#' Standardised risk of death by `horizon_y` years if everyone belonged to each profile (keeping their covariates),
#' and risk difference vs High IC. 95% CIs by simulation of the coefficients from N(beta, V).
gcomp_risk <- function(fit, persons, terms_fun = identity, by = NULL, horizon_y = horizon, nsim = n_sim, keep_sims = FALSE) {
  grid <- tibble(month = seq_len(12 * horizon_y)) %>% mutate(t_mid = (month - 0.5) / 12, expo = 1 / 12)
  basep <- persons %>% select(-any_of(c("tstart", "time", "t_mid", "expo", "true_class"))) %>% mutate(.pid = row_number())
  long <- tidyr::expand_grid(basep, grid)
  rhs_t <- delete.response(terms(fit$formula)); B <- MASS::mvrnorm(nsim, fit$coef, fit$vcov)
  grp <- if (is.null(by)) rep("All", nrow(basep)) else as.character(basep[[by]])
  out <- map_dfr(lev3, function(p) {
    nd <- long %>% mutate(true_class = factor(p, levels = ref3)) %>% terms_fun()
    X <- model.matrix(rhs_t, nd); stopifnot(identical(colnames(X), names(fit$coef))); lo <- log(nd$expo)
    risk_of <- function(beta) 1 - exp(-rowsum(exp(X %*% beta + lo), nd$.pid))
    point <- risk_of(matrix(fit$coef))
    sims <- do.call(cbind, lapply(split(seq_len(nsim), ceiling(seq_len(nsim) / 25)), function(ix) risk_of(t(B[ix, , drop = FALSE]))))
    map_dfr(unique(grp), function(g) { s <- colMeans(sims[grp == g, , drop = FALSE])
      tibble(group = g, profile = p, risk = mean(point[grp == g]), ci_low = quantile(s, .025), ci_high = quantile(s, .975), .sims = list(s)) })
  })
  out <- out %>% group_by(group) %>%
    mutate(.rd_sims = map(.sims, ~ .x - .sims[[which(profile == "High IC")]]), rd = risk - risk[profile == "High IC"],
           rd_ci_low = map_dbl(.rd_sims, ~ quantile(.x, .025)), rd_ci_high = map_dbl(.rd_sims, ~ quantile(.x, .975))) %>%
    ungroup() %>% mutate(profile = factor(profile, levels = lev3)) %>% arrange(group, profile)
  if (keep_sims) out else select(out, -.sims, -.rd_sims)
}

#' Standardised survival curves and restricted mean survival time (RMST) up to `tau` years.
gcomp_curves <- function(fit, persons, terms_fun = identity, by = NULL, max_months = floor(12 * max(persons$time)),
                         tau = horizon, nsim = n_sim) {
  grid <- tibble(month = seq_len(max_months)) %>% mutate(t_mid = (month - 0.5) / 12, expo = 1 / 12)
  basep <- persons %>% select(-any_of(c("tstart", "time", "t_mid", "expo", "true_class")))
  grp_all <- if (is.null(by)) rep("All", nrow(basep)) else as.character(basep[[by]])
  rhs_t <- delete.response(terms(fit$formula)); B <- rbind(fit$coef, MASS::mvrnorm(nsim, fit$coef, fit$vcov))
  M <- max_months; mt <- 12 * tau
  rmst_of <- function(S) sum((c(1, S[1:(mt - 1)]) + S[1:mt]) / 2) / 12
  map(setNames(unique(grp_all), unique(grp_all)), function(g) {
    bg <- basep[grp_all == g, , drop = FALSE]; long <- tidyr::expand_grid(bg, grid)
    res <- lapply(setNames(lev3, lev3), function(p) {
      nd <- long %>% mutate(true_class = factor(p, levels = ref3)) %>% terms_fun()
      X <- model.matrix(rhs_t, nd); lo <- log(nd$expo)
      S <- sapply(seq_len(nrow(B)), function(k) { h <- matrix(exp(drop(X %*% B[k, ]) + lo), nrow = M)
        rowMeans(exp(-apply(h, 2, cumsum))) })                  # M x (1 + nsim)
      list(S = S, rmst = apply(S, 2, rmst_of))
    })
    curves <- map_dfr(lev3, function(p) tibble(time = c(0, seq_len(M) / 12), surv = c(1, res[[p]]$S[, 1]),
      ci_low = c(1, apply(res[[p]]$S[, -1], 1, quantile, .025)), ci_high = c(1, apply(res[[p]]$S[, -1], 1, quantile, .975)), profile = p))
    ref <- res[["High IC"]]$rmst
    rmst <- map_dfr(lev3, function(p) { r <- res[[p]]$rmst
      tibble(profile = p, RMST = r[1], ci_low = quantile(r[-1], .025), ci_high = quantile(r[-1], .975),
             diff_vs_High = r[1] - ref[1], diff_ci_low = quantile(r[-1] - ref[-1], .025), diff_ci_high = quantile(r[-1] - ref[-1], .975)) })
    list(curves = curves %>% mutate(group = g), rmst = rmst %>% mutate(group = g))
  })
}

# ---- G-computation: disability (multinomial discrete-time model, death as competing risk) -----------

#' Cumulative incidence of disability at each follow-up wave from a multinomial model (one row per person).
cif_from_multinom <- function(X, beta, np = length(waves_fu)) {
  p <- length(beta) / 2
  e1 <- exp(drop(X %*% beta[1:p])); e2 <- exp(drop(X %*% beta[(p + 1):(2 * p)]))
  h1 <- matrix(e1 / (1 + e1 + e2), nrow = np); h2 <- matrix(e2 / (1 + e1 + e2), nrow = np)   # waves x persons
  S_prev <- rbind(1, apply(1 - h1 - h2, 2, cumprod)[-np, , drop = FALSE])
  apply(S_prev * h1, 2, cumsum)                                                               # waves x persons
}

#' Standardised cumulative incidence of disability by wave and profile, and risk difference vs High IC.
gcomp_cif <- function(fit, persons, terms_fun = identity, by = NULL, nsim = n_sim, keep_sims = FALSE) {
  basep <- persons %>% select(-any_of(c("period", "true_class", "state", "event", "event2"))) %>% mutate(.pid = row_number())
  long <- tidyr::expand_grid(basep, tibble(period = factor(waves_fu, levels = waves_fu)))   # periods vary fastest
  rhs_t <- delete.response(terms(fit$formula)); B <- rbind(fit$coef, MASS::mvrnorm(nsim, fit$coef, fit$vcov))
  p <- length(fit$coef) / 2; np <- length(waves_fu)
  grp <- if (is.null(by)) rep("All", nrow(basep)) else as.character(basep[[by]]); G <- unique(grp)
  Wg <- sapply(G, function(g) (grp == g) / sum(grp == g))                                  # persons x groups
  out <- map_dfr(lev2, function(pr) {
    nd <- long %>% mutate(true_class = factor(pr, levels = ref2)) %>% terms_fun()
    X <- model.matrix(rhs_t, nd); stopifnot(identical(colnames(X), sub("^Disability:", "", names(fit$coef)[1:p])))
    arr <- sapply(seq_len(nrow(B)), function(k) as.vector(cif_from_multinom(X, B[k, ], np) %*% Wg))
    tibble(group = rep(G, each = np), wave = factor(rep(waves_fu, times = length(G)), levels = waves_fu), profile = pr,
           cif = arr[, 1], ci_low = apply(arr[, -1], 1, quantile, .025), ci_high = apply(arr[, -1], 1, quantile, .975),
           .sims = split(arr[, -1], seq_len(nrow(arr))))
  })
  out <- out %>% group_by(group, wave) %>%
    mutate(.rd_sims = map(.sims, ~ .x - .sims[[which(profile == "High IC")]]), rd = cif - cif[profile == "High IC"],
           rd_ci_low = map_dbl(.rd_sims, ~ quantile(.x, .025)), rd_ci_high = map_dbl(.rd_sims, ~ quantile(.x, .975))) %>%
    ungroup() %>% mutate(profile = factor(profile, levels = lev2)) %>% arrange(group, wave, profile)
  if (keep_sims) out else select(out, -.sims, -.rd_sims)
}

# ---- LPA ----------------------------------------------------------------------------

#' Order of the columns of an mclust solution that matches reference profile means (indicators x profiles, lev3 order).
match_labels <- function(fit, mu_ref) {
  perms <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  m <- fit$parameters$mean; d <- sapply(perms, function(p) sum((m[, p] - mu_ref)^2)); perms[[which.min(d)]]
}
