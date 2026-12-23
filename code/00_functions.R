# 00_functions.R -- double machine learning staggered difference-in-differences
#
# Builds on the estimator of Brignoli, de Mey, Sckokai and Varacca (2026). Common to both:
#   - one 2 x 2 comparison per cohort g and year t; comparison units not yet treated or never treated;
#   - covariates fixed before treatment; cross-fitting with folds stratified by treatment;
#   - nuisance functions from an ensemble of lasso (glmnet), random forest (ranger) and gradient boosting (xgboost);
#   - propensity scores clipped to [0.01, 0.99]; doubly robust (normalised inverse-probability-weighted) score;
#   - event-study aggregation with cohort-size weights and a multiplier bootstrap with uniform bands.
# Differences:
#   - ensemble weights are convex weights fitted on inner out-of-fold predictions (a super learner);
#   - the influence function of each ATT(g, t) is scaled to the full sample (N / n_gt), which gives event-time
#     aggregates the standard errors of Callaway and Sant'Anna (2021);
#   - no unit is dropped for extreme outcome values; propensity clipping is the only trimming;
#   - one universal base period g - 1 - delta (delta = anticipation years), so pre-period estimates are long
#     differences to the same base;
#   - covariates are not Yeo-Johnson transformed (tree learners do not need it; glmnet standardises).
# Inference: deal-level multiplier bootstrap (Mammen weights) and, as a check, country clusters.
suppressPackageStartupMessages({ library(ranger); library(glmnet); library(xgboost); library(quadprog) })

# ---- learners ----------------------------------------------------------------------------------
fit_predict <- function(learner, X, y, Xnew, binary) {
  if (learner == "lasso") {
    fam <- if (binary) "binomial" else "gaussian"
    nf <- if (binary) max(3, min(5, sum(y), sum(1 - y))) else 5
    m <- tryCatch(cv.glmnet(X, y, family = fam, alpha = 1, nfolds = nf), error = function(e) NULL)
    if (is.null(m)) return(rep(if (binary) mean(y) else mean(y), nrow(Xnew)))
    as.numeric(predict(m, Xnew, s = "lambda.min", type = "response"))
  } else if (learner == "rf") {
    if (binary) {
      m <- ranger(x = X, y = factor(y, levels = c(0, 1)), probability = TRUE, num.trees = 300,
                  min.node.size = 5, num.threads = 1, seed = 1)
      predict(m, Xnew, num.threads = 1)$predictions[, "1"]
    } else {
      m <- ranger(x = X, y = y, num.trees = 300, min.node.size = 5, num.threads = 1, seed = 1)
      predict(m, Xnew, num.threads = 1)$predictions
    }
  } else if (learner == "xgb") {
    prm <- list(objective = if (binary) "binary:logistic" else "reg:squarederror", max_depth = 2, eta = 0.1,
                subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 1, nthread = 1)
    m <- xgb.train(params = prm, data = xgb.DMatrix(X, label = y), nrounds = 100, verbose = 0)
    predict(m, xgb.DMatrix(Xnew))
  }
}

# convex weights minimising squared loss of the stacked out-of-fold predictions
convex_weights <- function(Z, y) {
  k <- ncol(Z)
  D <- crossprod(Z) + diag(1e-8, k)
  d <- crossprod(Z, y)
  A <- cbind(rep(1, k), diag(k))
  b <- c(1, rep(0, k))
  w <- tryCatch(solve.QP(D, d, A, b, meq = 1)$solution, error = function(e) rep(1 / k, k))
  w[w < 0] <- 0; w / sum(w)
}

LEARNERS <- c("lasso", "rf", "xgb")

super_learner <- function(X, y, Xnew, binary, V = 3) {
  n <- nrow(X)
  # inner folds, stratified for binary outcomes
  f <- integer(n)
  if (binary) { for (cl in 0:1) { ix <- which(y == cl); f[ix] <- sample(rep_len(1:V, length(ix))) } }
  else f <- sample(rep_len(1:V, n))
  Z <- matrix(NA_real_, n, length(LEARNERS))
  for (v in 1:V) {
    tr <- f != v; te <- f == v
    if (binary && (length(unique(y[tr])) < 2)) { Z[te, ] <- mean(y[tr]); next }
    for (j in seq_along(LEARNERS)) Z[te, j] <- fit_predict(LEARNERS[j], X[tr, , drop = FALSE], y[tr], X[te, , drop = FALSE], binary)
  }
  w <- convex_weights(Z, y)
  P <- sapply(seq_along(LEARNERS), function(j)
    if (w[j] > 0) fit_predict(LEARNERS[j], X, y, Xnew, binary) else rep(0, nrow(Xnew)))
  list(pred = as.numeric(P %*% w), w = setNames(w, LEARNERS))
}

# ---- folds: one per unit, stratified by cohort --------------------------------------------------
make_folds <- function(units, K = 4, seed = 778) {
  set.seed(seed)
  f <- units[, .(id, G)]
  f[, fold := sample(rep_len(1:K, .N)), by = G]
  setNames(f$fold, f$id)
}

# ---- propensity scores for one cohort g and one comparison set (cross-fitted) -------------------
# units: data.table(id, G); X: matrix with rownames = id; cmax: comparison units have G == 0 or G > cmax + delta
propensity_gc <- function(g, cmax, units, X, folds, delta) {
  s <- units[G == g | G == 0 | G > cmax + delta]
  D <- as.integer(s$G == g)
  if (sum(D) < 4 || sum(1 - D) < 4) return(NULL)
  Xs <- X[as.character(s$id), , drop = FALSE]
  fo <- folds[as.character(s$id)]
  p <- numeric(nrow(s)); W <- NULL
  for (k in sort(unique(fo))) {
    tr <- fo != k; te <- fo == k
    if (sum(D[tr]) < 2) { p[te] <- mean(D[tr]); next }
    sl <- super_learner(Xs[tr, , drop = FALSE], D[tr], Xs[te, , drop = FALSE], binary = TRUE)
    p[te] <- sl$pred; W <- rbind(W, sl$w)
  }
  data.table(id = s$id, D = D, p_raw = p, p = pmin(pmax(p, 0.01), 0.99), fold = fo,
             w_lasso = mean(W[, 1]), w_rf = mean(W[, 2]), w_xgb = mean(W[, 3]))
}

# ---- one ATT(g, t) ------------------------------------------------------------------------------
# ps: output of propensity_gc for (g, max(t, base)); Yw: wide outcome matrix (rownames id, colnames years)
att_gt <- function(g, t, base, ps, Yw, X, N) {
  ids <- as.character(ps$id)
  yt <- Yw[ids, as.character(t)]; yb <- Yw[ids, as.character(base)]
  ok <- is.finite(yt) & is.finite(yb)
  s <- ps[ok]; dy <- (yt - yb)[ok]
  D <- s$D
  if (sum(D) < 4 || sum(1 - D) < 4) return(NULL)
  Xs <- X[as.character(s$id), , drop = FALSE]
  m <- numeric(nrow(s))
  for (k in sort(unique(s$fold))) {
    tr <- s$fold != k & D == 0; te <- s$fold == k
    m[te] <- super_learner(Xs[tr, , drop = FALSE], dy[tr], Xs[te, , drop = FALSE], binary = FALSE)$pred
  }
  r <- dy - m
  w1 <- D / mean(D)
  w0r <- (1 - D) * s$p / (1 - s$p); w0 <- w0r / mean(w0r)
  tau1 <- mean(w1 * r); tau0 <- mean(w0 * r)
  att <- tau1 - tau0
  psi <- w1 * (r - tau1) - w0 * (r - tau0)          # influence function, mean zero, scale n_gt
  n_gt <- nrow(s)
  list(att = att, inf = setNames(psi * N / n_gt, as.character(s$id)), n_gt = n_gt, n_treat = sum(D),
       n_comp = sum(1 - D), y_pre_treat = mean(yb[ok][D == 1]), ess_comp = sum(w0r)^2 / sum(w0r^2),
       share_clipped = mean(s$p_raw > 0.99 | s$p_raw < 0.01))
}

# ---- all ATT(g, t) for one outcome --------------------------------------------------------------
# dat: long data.table(id, year, y); units: data.table(id, G, cluster); X: covariate matrix (rownames id)
# ps_cache: environment shared across outcomes of the same zone and specification
dml_sdid <- function(dat, units, X, delta = 1, e_min = E_MIN, e_max = E_MAX, cohorts = NULL,
                     folds = NULL, ps_cache = new.env(), years = NULL, verbose = TRUE) {
  units <- units[id %in% rownames(X)]
  dat <- dat[id %in% units$id]
  if (!is.null(years)) dat <- dat[year %in% years]
  Yw <- as.matrix(dcast(dat, id ~ year, value.var = "y"), rownames = "id")
  yrs <- as.integer(colnames(Yw))
  N <- nrow(units)
  if (is.null(folds)) folds <- make_folds(units)
  if (is.null(cohorts)) cohorts <- sort(unique(units$G[units$G > 0]))
  out <- list(); infm <- list()
  for (g in cohorts) {
    base <- g - 1 - delta
    if (!base %in% yrs) next
    for (t in yrs) {
      e <- t - g
      if (e < e_min || e > e_max || t == base) next
      cmax <- max(t, base)
      kk <- paste(g, cmax, delta, sep = "_")
      if (!exists(kk, envir = ps_cache, inherits = FALSE)) assign(kk, propensity_gc(g, cmax, units, X, folds, delta), envir = ps_cache)
      ps <- get(kk, envir = ps_cache)
      if (is.null(ps)) next
      r <- att_gt(g, t, base, ps, Yw, X, N)
      if (is.null(r)) next
      nm <- paste(g, t, sep = "_")
      out[[nm]] <- data.table(g = g, t = t, e = e, att = r$att, n_gt = r$n_gt, n_treat = r$n_treat, n_comp = r$n_comp,
                              y_pre_treat = r$y_pre_treat, ess_comp = r$ess_comp, share_clipped = r$share_clipped,
                              w_lasso = ps$w_lasso[1], w_rf = ps$w_rf[1], w_xgb = ps$w_xgb[1])
      v <- setNames(numeric(N), as.character(units$id)); v[names(r$inf)] <- r$inf
      infm[[nm]] <- v
    }
    if (verbose) msg("  cohort", g, "done")
  }
  gt <- rbindlist(out)
  list(gt = gt, inf = do.call(cbind, infm), units = units, N = N)
}

# ---- aggregation: event study, post-period average, pre-period average --------------------------
# weights by cohort size (number of treated units in the cohort), as in Callaway and Sant'Anna (2021)
aggregate_es <- function(fit, B = 999, seed = 1, cluster = NULL, e_post = 0:5, e_pre = NULL) {
  gt <- fit$gt; inf <- fit$inf; N <- fit$N; units <- fit$units
  ng <- units[G > 0, .N, by = G]; pg <- setNames(ng$N / N, ng$G)
  Gi <- units$G
  agg <- function(rows) {                      # rows of gt -> estimate and influence function
    p <- pg[as.character(gt$g[rows])]; w <- p / sum(p)
    est <- sum(w * gt$att[rows])
    IF <- as.numeric(inf[, rows, drop = FALSE] %*% w)
    # estimated-weights term (did::wif)
    ind <- matrix(vapply(gt$g[rows], function(gg) as.numeric(Gi == gg), numeric(N)), nrow = N)
    w1 <- sweep(ind, 2, p) / sum(p)
    w2 <- matrix(rowSums(sweep(ind, 2, p)), ncol = 1) %*% matrix(p / sum(p)^2, nrow = 1)
    IF <- IF + as.numeric((w1 - w2) %*% gt$att[rows])
    list(est = est, IF = IF)
  }
  es <- sort(unique(gt$e))
  L <- lapply(es, function(e) agg(which(gt$e == e)))
  est <- sapply(L, `[[`, "est"); IFm <- sapply(L, `[[`, "IF")
  # summary measures: mean over event times
  mk <- function(ee) { j <- which(es %in% ee); if (!length(j)) return(NULL)
    list(est = mean(est[j]), IF = rowMeans(IFm[, j, drop = FALSE])) }
  if (is.null(e_pre)) e_pre <- es[es < -1 - 0]   # everything before the anticipation year
  S <- list(post = mk(e_post), pre = mk(e_pre))
  S <- S[!sapply(S, is.null)]
  allIF <- cbind(IFm, sapply(S, `[[`, "IF"))
  allest <- c(est, sapply(S, `[[`, "est"))
  lab <- c(paste0("e", es), names(S))
  se_an <- apply(allIF, 2, sd) / sqrt(N)
  # multiplier bootstrap (Mammen), uniform band over event times
  set.seed(seed)
  k <- (sqrt(5) + 1) / 2
  V <- matrix(sample(c(1 - k, k), N * B, replace = TRUE, prob = c(k / sqrt(5), 1 - k / sqrt(5))), N, B)
  R <- crossprod(V, allIF) / N                  # B x m
  se_b <- apply(R, 2, function(x) (quantile(x, 0.75, type = 1) - quantile(x, 0.25, type = 1)) / (qnorm(0.75) - qnorm(0.25)))
  ix <- seq_along(es)
  tmax <- apply(abs(sweep(R[, ix, drop = FALSE], 2, se_b[ix], "/")), 1, max)
  crit <- quantile(tmax, 0.95, na.rm = TRUE)
  # country-cluster standard errors
  se_cl <- rep(NA_real_, length(allest))
  if (!is.null(cluster)) {
    cl <- units[[cluster]]
    S_c <- rowsum(allIF, cl)
    G_c <- nrow(S_c)
    se_cl <- sqrt(colSums(S_c^2) * G_c / (G_c - 1)) / N
  }
  res <- data.table(term = lab, e = c(es, rep(NA, length(S))), est = allest, se = se_b, se_analytic = se_an,
                    se_country = se_cl)
  res[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)))]
  res[!is.na(e), `:=`(lo_unif = est - crit * se, hi_unif = est + crit * se)]
  res[, crit_unif := crit]
  # treated pre-treatment mean (base year) for percent effects, cohort-weighted over the post cells
  pre <- gt[e >= 0, weighted.mean(y_pre_treat, n_treat)]
  res[, y_pre_treat := pre]
  res
}
