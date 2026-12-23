# 07_further_checks.R -- further checks of the main estimate
#
# Every check re-estimates tree-cover loss inside the footprints (mean effect in years 0-5 unless noted) with the
# estimator of 00_functions.R under one change to the main specification:
#   timing     d1c/d2c/d3c   1, 2 and 3 anticipation years on a common set of cohorts (2005-2020)
#              contract      treatment dated by the year the contract was concluded (same deals)
#   comparison allocated     treated and comparison deals must have concluded their contract by the base year
#              notyet        comparisons are later-operating deals only (no never-operating deals)
#              never         comparisons are never-operating and post-2020 deals only
#   covariates cov_strict    only covariates fixed before any deal operates (no travel time, surface water, outline,
#                            sources, first-report year, footprint area, crops or intentions)
#              cov_noreport  without the reporting-based covariates (outline, sources, first-report year)
#              cov_short     the short linear list of the doubly robust benchmark, with the DML learners
#              lasso         lasso as the only learner
#   shocks     localdiff     outcome = footprint minus 2-5 km ring (absorbs local and country-year shocks)
#              loco_<ISO>    leave one country out (countries with >= 5 operating deals)
#   dynamics   balanced      cohorts observed through year 5 (2004-2017)
#              annual        yearly loss (first difference of the cumulative share)
#   sample     points        deals located by a point (discs) only
#              noestate      without deals whose former use was large-scale commercial agriculture
#   area       ha_in/ha_out  hectares of tree-cover loss inside the footprint / in both rings (balanced cohorts)
#   inference  seed_<k>      other cross-fitting folds and learner seeds
#              het_<group>   site and crop groups, refitted to keep influence functions for joint contrasts
# Run:  Rscript code/07_further_checks.R               all jobs on N_WORKERS processes
#       Rscript code/07_further_checks.R est <spec>    one job
#       Rscript code/07_further_checks.R sim <rep>     one Monte Carlo replication (design in sim_rep())
# Outputs: output/checks/est_<spec>.csv, output/checks/gt_<spec>.csv, output/fits/checks/fit_<spec>.rds,
#          output/checks/sim_<rep>.csv
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
source(file.path(ROOT, "code/00_functions.R"))
D_CHK <- file.path(ROOT, "output/checks"); dir.create(D_CHK, showWarnings = FALSE, recursive = TRUE)
D_CFIT <- file.path(D_FIT, "checks"); dir.create(D_CFIT, showWarnings = FALSE)
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

# ---- overrides: eligibility rule for the comparison set, any number of learners ---------------
ELIG <- NULL   # function(s, g, cmax, delta) -> logical, applied to the cohort-and-comparison set
propensity_gc <- function(g, cmax, units, X, folds, delta) {
  s <- units[G == g | G == 0 | G > cmax + delta]
  if (!is.null(ELIG)) s <- s[ELIG(s, g, cmax, delta)]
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
  wm <- setNames(rep(0, 3), c("lasso", "rf", "xgb")); if (!is.null(W)) wm[colnames(W)] <- colMeans(W)
  data.table(id = s$id, D = D, p_raw = p, p = pmin(pmax(p, 0.01), 0.99), fold = fo,
             w_lasso = wm[["lasso"]], w_rf = wm[["rf"]], w_xgb = wm[["xgb"]])
}

# guard: a learner on too few observations returns the mean (the not-yet-only comparison has tiny late cells)
.fp0 <- fit_predict
fit_predict <- function(learner, X, y, Xnew, binary) {
  if (nrow(X) < 5 || length(unique(y)) < 2) return(rep(mean(y), nrow(Xnew)))
  tryCatch(.fp0(learner, X, y, Xnew, binary), error = function(e) rep(mean(y), nrow(Xnew)))
}

# area weights: ATT(g, t) and the cohort aggregation weighted by zone area (AREA_W: named vector, NULL = deals)
AREA_W <- NULL
.att0 <- att_gt
att_gt <- function(g, t, base, ps, Yw, X, N) {
  if (is.null(AREA_W)) return(.att0(g, t, base, ps, Yw, X, N))
  ids <- as.character(ps$id)
  yt <- Yw[ids, as.character(t)]; yb <- Yw[ids, as.character(base)]
  ok <- is.finite(yt) & is.finite(yb)
  s <- ps[ok]; dy <- (yt - yb)[ok]; D <- s$D; a <- AREA_W[as.character(s$id)]
  if (sum(D) < 4 || sum(1 - D) < 4) return(NULL)
  Xs <- X[as.character(s$id), , drop = FALSE]; m <- numeric(nrow(s))
  for (k in sort(unique(s$fold))) { tr <- s$fold != k & D == 0; te <- s$fold == k
    m[te] <- super_learner(Xs[tr, , drop = FALSE], dy[tr], Xs[te, , drop = FALSE], binary = FALSE)$pred }
  r <- dy - m
  w1 <- D * a / mean(D * a); w0r <- (1 - D) * a * s$p / (1 - s$p); w0 <- w0r / mean(w0r)
  tau1 <- mean(w1 * r); tau0 <- mean(w0 * r); psi <- w1 * (r - tau1) - w0 * (r - tau0); n_gt <- nrow(s)
  list(att = tau1 - tau0, inf = setNames(psi * N / n_gt, as.character(s$id)), n_gt = n_gt, n_treat = sum(D),
       n_comp = sum(1 - D), y_pre_treat = mean(yb[ok][D == 1]), ess_comp = sum(w0r)^2 / sum(w0r^2),
       share_clipped = mean(s$p_raw > 0.99 | s$p_raw < 0.01))
}

# ---- data --------------------------------------------------------------------------------------
DEALS <- as.data.table(readRDS(file.path(D_DER, "deals.rds")))
COV <- as.data.table(read_parquet(file.path(D_DER, "covariates.parquet")))
PAN <- as.data.table(read_parquet(file.path(D_DER, "panel.parquet")))
LOCO <- DEALS[role == "treated" & t_src %in% "observed", .N, by = iso3][N >= 5][order(-N), iso3]

COV_ALL <- setdiff(names(COV), c("deal_id", "zone"))
POST_OP <- c("travel_min", "water_occ", "polygon", "log_sources", "y_init", "log_fp_ha", "zone_ha")
CROPS <- grep("^(c_|i_)", COV_ALL, value = TRUE)
COV_SETS <- list(all = COV_ALL,
                 cov_strict = setdiff(COV_ALL, c(POST_OP, CROPS)),
                 cov_noreport = setdiff(COV_ALL, c("polygon", "log_sources", "y_init")),
                 cov_short = c("b_crop", "b_forest", "log_size", "travel_min", "r_W", "r_C", "r_E"))

SPECS <- c("d1c", "d2c", "d3c", "contract", "allocated", "notyet", "never", "cov_strict", "cov_noreport", "cov_short",
           "lasso", "localdiff", "balanced", "annual", "points", "noestate", "ha_in", "ha_out",
           paste0("loco_", LOCO), paste0("seed_", 1:9), paste0("het_", c("forest", "open", "plant", "other")),
           "crop_herb", "crop_tree", "crop_irr", "loss_tc30", "loss_tc50", "disc_poly", "polyref", "cap2", "cap5",
           "areaw_in", "areaw_out", "cs_oper", "cs_contract", "rel_all", "rel_forest", "rel_open",
           "base_forest", "base_open", "terc1", "terc2", "terc3", "fs_het_forest", "fs_het_open")
# checks reported in the main text: nine more cross-fitting splits each (split 0 is the spec itself); medians in 11_checks_summary.R
SPLIT_SPECS <- c("cov_strict", "allocated", "d1c", "d2c", "cs_oper", "cs_contract", "rel_forest", "rel_open",
                 "base_forest", "base_open")
SPECS <- c(SPECS, as.vector(outer(SPLIT_SPECS, paste0("__s", 1:9), paste0)))
# outcomes from the zone extracts in data/ (shares in percent of the zone; loss cumulated from 2001)
rev_long <- function(file, zone_sel, cols) {
  r <- fread(file.path(D_RAW, file))[zone %in% zone_sel]
  out <- rbindlist(lapply(2001:2022, function(y) {
    v <- Reduce(`+`, lapply(cols, function(cc) r[[sprintf(cc, y)]]))
    data.table(id = r$deal_id, year = y, y = 100 * v) }))
  out[order(id, year)]
}
cum <- function(x) { x <- copy(x)[order(id, year)]; x[, y := cumsum(y), by = id]; x }

# outcome panel for a zone/outcome definition: long data.table(id, year, y)
outcome_long <- function(kind) {
  w <- function(z, v) { x <- PAN[zone == z, .(id = deal_id, year, y = get(v))]; x }
  if (kind == "loss") return(w("in", "loss_cum"))
  if (kind == "forest") return(w("in", "forest"))
  if (kind == "localdiff") { a <- w("in", "loss_cum"); b <- w("r25", "loss_cum")
    x <- merge(a, b, by = c("id", "year"), suffixes = c("_in", "_r")); return(x[, .(id, year, y = y_in - y_r)]) }
  if (kind == "annual") { x <- w("in", "loss_cum")[order(id, year)]
    x[, y := y - shift(y, fill = 0), by = id]; return(x) }
  ha <- function(z) { x <- w(z, "loss_cum"); a <- COV[zone == z, .(id = deal_id, zone_ha)]
    x <- merge(x, a, by = "id"); x[, .(id, year, y = y / 100 * zone_ha)] }
  if (kind == "ha_in") return(ha("in"))
  if (kind == "ha_out") { a <- ha("r02"); b <- ha("r25")
    x <- merge(a, b, by = c("id", "year")); return(x[, .(id, year, y = y.x + y.y)]) }
  if (kind == "ring_share") { a <- ha("r02"); b <- ha("r25"); x <- merge(a, b, by = c("id", "year"))
    ar <- merge(COV[zone == "r02", .(id = deal_id, a2 = zone_ha)], COV[zone == "r25", .(id = deal_id, a5 = zone_ha)], by = "id")
    x <- merge(x, ar, by = "id"); return(x[, .(id, year, y = 100 * (y.x + y.y) / (a2 + a5))]) }
  if (kind == "rel") { x <- w("in", "loss_cum")         # tree-cover loss per unit of mean tree cover in 2000 (percent)
    f <- COV[zone == "in", .(id = deal_id, treecover2000)]; x <- merge(x, f, by = "id")
    return(x[treecover2000 >= 5, .(id, year, y = 100 * y / treecover2000)]) }
  if (kind == "crop_herb") return(rev_long("cropland_classes.csv", "in", c("c10_%d", "c11_%d")))
  if (kind == "crop_tree") return(rev_long("cropland_classes.csv", "in", "c12_%d"))
  if (kind == "crop_irr") return(rev_long("cropland_classes.csv", "in", "c20_%d"))
  if (kind == "loss_tc30") return(cum(rev_long("loss_canopy_biomass.csv", "in", "lt30_%d")))
  if (kind == "loss_tc50") return(cum(rev_long("loss_canopy_biomass.csv", "in", "lt50_%d")))
  if (kind %in% c("disc_poly", "cap2", "cap5")) return(cum(rev_long("disc_outcomes.csv", kind, "loss_%d")))
  stop("unknown outcome ", kind)
}

# specification -> units, covariates, timing, cohorts, outcome
spec_setup <- function(spec) {
  ksplit <- if (grepl("__s[0-9]+$", spec)) as.integer(sub(".*__s", "", spec)) else 0L
  spec <- sub("__s[0-9]+$", "", spec)
  u <- DEALS[role %in% c("treated", "never", "late")]
  u <- u[role != "treated" | t_src %in% "observed"]
  u[, G := fifelse(role == "never", 0L, as.integer(G))]
  delta <- 1; cmin <- G_MIN; cmax <- G_MAX; covs <- COV_SETS$all; kind <- "loss"; fold_seed <- 778; seed <- SEED
  elig <- NULL; learners <- c("lasso", "rf", "xgb")
  if (startsWith(spec, "fs_")) { kind <- "forest"; spec <- sub("^fs_", "", spec) }   # forest share by group; the fits give the joint standard error of the difference
  if (spec %in% c("d1c", "d2c", "d3c")) { delta <- as.integer(substr(spec, 2, 2)); cmin <- 2005 }
  if (spec == "contract") {
    u <- u[!is.na(y_concl) & y_concl >= G_MIN]          # contracts before 2003 are already treated: dropped
    u[, G := as.integer(y_concl)]                         # contract year as treatment date
  }
  if (spec == "allocated") {
    u <- u[G == 0 | G > G_MAX | (!is.na(y_concl) & y_concl <= G - 2)]
    elig <- function(s, g, cm, d) s$G == g | (!is.na(s$y_concl) & s$y_concl <= g - 1 - d)
  }
  if (spec == "notyet") u <- u[G != 0]
  if (spec == "never") elig <- function(s, g, cm, d) s$G == g | s$G == 0 | s$G > G_MAX
  if (spec %in% names(COV_SETS)) covs <- COV_SETS[[spec]]
  if (spec == "lasso") learners <- "lasso"
  if (spec == "localdiff") kind <- "localdiff"
  if (spec %in% c("balanced", "ha_in", "ha_out")) cmax <- 2017
  if (spec == "annual") kind <- "annual"
  if (spec %in% c("ha_in", "ha_out")) kind <- spec
  if (spec == "points") u <- u[footprint == "disc"]
  if (spec %in% c("crop_herb", "crop_tree", "crop_irr", "loss_tc30", "loss_tc50")) kind <- spec
  if (spec %in% c("disc_poly", "polyref")) {
    u <- u[footprint == "polygon" & deal_id %in% fread(file.path(D_RAW, "disc_outcomes.csv"))[zone == "disc_poly", deal_id]]
    if (spec == "disc_poly") kind <- "disc_poly" }
  if (spec %in% c("cap2", "cap5")) { u <- u[footprint == "disc"]; kind <- spec }
  area_w <- NULL
  if (spec %in% c("areaw_in", "areaw_out")) {
    cmax <- 2017
    if (spec == "areaw_in") area_w <- setNames(COV[zone == "in", zone_ha], COV[zone == "in", deal_id])
    if (spec == "areaw_out") { kind <- "ring_share"
      ar <- merge(COV[zone == "r02", .(deal_id, a2 = zone_ha)], COV[zone == "r25", .(deal_id, a5 = zone_ha)], by = "deal_id")
      u <- u[deal_id %in% ar$deal_id]; area_w <- setNames(ar$a2 + ar$a5, ar$deal_id) } }
  if (spec == "noestate") u <- u[!grepl("Commercial \\(large-scale\\) agriculture", former_use)]
  if (startsWith(spec, "loco_")) u <- u[iso3 != sub("loco_", "", spec)]
  if (startsWith(spec, "seed_")) { k <- as.integer(sub("seed_", "", spec)); fold_seed <- 778 + k; seed <- SEED + k }
  if (ksplit > 0) { fold_seed <- 778 + ksplit; seed <- SEED + ksplit }
  if (spec %in% c("cs_oper", "cs_contract")) {   # same deals: operating deals with a contract year between 2003 and operation
    u <- u[G == 0 | role == "late" | (!is.na(y_concl) & y_concl >= G_MIN & y_concl <= G)]
    u[role == "late", G := 0L]
    repeat {   # common support: keep deals whose cohort has at least four deals under both datings
      tr <- u[G > 0]
      keep <- tr[G %in% tr[, .N, by = G][N >= 4, G] & y_concl %in% tr[, .N, by = y_concl][N >= 4, y_concl], deal_id]
      if (length(keep) == nrow(tr)) break
      u <- u[G == 0 | deal_id %in% keep]
    }
    if (spec == "cs_contract") u[G > 0, G := as.integer(y_concl)]
  }
  if (startsWith(spec, "rel_")) {
    kind <- "rel"; fk <- COV[zone == "in" & treecover2000 >= 5, deal_id]; u <- u[deal_id %in% fk]
    if (spec != "rel_all") { bf <- COV[zone == "in", .(deal_id, b_forest)]; u <- merge(u, bf, by = "deal_id")
      u <- u[role != "treated" | (if (spec == "rel_forest") b_forest >= 50 else b_forest < 50)] }
  }
  if (spec %in% c("base_forest", "base_open")) {   # forest share in the base year (two years before operation)
    fb <- PAN[zone == "in", .(deal_id, year, forest)]
    u[, yb := G - 2L]; u <- merge(u, fb, by.x = c("deal_id", "yb"), by.y = c("deal_id", "year"), all.x = TRUE)
    u <- u[role != "treated" | (if (spec == "base_forest") forest >= 50 else forest < 50)]
    u[, c("yb", "forest") := NULL]
  }
  if (spec %in% c("terc1", "terc2", "terc3")) {
    bf <- COV[zone == "in", .(deal_id, b_forest)]; u <- merge(u, bf, by = "deal_id")
    q <- quantile(u[role == "treated", b_forest], c(1/3, 2/3), na.rm = TRUE)
    tt <- as.integer(substr(spec, 5, 5))
    keep <- switch(tt, u$b_forest <= q[1], u$b_forest > q[1] & u$b_forest <= q[2], u$b_forest > q[2])
    u <- u[role != "treated" | keep]
  }
  if (startsWith(spec, "het_")) {
    cvb <- COV[zone == "in", .(deal_id, b_forest)]; u <- merge(u, cvb, by = "deal_id")
    keep <- switch(spec, het_forest = u$b_forest >= 50, het_open = u$b_forest < 50,
                   het_plant = u$labour_class %in% "labour_intensive", het_other = !(u$labour_class %in% "labour_intensive"))
    u <- u[role != "treated" | keep]
  }
  cv <- COV[zone == "in"]
  u <- u[deal_id %in% cv$deal_id]
  if (kind == "ha_out") u <- u[deal_id %in% COV[zone == "r02", deal_id] & deal_id %in% COV[zone == "r25", deal_id]]
  X <- as.matrix(cv[match(u$deal_id, deal_id), ..covs]); rownames(X) <- u$deal_id
  list(units = u[, .(id = deal_id, G, iso3, y_concl)], X = X, delta = delta, cmin = cmin, cmax = cmax, kind = kind,
       fold_seed = fold_seed, seed = seed, elig = elig, learners = learners, area_w = area_w)
}

aggregate_es_w <- function(fit, pgA, B = 999, seed = 1, cluster = NULL) {
  f <- aggregate_es; body_txt <- deparse(body(f))
  i <- grep("pg <- setNames(ng$N/N, ng$G)", body_txt, fixed = TRUE); stopifnot(length(i) == 1)
  body_txt[i] <- sub("pg <- setNames(ng$N/N, ng$G)", "pg <- pgA", body_txt[i], fixed = TRUE)
  g <- f; body(g) <- parse(text = body_txt)[[1]]; environment(g) <- environment()
  g(fit, B = B, seed = seed, cluster = cluster)
}

run_spec <- function(spec) {
  t0 <- Sys.time()
  S <- spec_setup(spec)
  ELIG <<- S$elig; LEARNERS <<- S$learners; AREA_W <<- S$area_w
  set.seed(S$seed)
  folds <- make_folds(S$units, seed = S$fold_seed)
  cohorts <- sort(unique(S$units$G[S$units$G >= S$cmin & S$units$G <= S$cmax]))
  dat <- outcome_long(S$kind)
  yrs <- if (S$kind == "annual") 2001:Y1 else Y0:Y1
  pc <- new.env()
  if (S$kind == "forest")        # tree-cover loss and its bootstrap come first, as in the group estimates, which fixes the random numbers
    invisible(aggregate_es(dml_sdid(outcome_long("loss"), S$units, S$X, delta = S$delta, cohorts = cohorts, folds = folds, ps_cache = pc,
                                    years = yrs, verbose = FALSE), cluster = "iso3"))
  fit <- dml_sdid(dat, S$units, S$X, delta = S$delta, cohorts = cohorts, folds = folds, ps_cache = pc, years = yrs, verbose = FALSE)
  if (!is.null(S$area_w)) {      # cohort weights by area: replicate each deal by its area share in the cohort counts
    fit$units <- copy(fit$units)
    aw <- S$area_w[as.character(fit$units$id)]
    pgA <- tapply(aw[fit$units$G > 0], fit$units$G[fit$units$G > 0], sum) / sum(aw)
    res <- aggregate_es_w(fit, pgA, cluster = "iso3")
  } else res <- aggregate_es(fit, cluster = "iso3")
  res[, `:=`(spec = spec, n_units = fit$N, n_treated = sum(S$units$G %in% cohorts), n_cohorts = uniqueN(fit$gt$g),
             n_cells_post = fit$gt[e >= 0 & e <= 5, .N], delta = S$delta, n_cov = ncol(S$X))]
  fwrite(res, file.path(D_CHK, paste0("est_", spec, ".csv")))
  fwrite(fit$gt, file.path(D_CHK, paste0("gt_", spec, ".csv")))
  saveRDS(fit, file.path(D_CFIT, paste0("fit_", spec, ".rds")))
  msg("spec", spec, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min | post",
      round(res[term == "post", est], 3), "(", round(res[term == "post", se], 3), ")")
}

# ---- Monte Carlo replication resembling the data: small cohorts of observed sizes, 48 never-operating units,
# 25 countries with country-by-year shocks, selection and trends that depend on covariates --------------------
sim_rep <- function(r) {
  set.seed(SEED + 1000 + r)
  sizes <- DEALS[role == "treated" & t_src %in% "observed" & G >= 2004 & G <= 2020, .N, by = G][order(G)]
  n_t <- sum(sizes$N); N <- n_t + 48; years <- Y0:Y1
  X <- matrix(rnorm(N * 10), N, 10, dimnames = list(as.character(1:N), paste0("x", 1:10)))
  score <- 0.8 * X[, 1] - 0.6 * X[, 2] + 0.4 * X[, 3] * (X[, 4] > 0)
  rk <- rank(score + rnorm(N, sd = 0.5))
  G <- integer(N); tr <- order(-rk)[1:n_t]
  G[tr] <- rep(sizes$G, sizes$N)[rank(-rk[tr] + rnorm(n_t, sd = 30), ties.method = "first")]   # higher score -> earlier
  ctry <- sample(1:25, N, replace = TRUE)
  units <- data.table(id = 1:N, G = G, iso3 = paste0("C", ctry))
  te <- function(e) ifelse(e == -1, 0.5, ifelse(e >= 0, 1.5 + 0.7 * pmin(e, 5), 0))
  shock <- CJ(c = 1:25, year = years); shock[, s := rnorm(.N, sd = 0.4)]
  dat <- CJ(id = 1:N, year = years)
  a_u <- rnorm(N); trend_u <- 0.15 * X[, 1] + 0.10 * X[, 2]^2 - 0.10 * X[, 5]
  dat[, `:=`(c = ctry[id], a = a_u[id], trend = trend_u[id], G = G[id])]
  dat <- merge(dat, shock, by = c("c", "year"))
  dat[, y := 5 + a + trend * (year - 2001) + s + rnorm(.N, sd = 0.6) + fifelse(G > 0, te(year - G), 0)]
  cohorts <- sort(unique(G[G > 0]))
  fit <- dml_sdid(dat[, .(id, year, y)], units, X, delta = 1, cohorts = cohorts, verbose = FALSE)
  res <- aggregate_es(fit, B = 499, cluster = "iso3")
  true <- c(post = mean(te(0:5)), pre = 0, `e-1` = 0.5)
  out <- res[term %in% names(true), .(rep = r, term, true = true[term], est, se, se_country)]
  fwrite(out, file.path(D_CHK, sprintf("sim_%03d.csv", r)))
  msg("sim", r, "post", round(out[term == "post", est], 3))
}

# ---- parallel launcher (as in 01_main_estimates.R) ---------------------------------------------------
launch <- function(cmds, n_workers) {
  lg <- file.path(ROOT, "logs"); q <- cmds; running <- list()
  while (length(q) || length(running)) {
    running <- running[!vapply(running, function(f) file.exists(f), logical(1))]
    while (length(q) && length(running) < n_workers) {
      c1 <- q[[1]]; q <- q[-1]
      tag <- gsub("[^A-Za-z0-9_]", "_", paste(c1, collapse = "_"))
      done <- file.path(lg, paste0("done_rev_", tag)); unlink(done)
      bat <- file.path(lg, paste0("run_rev_", tag, ".cmd"))
      writeLines(sprintf('"%s" "%s" %s > "%s" 2>&1 & echo done > "%s"', RSCRIPT, file.path(ROOT, "code/07_further_checks.R"),
                         paste(c1, collapse = " "), file.path(lg, paste0("07_", tag, ".log")), done), bat)
      system2("cmd", c("/c", shQuote(bat, type = "cmd")), wait = FALSE, stdout = FALSE, stderr = FALSE)
      running[[tag]] <- done
    }
    Sys.sleep(10)
  }
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[1] == "est") {
  run_spec(args[2])
} else if (length(args) && args[1] == "check") {
  for (sp in SPECS) { S <- spec_setup(sp); d <- outcome_long(S$kind)
    cat(sprintf("%-14s units %3d treated %3d cov %2d delta %d cohorts %d-%d kind %-9s y-rows %d\n", sp, nrow(S$units),
                sum(S$units$G >= S$cmin & S$units$G <= S$cmax), ncol(S$X), S$delta, S$cmin, S$cmax, S$kind, nrow(d))) }
} else if (length(args) && args[1] == "sim") {
  sim_rep(as.integer(args[2]))
} else {
  nw <- as.integer(Sys.getenv("N_WORKERS", "8"))
  todo <- SPECS[!file.exists(file.path(D_CHK, paste0("est_", SPECS, ".csv")))]
  if (nzchar(Sys.getenv("SPECS_SUBSET"))) todo <- intersect(todo, strsplit(Sys.getenv("SPECS_SUBSET"), ",")[[1]])
  launch(lapply(todo, function(s) c("est", s)), nw)
  n_sim <- as.integer(Sys.getenv("N_SIM", "0"))
  if (n_sim > 0) {
    reps <- seq_len(n_sim); reps <- reps[!file.exists(file.path(D_CHK, sprintf("sim_%03d.csv", reps)))]
    launch(lapply(reps, function(r) c("sim", r)), nw)
  }
  msg("further checks finished")
}
