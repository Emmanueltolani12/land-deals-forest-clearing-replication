# 05_split_medians.R -- estimates as the median over ten cross-fitting splits
#
# Cross-fitted estimates depend on the random split of deals into folds. Following Chernozhukov et al. (2018),
# every estimate compared in the main text is the median over S = 10 splits, with standard error
#   se_med = sqrt( median_s( se_s^2 + (est_s - est_med)^2 ) ),
# applied term by term: each event time, the mean of years 0-5, the mean before the base year and the anticipation
# year are each the median of that term over splits (so the event-time medians need not average exactly to the
# median of years 0-5). The uniform band uses the median critical value. Split 0 is the estimate of
# 01_main_estimates.R and 02_groups.R; split k = 1..9 draws folds with seed 778 + k and learners with seed SEED + k.
# Estimates (zone_outcome_spec): tree-cover loss and forest share inside footprints in the main specification and
# the four robustness specifications; tree-cover loss in the two rings; tree-cover loss in the four site and crop
# groups (fits kept for the joint group contrasts of 11_checks_summary.R).
# Run:  Rscript code/05_split_medians.R              runs the missing splits on N_WORKERS processes, then aggregates
#       Rscript code/05_split_medians.R est <stem> <k>
# Outputs: output/estimates/seeds/<stem>_s<k>.csv, output/fits/seeds/fit_<stem>_s<k>.rds (k >= 1),
#          output/estimates/<stem>.csv (median, with a column n_splits), output/estimates/seeds/seed_summary.csv
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
source(file.path(ROOT, "code/00_functions.R"))
D_SEED <- file.path(D_EST, "seeds"); dir.create(D_SEED, showWarnings = FALSE)
D_SFIT <- file.path(D_FIT, "seeds"); dir.create(D_SFIT, showWarnings = FALSE)
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
SPECS_ROB <- c("main", "delta0", "all_timing", "polygons", "no_overlap")
STEMS <- c(as.vector(outer(c("in_loss_cum_", "in_forest_"), SPECS_ROB, paste0)),
           "r02_loss_cum_main", "r25_loss_cum_main",
           paste0("in_loss_cum_het_", c("forest", "open", "plant", "other")))
K <- 9

# a learner on too few observations returns the mean (small groups can leave a fold almost empty)
.fp0 <- fit_predict
fit_predict <- function(learner, X, y, Xnew, binary) {
  if (nrow(X) < 5 || length(unique(y)) < 2) return(rep(mean(y), nrow(Xnew)))
  tryCatch(.fp0(learner, X, y, Xnew, binary), error = function(e) rep(mean(y), nrow(Xnew)))
}

parse_stem <- function(stem) {
  zone <- sub("_.*", "", stem)
  outcome <- if (grepl("^[a-z0-9]+_loss_cum_", stem)) "loss_cum" else "forest"
  spec <- sub(paste0("^", zone, "_", outcome, "_"), "", stem)
  list(zone = zone, outcome = outcome, spec = spec)
}

units_for <- function(spec, zone) {       # as in 01_main_estimates.R (main and robustness) and 02_groups.R (groups)
  dd <- as.data.table(readRDS(file.path(D_DER, "deals.rds")))
  cva <- as.data.table(read_parquet(file.path(D_DER, "covariates.parquet"))); cv <- cva[cva$zone == zone]
  u <- dd[role %in% c("treated", "never", "late")]
  if (spec != "all_timing") u <- u[role != "treated" | t_src %in% "observed"]
  if (spec == "polygons") u <- u[footprint == "polygon"]
  if (spec == "no_overlap") u <- u[overlap_share < 0.25]
  if (grepl("^het_", spec)) {
    cin <- as.data.table(read_parquet(file.path(D_DER, "covariates.parquet")))[zone == "in", .(deal_id, b_forest)]
    u <- merge(u, cin, by = "deal_id")
    keep <- switch(spec, het_forest = u$b_forest >= 50, het_open = u$b_forest < 50,
                   het_plant = u$labour_class %in% "labour_intensive", het_other = !(u$labour_class %in% "labour_intensive"))
    u <- u[role != "treated" | keep]
  }
  u[, G := fifelse(role == "never", 0L, as.integer(G))]
  u <- u[deal_id %in% cv$deal_id]
  X <- as.matrix(cv[match(u$deal_id, deal_id), !c("deal_id", "zone")]); rownames(X) <- u$deal_id
  list(units = u[, .(id = deal_id, G, iso3)], X = X)
}

run_split <- function(stem, k) {
  t0 <- Sys.time(); ps <- parse_stem(stem)
  zn <- ps$zone; oc <- ps$outcome; sp <- ps$spec    # plain names: the estimate table has a column p
  uu <- units_for(sp, zn); units <- uu$units
  set.seed(SEED + k)
  folds <- make_folds(units, seed = 778 + k)
  cohorts <- sort(unique(units$G[units$G >= G_MIN & units$G <= G_MAX]))
  pa <- as.data.table(read_parquet(file.path(D_DER, "panel.parquet"))); pan <- pa[pa$zone == zn]
  pan <- data.table(id = pan$deal_id, year = pan$year, y = pan[[oc]])
  fit <- dml_sdid(pan, units, uu$X, delta = if (sp == "delta0") 0 else 1,
                  cohorts = cohorts, folds = folds, years = Y0:Y1, verbose = FALSE)
  saveRDS(fit, file.path(D_SFIT, sprintf("fit_%s_s%d.rds", stem, k)))
  res <- aggregate_es(fit, cluster = "iso3")
  n_tr <- sum(units$G %in% unique(fit$gt$g))
  res$zone <- zn; res$outcome <- oc; res$spec <- sp; res$split <- k; res$n_units <- fit$N; res$n_deals_treated <- n_tr
  fwrite(res, file.path(D_SEED, sprintf("%s_s%d.csv", stem, k)))
  msg("split", stem, k, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min | post",
      round(res[term == "post", est], 3))
}

launch <- function(cmds, n_workers) {
  lg <- file.path(ROOT, "logs"); q <- cmds; running <- list()
  while (length(q) || length(running)) {
    running <- running[!vapply(running, function(f) file.exists(f), logical(1))]
    while (length(q) && length(running) < n_workers) {
      c1 <- q[[1]]; q <- q[-1]
      tag <- gsub("[^A-Za-z0-9_]", "_", paste(c1, collapse = "_"))
      done <- file.path(lg, paste0("done_seed_", tag)); unlink(done)
      bat <- file.path(lg, paste0("run_seed_", tag, ".cmd"))
      writeLines(sprintf('"%s" "%s" %s > "%s" 2>&1 & echo done > "%s"', RSCRIPT, file.path(ROOT, "code/05_split_medians.R"),
                         paste(c1, collapse = " "), file.path(lg, paste0("05_", tag, ".log")), done), bat)
      system2("cmd", c("/c", shQuote(bat, type = "cmd")), wait = FALSE, stdout = FALSE, stderr = FALSE)
      running[[tag]] <- done
    }
    Sys.sleep(10)
  }
}

aggregate_splits <- function(stem) {
  f0 <- file.path(D_EST, paste0(stem, ".csv")); s0 <- file.path(D_SEED, paste0(stem, "_s0.csv"))
  cur <- fread(f0)
  if (!"n_splits" %in% names(cur)) fwrite(cur[, split := 0L], s0)          # a fresh split-0 estimate from 01_main_estimates.R or 02_groups.R
  S <- rbindlist(lapply(0:K, function(k) fread(file.path(D_SEED, sprintf("%s_s%d.csv", stem, k)))), fill = TRUE)
  base <- fread(s0)[, .(term, e, y_pre_treat, zone, outcome, spec)]
  keepc <- intersect(c("n_units", "n_cohorts_post", "n_deals_treated", "n_cells_post"), names(fread(s0)))
  extra <- fread(s0)[, c("term", keepc), with = FALSE]
  med <- S[, { m <- median(est)
    list(est = m, se = sqrt(median(se^2 + (est - m)^2)), se_analytic = sqrt(median(se_analytic^2 + (est - m)^2)),
         se_country = sqrt(median(se_country^2 + (est - m)^2)), crit_unif = median(crit_unif),
         est_min = min(est), est_max = max(est)) }, by = term]
  med[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)))]
  med <- merge(base, med, by = "term", sort = FALSE)
  med[!is.na(e), `:=`(lo_unif = est - crit_unif * se, hi_unif = est + crit_unif * se)]
  med <- merge(med, extra, by = "term", sort = FALSE)
  med[, n_splits := K + 1L]
  setcolorder(med, c("term", "e", "est", "se", "se_analytic", "se_country", "lo", "hi", "p", "lo_unif", "hi_unif", "crit_unif",
                     "y_pre_treat", "zone", "outcome", "spec"))
  fwrite(med, f0)
  S[term == "post", .(stem = stem, split = seq_len(.N) - 1L, est, se)]
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[1] == "est") {
  run_split(args[2], as.integer(args[3]))
} else {
  todo <- CJ(stem = STEMS, k = 1:K)[!file.exists(file.path(D_SEED, sprintf("%s_s%d.csv", stem, k)))]
  if (nrow(todo)) launch(lapply(seq_len(nrow(todo)), function(i) c("est", todo$stem[i], todo$k[i])),
                         as.integer(Sys.getenv("N_WORKERS", "6")))
  summ <- rbindlist(lapply(STEMS, aggregate_splits))
  fwrite(summ, file.path(D_SEED, "seed_summary.csv"))
  print(summ[, .(median = median(est), min = min(est), max = max(est)), by = stem])
}
