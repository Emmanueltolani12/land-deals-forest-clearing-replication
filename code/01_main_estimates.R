# 01_main_estimates.R -- DML staggered difference-in-differences for every zone, outcome and specification
#
# Run:  Rscript code/01_main_estimates.R                   all jobs on N_WORKERS parallel R processes
#       Rscript code/01_main_estimates.R ps <zone> <spec>  propensity scores of one zone and specification
#       Rscript code/01_main_estimates.R est <job>         one job of output/fits/jobs.csv
# Inputs:  data/panel.parquet, covariates.parquet, deals.rds
# Outputs: output/fits/ps/<zone>_<spec>.rds                 cross-fitted propensity scores per cohort and comparison set
#          output/estimates/<zone>_<outcome>_<spec>.csv     event-study and summary estimates
#          output/estimates/gt/<zone>_<outcome>_<spec>.csv  every ATT(g, t) with sample sizes and diagnostics
#
# Specifications:
#   main        operation year from a dated Land Matrix entry (implementation "in operation" or first
#               production area); one anticipation year (base period g - 2); all footprints
#   delta0      no anticipation (base period g - 1)
#   all_timing  adds deals whose operation year is imputed from the contract, conclusion, jobs or crop entries
#   polygons    deals with an outline only (no discs around exact points)
#   no_overlap  drops deals whose footprint lies >= 25 percent inside another deal's footprint
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
source(file.path(ROOT, "code/00_functions.R"))
D_PS <- file.path(D_FIT, "ps"); dir.create(D_PS, showWarnings = FALSE)
dir.create(file.path(D_EST, "gt"), showWarnings = FALSE)
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")   # the R that runs this script

OUT_YEARS <- list(crop = 2001:2022, forest = 2001:2022, loss_cum = 2001:2022, ndvi = 2001:2022, ndvimax = 2001:2022,
                  npp = 2001:2022, burn = 2001:2022, imp = 2001:2018, ntl = 2001:2013, rain = 2001:2022)
SPEC_DELTA <- c(main = 1, delta0 = 0, all_timing = 1, polygons = 1, no_overlap = 1)

jobs_table <- function() {
  main <- CJ(zone = c("in", "r02", "r25"), outcome = names(OUT_YEARS), spec = "main", sorted = FALSE)
  rob <- CJ(zone = "in", outcome = c("crop", "forest", "loss_cum", "ndvimax", "ntl"),
            spec = c("delta0", "all_timing", "polygons", "no_overlap"), sorted = FALSE)
  j <- rbind(main, rob); j[, job := .I]; j[]
}

units_for <- function(spec, zone_sel) {
  dd <- readRDS(file.path(D_DER, "deals.rds"))
  u <- dd[role %in% c("treated", "never", "late")]
  if (spec != "all_timing") u <- u[role != "treated" | t_src %in% "observed"]
  if (spec == "polygons") u <- u[footprint == "polygon"]
  if (spec == "no_overlap") u <- u[overlap_share < 0.25]
  u[, G := fifelse(role == "never", 0L, as.integer(G))]
  cv <- as.data.table(read_parquet(file.path(D_DER, "covariates.parquet")))[zone == zone_sel]
  u <- u[deal_id %in% cv$deal_id]
  X <- as.matrix(cv[match(u$deal_id, deal_id), !c("deal_id", "zone")])
  rownames(X) <- u$deal_id
  list(units = u[, .(id = deal_id, G, iso3)], X = X)
}

run_ps <- function(zone, spec) {
  set.seed(SEED)
  uu <- units_for(spec, zone); units <- uu$units
  delta <- SPEC_DELTA[[spec]]
  folds <- make_folds(units)
  cache <- new.env()
  cohorts <- sort(unique(units$G[units$G >= G_MIN & units$G <= G_MAX]))
  for (g in cohorts) {
    base <- g - 1 - delta
    for (t in Y0:Y1) {
      e <- t - g
      if (e < E_MIN || e > E_MAX || t == base || base < Y0) next
      kk <- paste(g, max(t, base), delta, sep = "_")
      if (!exists(kk, envir = cache, inherits = FALSE)) assign(kk, propensity_gc(g, max(t, base), units, uu$X, folds, delta), envir = cache)
    }
    msg("ps", zone, spec, "cohort", g)
  }
  saveRDS(list(cache = as.list(cache), folds = folds), file.path(D_PS, paste0(zone, "_", spec, ".rds")))
}

run_job <- function(k) {
  jb <- jobs_table()[job == k]
  stem <- paste(jb$zone, jb$outcome, jb$spec, sep = "_")
  t0 <- Sys.time()
  set.seed(SEED)
  uu <- units_for(jb$spec, jb$zone)
  ps <- readRDS(file.path(D_PS, paste0(jb$zone, "_", jb$spec, ".rds")))
  cache <- list2env(ps$cache)
  pan <- as.data.table(read_parquet(file.path(D_DER, "panel.parquet")))[zone == jb$zone]
  dat <- pan[, .(id = deal_id, year, y = get(jb$outcome))]
  cohorts <- sort(unique(uu$units$G[uu$units$G >= G_MIN & uu$units$G <= G_MAX]))
  fit <- dml_sdid(dat, uu$units, uu$X, delta = SPEC_DELTA[[jb$spec]], cohorts = cohorts, folds = ps$folds,
                  ps_cache = cache, years = OUT_YEARS[[jb$outcome]], verbose = FALSE)
  res <- aggregate_es(fit, cluster = "iso3")
  res[, `:=`(zone = jb$zone, outcome = jb$outcome, spec = jb$spec, n_units = fit$N,
             n_cohorts_post = uniqueN(fit$gt[e >= 0, g]), n_deals_treated = sum(uu$units$G %in% cohorts))]
  fwrite(res, file.path(D_EST, paste0(stem, ".csv")))
  fwrite(fit$gt, file.path(D_EST, "gt", paste0(stem, ".csv")))
  saveRDS(fit, file.path(D_FIT, "ps", paste0("fit_", stem, ".rds")))
  msg("job", k, stem, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min |",
      "post", round(res[term == "post", est], 3), "(", round(res[term == "post", se], 3), ")")
}

# ---- parallel launcher: start n R processes on a list of commands, wait for all ----------------
launch <- function(cmds, n_workers) {
  lg <- file.path(ROOT, "logs"); q <- cmds; running <- list()
  while (length(q) || length(running)) {
    running <- running[!vapply(running, function(f) file.exists(f), logical(1))]
    while (length(q) && length(running) < n_workers) {
      c1 <- q[[1]]; q <- q[-1]
      tag <- gsub("[^A-Za-z0-9_]", "_", paste(c1, collapse = "_"))
      done <- file.path(lg, paste0("done_", tag)); unlink(done)
      bat <- file.path(lg, paste0("run_", tag, ".cmd"))
      writeLines(sprintf('"%s" "%s" %s > "%s" 2>&1 & echo done > "%s"', RSCRIPT, file.path(ROOT, "code/01_main_estimates.R"),
                         paste(c1, collapse = " "), file.path(lg, paste0("01_", tag, ".log")), done), bat)
      system2("cmd", c("/c", shQuote(bat, type = "cmd")), wait = FALSE, stdout = FALSE, stderr = FALSE)
      running[[tag]] <- done
    }
    Sys.sleep(10)
  }
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[1] == "ps") {
  run_ps(args[2], args[3])
} else if (length(args) && args[1] == "est") {
  run_job(as.integer(args[2]))
} else {
  nw <- as.integer(Sys.getenv("N_WORKERS", "6"))
  J <- jobs_table(); fwrite(J, file.path(D_FIT, "jobs.csv"))
  sel <- if (nzchar(Sys.getenv("JOBS_SUBSET"))) as.integer(strsplit(Sys.getenv("JOBS_SUBSET"), ",")[[1]]) else J$job
  J <- J[job %in% sel]
  zs <- unique(J[, .(zone, spec)])
  todo_ps <- zs[!file.exists(file.path(D_PS, paste0(zone, "_", spec, ".rds")))]
  if (nrow(todo_ps)) launch(lapply(seq_len(nrow(todo_ps)), function(i) c("ps", todo_ps$zone[i], todo_ps$spec[i])), nw)
  launch(lapply(J$job, function(k) c("est", k)), nw)
  msg("all jobs finished")
}
