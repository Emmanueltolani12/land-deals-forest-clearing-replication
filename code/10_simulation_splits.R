# 10_simulation_splits.R -- Monte Carlo of the estimation procedure (median over ten cross-fitting splits)
#
# Design as in 07_further_checks.R sim_rep(): the observed cohort sizes (2004-2020), 48 never-operating units,
# 25 countries with country-by-year shocks, ten covariates, selection into treatment and timing and outcome trends that
# depend on the covariates; true effects 0.5 in year -1 and 1.5 + 0.7 min(e, 5) from year 0 (mean of years 0-5 3.25).
# Noise is scaled up (idiosyncratic sd 6, country-year sd 4) so that the standard error of the mean effect in years
# 0-5 is close to the one in the data (about 1). Each replication runs the estimator on ten splits (folds seed
# 778 + k, learner seed SEED + k, k = 0..9) and records the first split and the median with its standard error.
# Run:  Rscript code/10_simulation_splits.R            N_REPS replications (default 300) on N_WORKERS processes
#       Rscript code/10_simulation_splits.R rep <r>
# Outputs: output/checks/simsplit_<r>.csv (summarised by 11_checks_summary.R)
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
source(file.path(ROOT, "code/00_functions.R"))
D_CHK <- file.path(ROOT, "output/checks"); dir.create(D_CHK, showWarnings = FALSE, recursive = TRUE)
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
NOISE <- 10; K <- 9

sim_rep <- function(r) {
  t0 <- Sys.time()
  set.seed(SEED + 2000 + r)
  deals <- as.data.table(readRDS(file.path(D_DER, "deals.rds")))
  sizes <- deals[role == "treated" & t_src %in% "observed" & G >= 2004 & G <= 2020, .N, by = G][order(G)]
  n_t <- sum(sizes$N); N <- n_t + 48; years <- Y0:Y1
  X <- matrix(rnorm(N * 10), N, 10, dimnames = list(as.character(1:N), paste0("x", 1:10)))
  score <- 0.8 * X[, 1] - 0.6 * X[, 2] + 0.4 * X[, 3] * (X[, 4] > 0)
  rk <- rank(score + rnorm(N, sd = 0.5))
  G <- integer(N); tr <- order(-rk)[1:n_t]
  G[tr] <- rep(sizes$G, sizes$N)[rank(-rk[tr] + rnorm(n_t, sd = 30), ties.method = "first")]
  ctry <- sample(1:25, N, replace = TRUE)
  units <- data.table(id = 1:N, G = G, iso3 = paste0("C", ctry))
  te <- function(e) ifelse(e == -1, 0.5, ifelse(e >= 0, 1.5 + 0.7 * pmin(e, 5), 0))
  shock <- CJ(c = 1:25, year = years); shock[, s := rnorm(.N, sd = 0.4 * NOISE)]
  dat <- CJ(id = 1:N, year = years)
  a_u <- rnorm(N); trend_u <- 0.15 * X[, 1] + 0.10 * X[, 2]^2 - 0.10 * X[, 5]
  dat[, `:=`(c = ctry[id], a = a_u[id], trend = trend_u[id], G = G[id])]
  dat <- merge(dat, shock, by = c("c", "year"))
  dat[, y := 5 + a + trend * (year - 2001) + s + rnorm(.N, sd = 0.6 * NOISE) + fifelse(G > 0, te(year - G), 0)]
  cohorts <- sort(unique(G[G > 0]))
  true <- c(post = mean(te(0:5)), pre = 0, `e-1` = 0.5)
  S <- rbindlist(lapply(0:K, function(k) {
    set.seed(SEED + k)
    fit <- dml_sdid(dat[, .(id, year, y)], units, X, delta = 1, cohorts = cohorts, folds = make_folds(units, seed = 778 + k), verbose = FALSE)
    aggregate_es(fit, B = 499, cluster = "iso3")[term %in% names(true), .(term, est, se, se_country, split = k)]
  }))
  med <- S[, { m <- median(est); list(est = m, se = sqrt(median(se^2 + (est - m)^2)),
                                      se_country = sqrt(median(se_country^2 + (est - m)^2))) }, by = term]
  out <- rbind(S[split == 0, .(rep = r, method = "first split", term, true = true[term], est, se, se_country)],
               med[, .(rep = r, method = "median of 10", term, true = true[term], est, se, se_country)])
  fwrite(out, file.path(D_CHK, sprintf("simsplit_%03d.csv", r)))
  msg("simsplit", r, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min; median post",
      round(med[term == "post", est], 2), "(", round(med[term == "post", se], 2), ")")
}

launch <- function(cmds, n_workers) {
  lg <- file.path(ROOT, "logs"); q <- cmds; running <- list()
  while (length(q) || length(running)) {
    running <- running[!vapply(running, function(f) file.exists(f), logical(1))]
    while (length(q) && length(running) < n_workers) {
      c1 <- q[[1]]; q <- q[-1]
      tag <- gsub("[^A-Za-z0-9_]", "_", paste(c1, collapse = "_"))
      done <- file.path(lg, paste0("done_simsplit_", tag)); unlink(done)
      bat <- file.path(lg, paste0("run_simsplit_", tag, ".cmd"))
      writeLines(sprintf('"%s" "%s" %s > "%s" 2>&1 & echo done > "%s"', RSCRIPT, file.path(ROOT, "code/10_simulation_splits.R"),
                         paste(c1, collapse = " "), file.path(lg, paste0("10_", tag, ".log")), done), bat)
      system2("cmd", c("/c", shQuote(bat, type = "cmd")), wait = FALSE, stdout = FALSE, stderr = FALSE)
      running[[tag]] <- done
    }
    Sys.sleep(10)
  }
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[1] == "rep") {
  sim_rep(as.integer(args[2]))
} else {
  reps <- if (nzchar(Sys.getenv("REPS_LIST"))) as.integer(strsplit(Sys.getenv("REPS_LIST"), ",")[[1]]) else seq_len(as.integer(Sys.getenv("N_REPS", "300")))
  reps <- reps[!file.exists(file.path(D_CHK, sprintf("simsplit_%03d.csv", reps)))]
  launch(lapply(reps, function(r) c("rep", r)), as.integer(Sys.getenv("N_WORKERS", "3")))
  msg("simsplit replications finished")
}
