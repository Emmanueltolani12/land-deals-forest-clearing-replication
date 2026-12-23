# 11_checks_summary.R -- summary of the further checks: medians over ten splits, joint contrasts between groups,
# area and carbon at a fixed horizon, ranges over seeds and countries, Monte Carlo summaries
# Inputs:  output/checks/est_*.csv, gt_*.csv, inference_*.csv, landcover_*.csv, sim_*.csv, simsplit_*.csv;
#          output/fits/checks/fit_*.rds; output/estimates/in_loss_cum_main.csv, bench_in_loss_cum.csv
# Outputs: output/checks/checks_summary.csv (one row per check), output/checks/checks_numbers.json
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
suppressPackageStartupMessages(library(jsonlite))
D_CHK <- file.path(ROOT, "output/checks"); D_CFIT <- file.path(D_FIT, "checks")

main <- fread(file.path(D_EST, "in_loss_cum_main.csv"))
s0 <- file.path(D_EST, "seeds", "in_loss_cum_main_s0.csv")      # the checks use one draw of folds: compare with draw 0
if (file.exists(s0)) main <- fread(s0)
get <- function(spec) { f <- file.path(D_CHK, paste0("est_", spec, ".csv")); if (file.exists(f)) fread(f) }
n_est <- function(spec) {     # operating deals in cohorts that enter the estimates (cohorts with a year-0 cell)
  f <- if (spec == "main") file.path(D_EST, "gt", "in_loss_cum_main.csv") else file.path(D_CHK, paste0("gt_", sub("_median$", "", spec), ".csv"))
  if (!file.exists(f)) return(NA_integer_); g <- fread(f); as.integer(g[e == 0, sum(n_treat)]) }
row <- function(group, label, spec, d = NULL) {
  d <- if (is.null(d)) get(spec) else d
  if (is.null(d)) return(data.table(group, label, spec, est = NA_real_))
  p <- d[term == "post"]; pr <- d[term == "pre"]; a <- d[term == "e-1"]; e5 <- d[term == "e5"]
  data.table(group, label, spec, est = p$est, se = p$se, p = p$p, se_country = p$se_country,
             pre = pr$est, pre_se = pr$se, ant = a$est, ant_se = a$se, e5 = if (nrow(e5)) e5$est else NA_real_,
             e5_se = if (nrow(e5)) e5$se else NA_real_, n_units = d$n_units[1],
             n_treated = if ("n_treated" %in% names(d)) d$n_treated[1] else d$n_deals_treated[1], n_treated_est = n_est(spec))
}
R <- list(row("Main", "Main specification", "main", main))
add <- function(...) R[[length(R) + 1]] <<- row(...)
add("Timing", "Anticipation 1 year, cohorts 2005-2020", "d1c")
add("Timing", "Anticipation 2 years, cohorts 2005-2020", "d2c")
add("Timing", "Anticipation 3 years, cohorts 2005-2020", "d3c")
add("Timing", "Dated by contract year (same deals)", "contract")
add("Comparison", "Contract concluded by base year (treated and comparison)", "allocated")
add("Comparison", "Never-operating and post-2020 deals only", "never")
add("Covariates", "Only covariates fixed before operation (31)", "cov_strict")
add("Covariates", "Without reporting-based covariates (46)", "cov_noreport")
add("Covariates", "DML with the benchmark's short list (7)", "cov_short")
add("Covariates", "Lasso as only learner", "lasso")
add("Shocks", "Footprint minus 2-5 km ring", "localdiff")
add("Dynamics", "Balanced cohorts 2004-2017", "balanced")
add("Dynamics", "Yearly loss (not cumulative)", "annual")
add("Outcome", "Loss on pixels with tree cover >= 30% in 2000", "loss_tc30")
add("Outcome", "Loss on pixels with tree cover >= 50% in 2000", "loss_tc50")
add("Outcome", "Cropland, herbaceous (classes 10, 11)", "crop_herb")
add("Outcome", "Cropland, tree or shrub cover (class 12)", "crop_tree")
add("Outcome", "Cropland, irrigated (class 20)", "crop_irr")
add("Sample", "Point-located deals only", "points")
add("Sample", "Without former large-scale commercial agriculture", "noestate")
add("Footprint", "Outlined deals, outline", "polyref")
add("Footprint", "Outlined deals, disc around reported point", "disc_poly")
add("Footprint", "Point deals, radius cap 2 km", "cap2")
add("Footprint", "Point deals, radius cap 5 km", "cap5")
add("Area", "Hectares lost inside footprint (balanced)", "ha_in")
add("Area", "Hectares lost in both rings (balanced)", "ha_out")
add("Area", "Area-weighted share, footprint (balanced)", "areaw_in")
add("Area", "Area-weighted share, both rings (balanced)", "areaw_out")
add("Comparison", "Later-operating deals only (rerun with small-cell guard)", "notyet")
for (h in c("forest", "open", "plant", "other")) add("Groups", paste("Group refit:", h), paste0("het_", h))
add("Timing", "Common deals, dated by operation", "cs_oper")
add("Timing", "Common deals, dated by contract", "cs_contract")
add("Siting", "Loss per unit of 2000 tree cover, all", "rel_all")
add("Siting", "Loss per unit of 2000 tree cover, forested sites", "rel_forest")
add("Siting", "Loss per unit of 2000 tree cover, open sites", "rel_open")
add("Siting", "Forest >= 50% in the base year", "base_forest")
add("Siting", "Forest < 50% in the base year", "base_open")
for (k in 1:3) add("Siting", paste("Tercile of forest cover in 2001-02:", k), paste0("terc", k))
# medians over ten cross-fitting splits for the checks reported in the main text (split 0 = the check itself)
SPLIT_SPECS <- c("cov_strict", "allocated", "d1c", "d2c", "cs_oper", "cs_contract", "rel_forest", "rel_open", "base_forest", "base_open")
med_spec <- function(spec) {
  fs <- c(file.path(D_CHK, paste0("est_", spec, ".csv")), file.path(D_CHK, sprintf("est_%s__s%d.csv", spec, 1:9)))
  if (!all(file.exists(fs))) return(NULL)
  S <- rbindlist(lapply(fs, fread), fill = TRUE)
  med <- S[, { m <- median(est); list(est = m, se = sqrt(median(se^2 + (est - m)^2)),
                                      se_country = sqrt(median(se_country^2 + (est - m)^2)), est_min = min(est), est_max = max(est)) }, by = term]
  med[, p := 2 * pnorm(-abs(est / se))]
  d0 <- fread(fs[1]); med[, `:=`(n_units = d0$n_units[1], n_treated = d0$n_treated[1])]
  fwrite(med, file.path(D_CHK, paste0("est_", spec, "_median.csv"))); med
}
for (sp_ in SPLIT_SPECS) if (!is.null(med_spec(sp_))) add("Median of 10 splits", paste(sp_, "(median)"), paste0(sp_, "_median"))
lo <- grep("^est_loco_", list.files(D_CHK), value = TRUE)
for (f in lo) { s <- sub("est_(.*)\\.csv", "\\1", f); add("Leave one country out", s, s) }
sd_ <- grep("^est_seed_", list.files(D_CHK), value = TRUE)
for (f in sd_) { s <- sub("est_(.*)\\.csv", "\\1", f); add("Seeds", s, s) }
tab <- rbindlist(R, fill = TRUE)
fwrite(tab, file.path(D_CHK, "checks_summary.csv"))

num <- list()
# joint contrasts between groups with the shared comparison deals (influence functions aligned by deal)
post_contrib <- function(spec, f = file.path(D_CFIT, paste0("fit_", spec, ".rds"))) {
  if (!file.exists(f)) return(NULL)
  fit <- readRDS(f); gt <- fit$gt; inf <- fit$inf; N <- fit$N; units <- fit$units
  ng <- units[G > 0, .N, by = G]; pg <- setNames(ng$N / N, ng$G); Gi <- units$G
  IFs <- sapply(0:5, function(ev) { rows <- which(gt$e == ev); p <- pg[as.character(gt$g[rows])]; w <- p / sum(p)
    IF <- as.numeric(inf[, rows, drop = FALSE] %*% w)
    ind <- matrix(vapply(gt$g[rows], function(gg) as.numeric(Gi == gg), numeric(N)), nrow = N)
    w1 <- sweep(ind, 2, p) / sum(p); w2 <- matrix(rowSums(sweep(ind, 2, p)), ncol = 1) %*% matrix(p / sum(p)^2, nrow = 1)
    IF + as.numeric((w1 - w2) %*% gt$att[rows]) })
  est <- mean(sapply(0:5, function(ev) { rows <- which(gt$e == ev); p <- pg[as.character(gt$g[rows])]; sum(p / sum(p) * gt$att[rows]) }))
  list(est = est, c = setNames(rowMeans(IFs) / N, as.character(units$id)))
}
contrast <- function(a, b, fa = file.path(D_CFIT, paste0("fit_", a, ".rds")), fb = file.path(D_CFIT, paste0("fit_", b, ".rds"))) {
  A <- post_contrib(a, fa); B <- post_contrib(b, fb); if (is.null(A) || is.null(B)) return(NULL)
  ids <- union(names(A$c), names(B$c)); ca <- setNames(numeric(length(ids)), ids); cb <- ca
  ca[names(A$c)] <- A$c; cb[names(B$c)] <- B$c
  d <- A$est - B$est; se_j <- sqrt(sum((ca - cb)^2)); se_i <- sqrt(sum(A$c^2) + sum(B$c^2))
  list(diff = d, se_joint = se_j, se_indep = se_i, p_joint = 2 * pnorm(-abs(d / se_j)), cor = sum(ca * cb) / sqrt(sum(ca^2) * sum(cb^2)))
}
num$contrast_forest_open <- contrast("het_forest", "het_open")
num$contrast_plant_other <- contrast("het_plant", "het_other")
num$contrast_forest_open_fs <- contrast("fs_het_forest", "fs_het_open")   # forest share
# the same contrasts over ten splits: joint SE in each split, then the median and its standard error
contrast_med <- function(a, b, path_k) {
  C <- rbindlist(lapply(0:9, function(k) { r <- contrast(a, b, path_k(a, k), path_k(b, k)); if (is.null(r)) return(NULL)
    data.table(k = k, d = r$diff, se = r$se_joint) }))
  if (nrow(C) < 10) return(NULL)
  m <- median(C$d); se <- sqrt(median(C$se^2 + (C$d - m)^2))
  list(diff = m, se = se, p = 2 * pnorm(-abs(m / se)), min = min(C$d), max = max(C$d))
}
grp_path <- function(spec, k) if (k == 0) file.path(D_CFIT, paste0("fit_", spec, ".rds")) else
  file.path(D_FIT, "seeds", sprintf("fit_in_loss_cum_%s_s%d.rds", spec, k))
chk_path <- function(spec, k) file.path(D_CFIT, if (k == 0) paste0("fit_", spec, ".rds") else sprintf("fit_%s__s%d.rds", spec, k))
num$contrast_forest_open_med <- contrast_med("het_forest", "het_open", grp_path)
num$contrast_plant_other_med <- contrast_med("het_plant", "het_other", grp_path)
num$contrast_oper_contract_med <- contrast_med("cs_oper", "cs_contract", chk_path)
num$contrast_relforest_relopen_med <- contrast_med("rel_forest", "rel_open", chk_path)
num$contrast_baseforest_baseopen_med <- contrast_med("base_forest", "base_open", chk_path)
# area and carbon at a fixed horizon (year 5, cohorts observed to year 5)
hi <- get("ha_in"); ho <- get("ha_out")
if (!is.null(hi)) {
  n_bal <- hi$n_treated[1]
  dd <- as.data.table(readRDS(file.path(D_DER, "deals.rds")))[role == "treated" & t_src %in% "observed" & G <= 2017]
  fp_bal <- sum(dd$fp_ha)
  den <- fread(file.path(D_CHK, "landcover_density.csv"))
  dens <- c(forest_cells = 48.5, cleared_pixels = den[period == "operating, from year -1", density_MgC_ha])
  e5 <- hi[term == "e5"]
  num$area <- list(ha_per_deal_e5 = e5$est, ha_per_deal_e5_se = e5$se, ha_per_deal_mean05 = hi[term == "post", est],
                   n_deals = n_bal, footprint_ha = fp_bal, total_ha_e5 = e5$est * n_bal, total_ha_e5_lo = (e5$est - 1.96 * e5$se) * n_bal,
                   total_ha_e5_hi = (e5$est + 1.96 * e5$se) * n_bal, share_of_footprint_e5 = 100 * e5$est * n_bal / fp_bal,
                   co2_mt = lapply(dens, function(c) e5$est * n_bal * c * 44 / 12 / 1e6),
                   usd_bn = lapply(dens, function(c) e5$est * n_bal * c * 44 / 12 * 185 / 1e9),
                   usd_per_ha_fp = lapply(dens, function(c) e5$est * n_bal * c * 44 / 12 * 185 / fp_bal))
  if (!is.null(ho)) num$area$outside_ha_per_deal_e5 <- ho[term == "e5", est]
  if (!is.null(ho)) num$area$outside_ha_per_deal_e5_se <- ho[term == "e5", se]
  if (!is.null(ho)) num$area$outside_ha_per_deal_mean05 <- ho[term == "post", est]
  if (!is.null(ho)) num$area$outside_ha_per_deal_mean05_hi <- ho[term == "post", hi]
}
# seeds and leave-one-country-out ranges
s <- tab[group %in% c("Seeds", "Main")]; num$seeds <- list(n = nrow(s), mean = mean(s$est), sd = sd(s$est), min = min(s$est), max = max(s$est))
l <- tab[group == "Leave one country out"]
if (nrow(l)) num$loco <- list(min = min(l$est), max = max(l$est), min_country = l$spec[which.min(l$est)],
                              max_country = l$spec[which.max(l$est)], all_p_below_05 = all(l$p < 0.05))
# Monte Carlo
sims <- list.files(D_CHK, pattern = "^sim_[0-9]+\\.csv$", full.names = TRUE)
if (length(sims)) {
  S <- rbindlist(lapply(sims, fread))
  num$sim <- S[, .(reps = .N, mean_est = mean(est), true = true[1], bias = mean(est - true), sd_est = sd(est),
                   mean_se = mean(se), coverage = mean(abs(est - true) <= 1.96 * se),
                   coverage_country = mean(abs(est - true) <= 1.96 * se_country)), by = term]
}
# Monte Carlo of the estimation procedure (10_simulation_splits.R): first split and median of ten splits
ss <- list.files(D_CHK, pattern = "^simsplit_[0-9]+\\.csv$", full.names = TRUE)
if (length(ss)) {
  S2 <- rbindlist(lapply(ss, fread))
  num$simsplit <- S2[, .(reps = .N, mean_est = mean(est), true = true[1], bias = mean(est - true), sd_est = sd(est),
                         mean_se = mean(se), coverage = mean(abs(est - true) <= 1.96 * se),
                         coverage_country = mean(abs(est - true) <= 1.96 * se_country),
                         # standard errors scaled up by spread / mean standard error: coverage in the same samples, and in one half
                         # of the samples with the factor taken from the other half
                         coverage_scaled = mean(abs(est - true) <= 1.96 * se * sd(est) / mean(se)),
                         coverage_scaled_half = { h <- rep(1:2, length.out = .N); f <- tapply(est, h, sd) / tapply(se, h, mean)
                           mean(abs(est - true) <= 1.96 * se * f[3 - h]) }), by = .(method, term)]
}
write_json(num, file.path(D_CHK, "checks_numbers.json"), auto_unbox = TRUE, digits = 6, pretty = TRUE)
print(tab[, .(group, label, est = round(est, 2), se = round(se, 2), p = round(p, 3), pre = round(pre, 2), ant = round(ant, 2), e5 = round(e5, 2), n_treated)])
print(num)
