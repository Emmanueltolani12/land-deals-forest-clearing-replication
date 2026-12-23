# 15_paper_tables.R -- every table of the paper and its appendix, and every number quoted in the text
#
# Inputs:  output/estimates/*.csv and output/estimates/gt/*.csv, output/checks/, output/numbers.json,
#          output/numbers_carbon.json, data/deals.rds, covariates.parquet, sample_funnel.csv
# Outputs: output/tables/numbers.tex          \resdef{key}{value}; the paper prints them with \res{key}
#          output/tables/latex/<table>.tex    tables (stars, standard errors in parentheses)
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
suppressPackageStartupMessages({library(jsonlite); library(arrow)})

STYLES <- "latex"
for (s in STYLES) dir.create(file.path(D_TAB, s), showWarnings = FALSE, recursive = TRUE)
OUT <- c("loss_cum", "forest", "crop", "ndvimax", "ndvi", "npp", "burn", "imp", "ntl", "rain")
LAB <- c(loss_cum = "Tree-cover loss|since 2001 (\\% of area)", forest = "Forest (\\% of area)",
         crop = "Cropland (\\% of area)", ndvimax = "Peak NDVI", ndvi = "Mean NDVI",
         npp = "Net primary production (g C m$^{-2}$)", burn = "Burned area (\\% of area)",
         imp = "Impervious surface (\\% of area)", ntl = "Night lights (digital number)",
         rain = "Rainfall (mm)")
SHORT <- c(loss_cum = "Tree-cover loss", forest = "Forest", crop = "Cropland", ndvimax = "Peak NDVI",
           ndvi = "Mean NDVI", npp = "NPP", burn = "Burned area", imp = "Impervious", ntl = "Night lights",
           rain = "Rainfall")
GROUPS <- list("Land cover" = c("loss_cum", "forest", "crop"), "Vegetation" = c("ndvimax", "ndvi", "npp"),
               "Fire, building and light" = c("burn", "imp", "ntl"), "Placebo" = "rain")
dig <- function(o) if (o %in% c("ndvi", "ndvimax")) 3 else if (o %in% c("npp", "rain")) 1 else 2
rd  <- function(z, o, s = "main") { f <- file.path(D_EST, sprintf("%s_%s_%s.csv", z, o, s)); if (file.exists(f)) fread(f) }
rb  <- function(z, o) fread(file.path(D_EST, sprintf("bench_%s_%s.csv", z, o)))
pv  <- function(est, se) 2 * pnorm(-abs(est / se))

# ------------------------------------------------------------------ number formatting
fmt  <- function(x, d = 2, comma = TRUE) ifelse(is.na(x), "", formatC(ifelse(round(x, d) == 0, 0, x), format = "f", digits = d, big.mark = if (comma) "{,}" else ""))
tnum <- function(x, d = 2) ifelse(is.na(x), "", ifelse(round(x, d) < 0, paste0("$-$", fmt(abs(x), d)), fmt(abs(round(x, d)), d)))   # table cells; no "-0.000"
star <- function(p) ifelse(p < 0.01, "$^{***}$", ifelse(p < 0.05, "$^{**}$", ifelse(p < 0.1, "$^{*}$", "")))
pfmt <- function(p) ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))
est_cells <- function(est, se, d, style) {
  list(top = paste0(tnum(est, d), star(pv(est, se))), bot = paste0("(", fmt(se, d), ")"))
}

# ------------------------------------------------------------------ LaTeX table writer
CAP <- function(style, title, sentence) sentence
NOTE_LEAD <- c(latex = "\\textit{Notes:} ")
SIGKEY <- "$^{*}$ $p<0.1$, $^{**}$ $p<0.05$, $^{***}$ $p<0.01$."
write_tab <- function(style, name, label, title, sentence, colspec, head, rows, note, size = "\\small", wide = FALSE, sep = NULL) {
  body <- character(0)
  for (i in seq_along(rows)) {
    body <- c(body, rows[[i]])
    if (i < length(rows) && !identical(attr(rows[[i]], "nosep"), TRUE)) body <- c(body, "\\rowsep")
  }
  tex <- c(sprintf("\\begin{table}[!htbp]\\centering%s", size),
           sprintf("\\caption{%s}\\label{%s}", CAP(style, title, sentence), label),
           if (!is.null(sep)) sprintf("\\setlength{\\tabcolsep}{%spt}", sep) else NULL,
           sprintf("\\begin{tabular}{%s}", colspec), "\\toprule", head, "\\midrule", body, "\\bottomrule",
           "\\end{tabular}",
           sprintf("\\par\\vspace{3pt}\\parbox{\\linewidth}{\\footnotesize %s%s}", NOTE_LEAD[style], note),
           "\\end{table}")
  writeLines(tex, file.path(D_TAB, style, paste0(name, ".tex")), useBytes = TRUE)
}
row2 <- function(label, cells, d = NULL) {  # estimate row + standard error (or CI) row, kept together
  if (!grepl("|", label, fixed = TRUE)) label <- sub(" (\\([^()]*\\))$", "|\\1", label)   # "a (unit)": unit on line 2
  lb <- strsplit(label, "|", fixed = TRUE)[[1]]                                                # "a|b": b on line 2
  if (length(lb) < 2) lb <- c(lb, "")
  r <- c(paste(c(lb[1], sapply(cells, `[[`, "top")), collapse = " & "), "\\\\",
         paste(c(lb[2], sapply(cells, `[[`, "bot")), collapse = " & "), "\\\\")
  c(paste(r[1:2], collapse = " "), paste(r[3:4], collapse = " "))
}
panel_head <- function(txt, ncol) { r <- sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\", ncol, txt); attr(r, "nosep") <- TRUE; r }

# ------------------------------------------------------------------ data
num <- fromJSON("output/numbers.json")
cbn <- fromJSON("output/numbers_carbon.json")
dd  <- as.data.table(readRDS(file.path(D_DER, "deals.rds")))
cv  <- as.data.table(read_parquet(file.path(D_DER, "covariates.parquet")))[zone == "in"]
fun <- fread(file.path(D_DER, "sample_funnel.csv"))
dd  <- merge(dd, cv, by = "deal_id", suffixes = c("", ".cv"))
main_s <- dd[role %in% c("never", "late") | (role == "treated" & t_src %in% "observed")]
main_s[, grp := fifelse(role == "treated", "treated", "comparison")]

# estimates at full precision from the estimate files (numbers.json keeps four decimals, which can flip a rounding)
for (z in c("in", "r02", "r25")) for (o in OUT) {
  m <- rd(z, o); if (is.null(m)) next
  b <- rb(z, o); k <- paste(z, o, sep = "_")
  num[[paste0(k, "_post")]] <- m[term == "post", est]; num[[paste0(k, "_post_se")]] <- m[term == "post", se]
  num[[paste0(k, "_post_se_country")]] <- m[term == "post", se_country]
  num[[paste0(k, "_pre")]] <- m[term == "pre", est]; num[[paste0(k, "_pre_se")]] <- m[term == "pre", se]
  num[[paste0(k, "_ant")]] <- m[term == "e-1", est]; num[[paste0(k, "_ant_se")]] <- m[term == "e-1", se]
  num[[paste0(k, "_premean")]] <- m$y_pre_treat[1]
  num[[paste0(k, "_hi")]] <- m[term == "post", hi]; num[[paste0(k, "_lo")]] <- m[term == "post", lo]
  for (ev in c(0, 3, 5, 8)) num[[paste0(k, "_e", ev)]] <- m[e == ev, est]
  for (md in c("none", "dr")) if (nrow(b[model == md & term == "post"])) {
    num[[sprintf("cs_%s_%s", md, k)]] <- b[model == md & term == "post", est]
    num[[sprintf("cs_%s_%s_se", md, k)]] <- b[model == md & term == "post", se] }
}
for (o in c("loss_cum", "forest", "crop", "ndvimax", "ntl")) for (sp in c("main", "delta0", "all_timing", "polygons", "no_overlap")) {
  m <- rd("in", o, sp)[term == "post"]; num[[sprintf("rob_%s_%s", o, sp)]] <- m$est; num[[sprintf("rob_%s_%s_se", o, sp)]] <- m$se }
for (h in c("plant", "other", "forest", "open")) for (o in c("loss_cum", "forest", "crop")) {
  m <- rd("in", o, paste0("het_", h)); num[[sprintf("het_%s_%s", h, o)]] <- m[term == "post", est]
  num[[sprintf("het_%s_%s_se", h, o)]] <- m[term == "post", se]; num[[sprintf("het_%s_n", h)]] <- m$n_deals_treated[1] }

R <- list()   # numbers for numbers.tex: key -> formatted string
put <- function(k, v) R[[k]] <<- v

# ---- numbers.json, formatted by type
for (k in names(num)) {
  v <- num[[k]]
  if (!is.numeric(v) || length(v) != 1) next
  o <- regmatches(k, regexpr(paste(OUT, collapse = "|"), k))
  d <- if (length(o)) dig(o) else 2
  if (grepl("^n_|median_fp_ha|^cohort_|_n$", k)) put(k, fmt(v, 0, comma = !grepl("^cohort_", k)))
  else if (k == "share_clipped") put(k, fmt(100 * v, 1))
  else if (k == "ess_comp_median") put(k, fmt(v, 0))
  else if (grepl("^het_", k)) put(k, fmt(v, 2))
  else if (grepl("_premean$", k)) put(k, fmt(v, if (d == 2) 1 else d))
  else put(k, fmt(v, d))
}
# derived: P values, relative effects, absolute values, 95% CIs of the mean effect in years 0-5
for (z in c("in", "r02", "r25")) for (o in OUT) {
  b <- paste(z, o, sep = "_"); e <- num[[paste0(b, "_post")]]; s <- num[[paste0(b, "_post_se")]]
  if (is.null(e)) next
  d <- dig(o)
  put(paste0(b, "_p"), pfmt(pv(e, s)))
  put(paste0(b, "_abs"), fmt(abs(e), d))
  put(paste0(b, "_pctbase"), fmt(100 * e / num[[paste0(b, "_premean")]], 0))
  put(paste0(b, "_pre_p"), pfmt(pv(num[[paste0(b, "_pre")]], num[[paste0(b, "_pre_se")]])))
  put(paste0(b, "_ant_p"), pfmt(pv(num[[paste0(b, "_ant")]], num[[paste0(b, "_ant_se")]])))
  put(paste0(b, "_hiabs"), fmt(abs(num[[paste0(b, "_hi")]]), d))
  put(paste0(b, "_loabs"), fmt(abs(num[[paste0(b, "_lo")]]), d))
  m <- rd(z, o)
  for (ev in -6:8) if (ev != -2) {
    r <- m[e == ev]
    if (nrow(r)) { put(sprintf("%s_es%s", b, ifelse(ev < 0, paste0("m", -ev), ev)), fmt(r$est, d))
                   put(sprintf("%s_es%s_se", b, ifelse(ev < 0, paste0("m", -ev), ev)), fmt(r$se, d)) }
  }
  put(paste0(b, "_crit"), fmt(m$crit_unif[1], 2))
}
for (o in c("loss_cum", "forest", "crop")) for (h in c("plant", "other", "forest", "open")) {
  e <- num[[sprintf("het_%s_%s", h, o)]]; s <- num[[sprintf("het_%s_%s_se", h, o)]]
  put(sprintf("het_%s_%s_p", h, o), pfmt(pv(e, s)))
  put(sprintf("het_%s_%s_abs", h, o), fmt(abs(e), 2))
}
for (k in c("loss_cum", "forest")) {
  dfo <- num[[paste0("het_forest_", k)]] - num[[paste0("het_open_", k)]]
  sfo <- sqrt(num[[paste0("het_forest_", k, "_se")]]^2 + num[[paste0("het_open_", k, "_se")]]^2)
  put(paste0("het_diff_", k), fmt(dfo, 2)); put(paste0("het_diff_", k, "_se"), fmt(sfo, 2))
  put(paste0("het_diff_", k, "_p"), pfmt(pv(dfo, sfo)))
}
put("het_forest_ratio", fmt(num$het_forest_loss_cum / num$in_loss_cum_post, 1))
# event-time estimates of the site groups (leads of forested sites, anticipation and year 0 of open sites)
for (h in c("forest", "open")) {
  m <- rd("in", "loss_cum", paste0("het_", h)); k <- paste0("het_", h, "_loss_cum")
  for (tm in c("e-6", "e-5", "e-1", "e0", "pre")) {
    kk <- paste0(k, "_", switch(tm, `e-6` = "esm6", `e-5` = "esm5", `e-1` = "ant", e0 = "es0", pre = "pre"))
    r <- m[term == tm]; put(kk, fmt(r$est, 2)); put(paste0(kk, "_se"), fmt(r$se, 2)); put(paste0(kk, "_p"), pfmt(pv(r$est, r$se)))
  }
}
# 95% interval of the outlined-only estimate
put("rob_loss_cum_polygons_lo", fmt(num$rob_loss_cum_polygons - 1.96 * num$rob_loss_cum_polygons_se, 2))
put("rob_loss_cum_polygons_hi", fmt(num$rob_loss_cum_polygons + 1.96 * num$rob_loss_cum_polygons_se, 2))
# diagnostics (04_diagnostics.R): estimated cohorts, contract timing, weight concentration
dg <- fromJSON("output/numbers_diag.json")
put("n_treat_est", fmt(dg$n_treat_est, 0)); put("n_treat_skipped", fmt(dg$n_treat_skipped, 0))
put("cohorts_skipped", dg$cohorts_skipped)
put("n_op_contract", fmt(dg$n_op_contract, 0)); put("share_op_contract_after_base", fmt(dg$share_op_contract_after_base, 0))
put("median_op_minus_contract", fmt(dg$median_op_minus_contract, 0))
put("n_never_no_contract", fmt(dg$n_never_no_contract, 0)); put("n_late_contract_after_2015", fmt(dg$n_late_contract_after_2015, 0))
put("n_cells_post", fmt(dg$n_cells_post, 0)); put("n_cells_low_ess", fmt(dg$n_cells_low_ess, 0))
put("diag_post_low_ess_raw", fmt(dg$post_low_ess_raw, 2)); put("diag_post_raw", fmt(dg$post_raw, 2))
for (ev in c(0, 3, 5, 8)) put(paste0("n_treat_e", ev), fmt(dg[[paste0("n_treat_e", ev)]], 0))
# cross-fitting splits (05_split_medians.R): range of the single-split estimates and the first split
ss <- fread(file.path(D_EST, "seeds", "seed_summary.csv"))
put("n_splits", fmt(ss[, .N, by = stem][, max(N)], 0))
for (st_ in unique(ss$stem)) { k <- sub("^in_", "", st_); x <- ss[stem == st_]
  put(paste0("split_min_", k), fmt(min(x$est), 2)); put(paste0("split_max_", k), fmt(max(x$est), 2))
  put(paste0("split0_", k), fmt(x[split == 0, est], 2)) }
put("n_cohorts_e5", fmt(dg$n_cohorts_e5, 0))
put("n_op_startup", fmt(dg$n_op_startup, 0)); put("median_op_minus_startup", fmt(dg$median_op_minus_startup, 0))

# ---- further checks (07-11): macros rv_<spec> and Table A15
D_CHK <- file.path(ROOT, "output/checks")
RV <- if (file.exists(file.path(D_CHK, "checks_summary.csv"))) fread(file.path(D_CHK, "checks_summary.csv")) else NULL
n_enter <- function(stem) {   # operating deals in cohorts with a year-0 cell (cohorts of fewer than four deals drop out)
  g <- fread(file.path(D_EST, "gt", paste0(stem, ".csv"))); as.integer(g[e == 0, sum(n_treat)]) }
n_enter_rv <- function(spec) { g <- fread(file.path(D_CHK, paste0("gt_", spec, ".csv"))); as.integer(g[e == 0, sum(n_treat)]) }
for (o in c("loss_cum", "npp", "imp", "ntl")) put(paste0("n_enter_", o), fmt(n_enter(sprintf("in_%s_main", o)), 0))
for (h in c("forest", "open")) put(paste0("n_enter_het_", h), fmt(n_enter(sprintf("in_loss_cum_het_%s", h)), 0))
for (s_ in c("rel_forest", "rel_open", "cs_oper", "cs_contract"))
  if (file.exists(file.path(D_CHK, paste0("gt_", s_, ".csv")))) put(paste0("n_enter_rv_", s_), fmt(n_enter_rv(s_), 0))
if (!is.null(RV)) {
  for (i in seq_len(nrow(RV))) { k <- paste0("rv_", RV$spec[i])
    put(k, fmt(RV$est[i], 2)); put(paste0(k, "_se"), fmt(RV$se[i], 2)); put(paste0(k, "_p"), pfmt(RV$p[i]))
    put(paste0(k, "_pre"), fmt(RV$pre[i], 2)); put(paste0(k, "_pre_se"), fmt(RV$pre_se[i], 2))
    put(paste0(k, "_n"), fmt(RV$n_treated[i], 0)) }
  for (sp_ in c("cov_strict", "cov_noreport", "cov_short")) { f_ <- file.path(D_CHK, paste0("est_", sp_, ".csv"))
    if (file.exists(f_)) put(paste0("rv_", sp_, "_ncov"), fmt(fread(f_)$n_cov[1], 0)) }
  lo <- RV[group == "Leave one country out"]
  put("rv_loco_min", fmt(min(lo$est), 2)); put("rv_loco_max", fmt(max(lo$est), 2)); put("rv_loco_n", fmt(nrow(lo), 0))
  cn <- function(x) dd[iso3 == sub("loco_", "", x), country][1]
  put("rv_loco_min_country", cn(lo$spec[which.min(lo$est)])); put("rv_loco_max_country", cn(lo$spec[which.max(lo$est)]))
  put("rv_loco_max_p", pfmt(max(lo$p)))
  rn <- fromJSON(file.path(D_CHK, "checks_numbers.json"))
  put("rv_contrast_fo", fmt(rn$contrast_forest_open$diff, 2)); put("rv_contrast_fo_se", fmt(rn$contrast_forest_open$se_joint, 2))
  put("rv_contrast_fo_se_indep", fmt(rn$contrast_forest_open$se_indep, 2))
  put("rv_contrast_po", fmt(rn$contrast_plant_other$diff, 2)); put("rv_contrast_po_se", fmt(rn$contrast_plant_other$se_joint, 2))
  sm <- as.data.table(rn$sim); sp <- sm[term == "post"]; sq <- sm[term == "pre"]; sa <- sm[term == "e-1"]
  put("rv_sim_reps", fmt(sp$reps, 0)); put("rv_sim_true", fmt(sp$true, 2)); put("rv_sim_mean", fmt(sp$mean_est, 2))
  put("rv_sim_bias_pct", fmt(100 * sp$bias / sp$true, 0)); put("rv_sim_sd", fmt(sp$sd_est, 3)); put("rv_sim_se", fmt(sp$mean_se, 3))
  put("rv_sim_se_short_pct", fmt(100 * (1 - sp$mean_se / sp$sd_est), 0)); put("rv_sim_cover", fmt(100 * sp$coverage, 0))
  put("rv_sim_cover_pre", fmt(100 * sq$coverage, 0)); put("rv_sim_cover_ant", fmt(100 * sa$coverage, 0))
  adj_est <- num$in_loss_cum_post / (1 + sp$bias / sp$true); adj_se <- num$in_loss_cum_post_se * sp$sd_est / sp$mean_se
  put("rv_adj_est", fmt(adj_est, 2)); put("rv_adj_se", fmt(adj_se, 2)); put("rv_adj_p", pfmt(pv(adj_est, adj_se)))
  put("rv_adj_factor", fmt(sp$sd_est / sp$mean_se, 2))
  ptst <- fread(file.path(D_CHK, "inference_pretest.csv"))
  put("rv_pretest_chi2", fmt(ptst[cov == "deal", stat], 2)); put("rv_pretest_p", pfmt(ptst[cov == "deal", p]))
  put("rv_pretest_p_country", pfmt(ptst[cov == "country", p]))
  hd <- fread(file.path(D_CHK, "inference_honestdid.csv"))
  rmd <- hd[cov == "deal" & restriction == "relative magnitude"]
  put("rv_hd_rm_max", fmt(max(rmd[lb > 0, M]), 2)); put("rv_hd_rm_lb", fmt(rmd[M == max(rmd[lb > 0, M]), lb], 2))
  sdd <- hd[cov == "deal" & restriction == "smoothness" & M == 0.1]
  put("rv_hd_sd_lb", fmt(sdd$lb, 2)); put("rv_hd_sd_lb_country", fmt(hd[cov == "country" & restriction == "smoothness" & M == 0.1, lb], 2))
  wc <- fread(file.path(D_CHK, "inference_wildcluster.csv"))
  put("rv_wild_p", pfmt(wc$p_boot)); put("rv_wild_clusters", fmt(wc$clusters, 0))
  put("rv_wild_lo", fmt(wc$lo_boot, 1)); put("rv_wild_hi", fmt(wc$hi_boot, 1))
  bl <- fread(file.path(D_CHK, "est_balanced.csv"))      # event years 4 and 5 for the same cohorts (2004-2017)
  for (k in c("e4", "e5")) { put(paste0("rv_balanced_", k), fmt(bl[term == k, est], 2)); put(paste0("rv_balanced_", k, "_se"), fmt(bl[term == k, se], 2)) }
  rp <- fread(file.path(D_CHK, "inference_rawpaths.csv"))
  put("rv_raw_treated", fmt(rp[e == 5, treated] - rp[e == -2, treated], 1))
  put("rv_raw_comp", fmt(rp[e == 5, comparison_same_years] - rp[e == -2, comparison_same_years], 1))
  lc <- fread(file.path(D_CHK, "landcover_transitions.csv")); op <- "operating, from year -1"
  g <- function(d, c) 100 * lc[dim == d & cat == c][[op]]
  put("rv_lc_forest2000", fmt(g("g00", "forest"), 0)); put("rv_lc_canopy50", fmt(g("tcb", ">=50%"), 0))
  put("rv_lc_forest2022", fmt(g("class2022", "forest"), 0)); put("rv_lc_shrub2022", fmt(g("class2022", "shrubland"), 0))
  put("rv_lc_grass2022", fmt(g("class2022", "grassland"), 0))
  put("rv_lc_crop2022", fmt(g("class2022", "cropland, herbaceous") + g("class2022", "cropland, tree or shrub") + g("class2022", "cropland, irrigated"), 0))
  put("rv_lc_oilpalm", fmt(g("op", "industrial oil palm") + g("op", "smallholder oil palm"), 1))
  put("rv_lc_oilpalm_comp", fmt(100 * (lc[dim == "op" & cat == "industrial oil palm"][["comparison, 2004-2020"]] +
                                       lc[dim == "op" & cat == "smallholder oil palm"][["comparison, 2004-2020"]]), 0))
  dg2 <- fread(file.path(D_DER, "disc_geometry.csv"))
  put("rv_disc_inside", fmt(100 * median(dg2$share_disc_inside), 0)); put("rv_disc_cover", fmt(100 * median(dg2$share_outline_covered), 0))
  put("rv_point_inside", fmt(100 * mean(dg2$point_km_to_outline == 0), 0)); put("rv_disc_n", fmt(nrow(dg2), 0))
  cm <- function(x, key) if (!is.null(x)) { put(key, fmt(x$diff, 2)); put(paste0(key, "_se"), fmt(x$se, 2)); put(paste0(key, "_p"), pfmt(x$p)) }
  cm(rn$contrast_forest_open_med, "rv_cfo_med"); cm(rn$contrast_plant_other_med, "rv_cpo_med")
  if (!is.null(rn$contrast_forest_open_med)) cm(rn$contrast_forest_open_med, "het_diff_loss_cum")   # the table's difference row
  fc <- rn$contrast_forest_open_fs                       # forest share: one split, joint standard error
  if (!is.null(fc)) { put("het_diff_forest_se", fmt(fc$se_joint, 2)); put("het_diff_forest_p", pfmt(fc$p_joint)) }
  cm(rn$contrast_oper_contract_med, "rv_coc_med"); cm(rn$contrast_relforest_relopen_med, "rv_crel_med")
  cm(rn$contrast_baseforest_baseopen_med, "rv_cbase_med")
  if (!is.null(rn$simsplit)) {
    S2 <- as.data.table(rn$simsplit); g2 <- function(m, t, col) S2[method == m & term == t][[col]]
    for (m in c("median of 10", "first split")) { k <- if (m == "first split") "first" else "med"
      put(paste0("rv_ss_cover_", k), fmt(100 * g2(m, "post", "coverage"), 0))
      put(paste0("rv_ss_cover_country_", k), fmt(100 * g2(m, "post", "coverage_country"), 0))
      put(paste0("rv_ss_bias_pct_", k), fmt(100 * g2(m, "post", "bias") / g2(m, "post", "true"), 0))
      put(paste0("rv_ss_sd_", k), fmt(g2(m, "post", "sd_est"), 2)); put(paste0("rv_ss_se_", k), fmt(g2(m, "post", "mean_se"), 2))
      put(paste0("rv_ss_cover_scaled_", k), fmt(100 * g2(m, "post", "coverage_scaled"), 0))
      put(paste0("rv_ss_cover_half_", k), fmt(100 * g2(m, "post", "coverage_scaled_half"), 0))
      put(paste0("rv_ss_cover_pre_", k), fmt(100 * g2(m, "pre", "coverage"), 0))
      put(paste0("rv_ss_cover_ant_", k), fmt(100 * g2(m, "e-1", "coverage"), 0)) }
    put("rv_ss_reps", fmt(g2("median of 10", "post", "reps"), 0)); put("rv_ss_true", fmt(g2("median of 10", "post", "true"), 2))
    put("rv_ss_mean_med", fmt(g2("median of 10", "post", "mean_est"), 2))
    for (m in c("median of 10", "first split")) { cr_ <- g2(m, "post", "coverage"); nr_ <- g2(m, "post", "reps")   # Monte Carlo standard error of a coverage rate
      put(paste0("rv_ss_cover_mcse_", if (m == "first split") "first" else "med"), fmt(100 * sqrt(cr_ * (1 - cr_) / nr_), 1)) }
    fs <- g2("median of 10", "post", "sd_est") / g2("median of 10", "post", "mean_se")   # spread over mean standard error
    put("rv_ss_adj_factor", fmt(fs, 2)); put("rv_ss_adj_se", fmt(num$in_loss_cum_post_se * fs, 2))
    put("rv_ss_adj_p", pfmt(pv(num$in_loss_cum_post, num$in_loss_cum_post_se * fs)))
    put("rv_ss_adj_p_country", pfmt(pv(num$in_loss_cum_post, num$in_loss_cum_post_se_country * fs)))
  }
  ar <- rn$area
  put("rv_area_total_ha", fmt(round(ar$total_ha_e5, -3), 0)); put("rv_area_total_lo", fmt(round(ar$total_ha_e5_lo, -3), 0))
  put("rv_area_total_hi", fmt(round(ar$total_ha_e5_hi, -3), 0))
}
for (sp in c("delta0", "all_timing", "polygons", "no_overlap")) for (o in c("loss_cum", "forest", "crop", "ndvimax", "ntl"))
  put(sprintf("rob_%s_%s_p", o, sp), pfmt(pv(num[[sprintf("rob_%s_%s", o, sp)]], num[[sprintf("rob_%s_%s_se", o, sp)]])))
rl <- unlist(num[c("rob_loss_cum_delta0", "rob_loss_cum_all_timing", "rob_loss_cum_polygons", "rob_loss_cum_no_overlap",
                   "cs_none_in_loss_cum", "cs_dr_in_loss_cum", "in_loss_cum_post")])
put("rob_loss_min", fmt(min(rl), 2)); put("rob_loss_max", fmt(max(rl), 2))
for (k in names(cbn)) {
  v <- cbn[[k]]
  put(k, switch(k, carbon_n = fmt(v, 0), scc_usd = fmt(v, 0), carbon_c_forest = fmt(v, 0), carbon_c_forest_fs = fmt(v, 0),
                carbon_c_all = fmt(v, 0), carbon_co2_per_ha = fmt(v, 0), carbon_ha_per_1000 = fmt(v, 0),
                carbon_ha_per_1000_lo = fmt(v, 0), carbon_ha_per_1000_hi = fmt(v, 0),
                carbon_co2_per_1000 = fmt(round(v, -2), 0), carbon_usd_per_1000_m = fmt(v, 1),
                carbon_usd_per_ha_fp = fmt(round(v, -1), 0), carbon_fp_total_mha = fmt(v, 2),
                carbon_ha_total = fmt(round(v, -3), 0), carbon_co2_total_mt = fmt(v, 0), carbon_usd_total_bn = fmt(v, 1),
                carbon_ha_fs_per_1000 = fmt(v, 0), carbon_co2_fs_per_1000 = fmt(round(v, -2), 0),
                carbon_usd_fs_per_ha_fp = fmt(round(v, -1), 0), carbon_c_cleared = fmt(v, 0),
                carbon_usd_per_ha_fp_hi = fmt(round(v, -1), 0), carbon_usd_fs_per_ha_fp_hi = fmt(round(v, -1), 0),
                carbon_usd_total_bn_hi = fmt(v, 1), fmt(v, 2)))
}
put("carbon_co2_per_ha_fp", fmt(cbn$carbon_co2_per_1000 / 1000, 1))
put("carbon_ha_total_k", fmt(cbn$carbon_ha_total / 1000, 0))
for (i in seq_len(nrow(fun))) put(paste0("funnel_", fun$step[i]), fmt(fun$deals[i], 0))
put("funnel_located_drop", fmt(fun[step == "ssa", deals] - fun[step == "located", deals], 0))
put("funnel_mining_drop", fmt(fun[step == "located", deals] - fun[step == "universe", deals], 0))
put("n_comparison", fmt(num$n_never + num$n_late, 0))
put("n_units_main", fmt(num$n_treated + num$n_never + num$n_late, 0))
put("n_zones", fmt(3 * (num$n_treated + num$n_imputed + num$n_never + num$n_late), 0))
put("n_deals_extracted", fmt(num$n_treated + num$n_imputed + num$n_never + num$n_late, 0))
tr <- main_s[grp == "treated"]
put("n_operating", fmt(nrow(tr), 0))
put("n_outlines_operating", fmt(sum(tr$footprint == "polygon"), 0))
put("share_outlines_operating", fmt(100 * mean(tr$footprint == "polygon"), 0))
put("n_countries_operating", fmt(uniqueN(tr$iso3), 0))
put("share_foreign_operating", fmt(100 * mean(tr$investor_foreign %in% TRUE), 0))
put("share_plantation_operating", fmt(100 * mean(tr$labour_class %in% "labour_intensive"), 0))
put("n_forested_operating", fmt(sum(tr$b_forest >= 50), 0))
put("share_forested_operating", fmt(100 * mean(tr$b_forest >= 50), 0))
fy <- merge(as.data.table(read_parquet(file.path(D_DER, "panel.parquet")))[zone == "in", .(deal_id, yr = year, f_y = forest)],
            tr[!is.na(y_concl), .(deal_id, yr = pmax(as.integer(y_concl), 2001L), b_forest)], by = c("deal_id", "yr"))   # forest share in the contract year
put("n_forested_contract", fmt(sum(fy$f_y >= 50), 0)); put("share_forested_contract", fmt(100 * mean(fy$f_y >= 50), 0))
put("n_contract_dated", fmt(nrow(fy), 0)); put("share_same_class_contract", fmt(100 * mean((fy$f_y >= 50) == (fy$b_forest >= 50)), 0))
put("fp_total_operating_mha", fmt(sum(tr$fp_ha) / 1e6, 2))
put("median_fp_operating", fmt(median(tr$fp_ha), 0))
put("mean_b_forest_operating", fmt(mean(tr$b_forest), 0))
coh <- tr[, .N, by = G][order(G)]
put("n_cohorts", fmt(nrow(coh), 0)); put("cohort_peak_year", as.character(coh[which.max(N), G]))
put("cohort_peak_n", fmt(max(coh$N), 0))
put("share_op_2008_2013", fmt(100 * tr[G >= 2008 & G <= 2013, .N] / nrow(tr), 0))
top_c <- tr[, .N, by = country][order(-N)]
put("top_country_1", top_c$country[1]); put("top_country_1_n", fmt(top_c$N[1], 0))
put("top_country_2", top_c$country[2]); put("top_country_2_n", fmt(top_c$N[2], 0))
put("top_country_3", top_c$country[3]); put("top_country_3_n", fmt(top_c$N[3], 0))
put("n_covariates", fmt(ncol(cv) - 2, 0))
# simulation check of the estimator (03_simulation_check.R)
fs <- file.path(D_EST, "simulation_check.csv")
if (file.exists(fs)) { sim <- fread(fs); for (tm in c("post", "pre", "e-1")) { k <- sub("e-1", "ant", tm)
  put(paste0("sim_", k, "_true"), fmt(sim[term == tm, true], 2)); put(paste0("sim_", k, "_est"), fmt(sim[term == tm, est], 2))
  put(paste0("sim_", k, "_se"), fmt(sim[term == tm, se], 2)) } }

# ---- covariate balance (operating vs comparison deals), normalized differences
BAL <- list(c("log_size", "Contract size (log ha)"), c("log_fp_ha", "Footprint area (log ha)"), c("polygon", "Outline mapped (share)"),
            c("investor_foreign", "Foreign investor (share)"), c("y_init", "Year first reported"),
            c("b_forest", "Forest, 2001--02 (\\%)"), c("b_crop", "Cropland, 2001--02 (\\%)"),
            c("treecover2000", "Tree cover, 2000 (\\%)"), c("b_ndvimax", "Peak NDVI, 2001--02"), c("b_burn", "Burned area, 2001--02 (\\%)"),
            c("b_ntl", "Night lights, 2001--02"), c("pop2000", "Population density, 2000 (per km$^2$)"),
            c("travel_min", "Travel time to a city (min)"), c("elev", "Elevation (m)"), c("slope", "Slope (degrees)"),
            c("tc_pr", "Precipitation, 2000--02 (mm)"), c("aridity", "Aridity index"), c("soc", "Soil organic carbon (g/kg)"),
            c("clay", "Clay (\\%)"), c("protected", "Protected area (\\% of footprint)"), c("c_oil_palm", "Oil palm (share)"),
            c("c_sugar", "Sugar cane (share)"), c("c_tree", "Tree crops (share)"), c("c_cereals", "Cereals (share)"),
            c("r_W", "West Africa (share)"), c("r_E", "East Africa (share)"))
bal <- rbindlist(lapply(BAL, function(b) {
  x1 <- as.numeric(main_s[grp == "treated"][[b[1]]]); x0 <- as.numeric(main_s[grp == "comparison"][[b[1]]])
  data.table(var = b[1], lab = b[2], m1 = mean(x1, na.rm = TRUE), m0 = mean(x0, na.rm = TRUE),
             nd = (mean(x1, na.rm = TRUE) - mean(x0, na.rm = TRUE)) / sqrt((var(x1, na.rm = TRUE) + var(x0, na.rm = TRUE)) / 2))
}))
put("bal_max_nd", fmt(max(abs(bal$nd)), 2)); put("bal_n_big", fmt(sum(abs(bal$nd) > 0.25), 0))
put("bal_n_vars", fmt(nrow(bal), 0))
put("bal_forest_m1", fmt(bal[var == "b_forest", m1], 0)); put("bal_forest_m0", fmt(bal[var == "b_forest", m0], 0))
put("bal_polygon_m1", fmt(100 * bal[var == "polygon", m1], 0)); put("bal_polygon_m0", fmt(100 * bal[var == "polygon", m0], 0))

# ---- ensemble weights, overlap and effective sample size by outcome (inside, main specification)
lw <- rbindlist(lapply(OUT, function(o) {
  g <- fread(file.path(D_EST, "gt", sprintf("in_%s_main.csv", o)))
  data.table(o = o, lasso = mean(g$w_lasso), rf = mean(g$w_rf), xgb = mean(g$w_xgb), clip = 100 * mean(g$share_clipped),
             ess = median(g$ess_comp), ncell = nrow(g), ncell_post = sum(g$e >= 0))
}))
# pooled over every cohort-year cell of the ten outcomes (the text numbers and the table's last row)
gtw <- rbindlist(lapply(OUT, function(o) fread(file.path(D_EST, "gt", sprintf("in_%s_main.csv", o)))))
lw_all <- data.table(o = "all", lasso = mean(gtw$w_lasso), rf = mean(gtw$w_rf), xgb = mean(gtw$w_xgb),
                     clip = 100 * mean(gtw$share_clipped), ess = median(gtw$ess_comp), ncell = nrow(gtw), ncell_post = sum(gtw$e >= 0))
put("learner_w_lasso", fmt(lw_all$lasso, 2)); put("learner_w_rf", fmt(lw_all$rf, 2)); put("learner_w_xgb", fmt(lw_all$xgb, 2))
put("share_clipped", fmt(lw_all$clip, 1)); put("ess_comp_median", fmt(lw_all$ess, 0))
gt_loss <- fread(file.path(D_EST, "gt", "in_loss_cum_main.csv"))
put("n_gt_cells", fmt(nrow(gt_loss), 0)); put("n_gt_cells_post", fmt(sum(gt_loss$e >= 0), 0))
put("clip_min", fmt(min(lw$clip), 1)); put("clip_max", fmt(max(lw$clip), 1))

# ------------------------------------------------------------------ tables
for (st in STYLES) {
  ct <- function(key, txt) paste0(txt, " (\\citealp{", key, "})")
  ctt <- function(key) paste0("\\citet{", key, "}")
  ci_txt <- "Multiplier-bootstrap standard errors in parentheses."
  sig <- paste0(" ", SIGKEY)

  # Table 1: sample
  t1row <- function(lab, x) paste(lab, nrow(x), uniqueN(x$iso3), sum(x$footprint == "polygon"),
      fmt(median(x$fp_ha), 0), fmt(100 * mean(x$investor_foreign %in% TRUE), 0), fmt(mean(x$b_forest), 1),
      fmt(mean(x$b_crop), 1), sep = " & ") |> paste("\\\\")
  t1rows <- list(panel_head("Operating from 2003--2020", 8),
                 t1row("Year of operation dated", dd[role == "treated" & t_src %in% "observed"]),
                 t1row("Year of operation imputed", dd[role == "treated" & !(t_src %in% "observed")]),
                 panel_head("Comparison", 8),
                 t1row("Never operating", dd[role == "never"]), t1row("Operating after 2020", dd[role == "late"]))
  write_tab(st, "tab_sample", "tab:sample", "Deals in the Estimation Sample", "Deals in the estimation sample",
    "lccccccc",
    paste0("& & & & Median & Foreign & Forest & Cropland \\\\\n",
           "& & & & footprint & investor & 2001--02 & 2001--02 \\\\\n",
           "& Deals & Countries & Outlines & (ha) & (\\%) & (\\%) & (\\%) \\\\"),
    t1rows, paste0("Agricultural deals in sub-Saharan Africa with an outline or an exact location in the Land Matrix. ",
                   "Deals with an imputed year of operation enter one robustness check only."))

  # Table 2: main effects inside the footprint
  rows <- list(); nc <- 7
  for (gname in names(GROUPS)) {
    rows[[length(rows) + 1]] <- panel_head(gname, nc)
    for (o in GROUPS[[gname]]) {
      m <- rd("in", o); b <- rb("in", o); d <- dig(o)
      cells <- list(list(top = fmt(m$y_pre_treat[1], d), bot = ""),
                    est_cells(m[term == "post", est], m[term == "post", se], d, st),
                    est_cells(m[term == "pre", est], m[term == "pre", se], d, st),
                    est_cells(m[term == "e-1", est], m[term == "e-1", se], d, st),
                    est_cells(b[model == "none" & term == "post", est], b[model == "none" & term == "post", se], d, st),
                    est_cells(b[model == "dr" & term == "post", est], b[model == "dr" & term == "post", se], d, st))
      rows[[length(rows) + 1]] <- row2(LAB[o], cells)
    }
  }
  write_tab(st, "tab_main", "tab:main", "Effect of Operation on Land Inside Deal Footprints",
    "Effect of operation on land inside deal footprints", "lcccccc",
    paste0("& & \\multicolumn{3}{c}{Double machine learning} & \\multicolumn{2}{c}{Callaway--Sant'Anna} \\\\\n",
           "\\cmidrule(lr){3-5}\\cmidrule(lr){6-7}\n",
           "& & Years & Years & Year & & Doubly \\\\\n",
           "& Baseline & 0--5 & $\\leq -3$ & $-1$ & Unconditional & robust \\\\"),
    rows, paste0("Average effects in the years shown relative to two years before operation, ", num$n_treated,
                 " operating and ", num$n_never + num$n_late, " comparison deals. Operating deals in cohorts of at least four deals enter the estimates: ",
                 n_enter("in_loss_cum_main"), " for most outcomes, ", n_enter("in_npp_main"), " for net primary production, ", n_enter("in_imp_main"),
                 " for impervious surface and ", n_enter("in_ntl_main"), " for night lights, whose records end earlier. Baseline: mean of operating deals two years before operation. ",
                 "Tree-cover loss and forest: median over ten cross-fitting splits, taken separately for each column; the columns therefore need not agree exactly with the event-time estimates; other outcomes: one split. ",
                 ci_txt, sig), size = "\\footnotesize", sep = NULL)

  # Table 3: rings
  rows <- list()
  for (gname in names(GROUPS)) {
    rows[[length(rows) + 1]] <- panel_head(gname, 5)
    for (o in GROUPS[[gname]]) {
      d <- dig(o)
      cells <- c(list(list(top = fmt(rd("r02", o)$y_pre_treat[1], d), bot = "")),
                 lapply(c("in", "r02", "r25"), function(z) { m <- rd(z, o); est_cells(m[term == "post", est], m[term == "post", se], d, st) }))
      rows[[length(rows) + 1]] <- row2(LAB[o], cells)
    }
  }
  write_tab(st, "tab_rings", "tab:rings", "Effects Inside Footprints and in the Surrounding Rings",
    "Effects inside footprints and in the surrounding rings", "lcccc",
    "& Baseline & Inside & 0.5--2 km & 2--5 km \\\\\n& 0.5--2 km & footprint & ring & ring \\\\",
    rows, paste0("Double machine learning, average effect in years 0--5; tree-cover loss and the forest share inside footprints and tree-cover loss in the rings are medians over ten cross-fitting splits, other entries one split. The inner ring starts 0.5 km from the footprint edge; rings exclude the mapped footprints of all deals with a 0.5 km margin. ", ci_txt, sig),
    size = "\\footnotesize")

  # Table 6: robustness
  RS <- list(c("main", "Main specification|(median of ten splits)"), c("delta0", "No anticipation year"), c("all_timing", "Adding deals with|imputed year"),
             c("polygons", "Outlined footprints only"), c("no_overlap", "Overlap with other|deals below 25\\%"),
             c("cs_none", "Callaway--Sant'Anna,|unconditional"), c("cs_dr", "Callaway--Sant'Anna,|doubly robust"))
  RO <- c("loss_cum", "forest", "crop", "ndvimax", "ntl")
  rows <- list()
  for (r in RS) {
    cells <- lapply(RO, function(o) {
      d <- dig(o)
      if (r[1] %in% c("cs_none", "cs_dr")) { b <- rb("in", o)[model == sub("cs_", "", r[1]) & term == "post"]; est_cells(b$est, b$se, d, st) }
      else { m <- rd("in", o, r[1]); est_cells(m[term == "post", est], m[term == "post", se], d, st) }
    })
    nt <- if (r[1] %in% c("cs_none", "cs_dr")) num$n_treated else n_enter(sprintf("in_loss_cum_%s", r[1]))
    cells <- c(cells, list(list(top = as.character(nt), bot = "")))
    rows[[length(rows) + 1]] <- row2(r[2], cells)
  }
  write_tab(st, "tab_robust", "tab:robust", "Robustness of the Effects Inside Footprints", "Robustness of the effects inside footprints",
    "lcccccc", paste0("& ", paste(SHORT[RO], collapse = " & "), " & Operating \\\\\n& (pp) & (pp) & (pp) & & & deals \\\\"),
    rows, paste0("Average effect in years 0--5. Double machine learning rows: tree-cover loss and forest are medians over ten cross-fitting splits, other outcomes one split. Operating deals: those in cohorts that enter the estimate. ", ci_txt, sig), size = "\\footnotesize", sep = NULL)

  # Table 4: heterogeneity
  HG <- list(c("forest", "Forest $\\geq$ 50\\% in 2001--02"), c("open", "Forest $<$ 50\\% in 2001--02"),
             c("plant", "Plantation and labour-intensive crops"), c("other", "Field crops and other uses"))
  rows <- list()
  for (h in HG) {
    cells <- lapply(c("loss_cum", "forest", "crop"), function(o) est_cells(num[[sprintf("het_%s_%s", h[1], o)]], num[[sprintf("het_%s_%s_se", h[1], o)]], 2, st))
    pm <- fread(file.path(D_TAB, "table4_heterogeneity.csv"))
    cells <- c(cells, list(list(top = as.character(n_enter(sprintf("in_loss_cum_het_%s", h[1]))), bot = "")))
    rows[[length(rows) + 1]] <- row2(h[2], cells)
  }
  dcells <- lapply(c("loss_cum", "forest"), function(o) {
    if (o == "loss_cum" && !is.null(RV) && !is.null(rn$contrast_forest_open_med))
      return(est_cells(rn$contrast_forest_open_med$diff, rn$contrast_forest_open_med$se, 2, st))
    if (o == "forest" && !is.null(RV) && !is.null(rn$contrast_forest_open_fs))
      return(est_cells(rn$contrast_forest_open_fs$diff, rn$contrast_forest_open_fs$se_joint, 2, st))
    e <- num[[paste0("het_forest_", o)]] - num[[paste0("het_open_", o)]]
    s <- sqrt(num[[paste0("het_forest_", o, "_se")]]^2 + num[[paste0("het_open_", o, "_se")]]^2); est_cells(e, s, 2, st) })
  rows <- append(rows, list(row2("Difference, forested minus open", c(dcells, list(list(top = "", bot = ""), list(top = "", bot = ""))))), after = 2)
  if (!is.null(RV) && nrow(RV[spec == "cs_contract_median"])) {
    IR <- list(c("main", "Main specification"), c("cov_strict_median", "Covariates fixed before operation"),
               c("allocated_median", "Contract concluded by the base year"), c("d1c_median", "Cohorts 2005--2020, one anticipation year"),
               c("d2c_median", "Cohorts 2005--2020, two anticipation years"), c("cs_oper_median", "Common deals, dated by the start of operation"),
               c("cs_contract_median", "Common deals, dated by the contract"))
    irows <- lapply(IR, function(rw) {
      if (rw[1] == "main") { e <- num$in_loss_cum_post; se <- num$in_loss_cum_post_se; nt <- dg$n_treat_est
      } else { r <- RV[spec == rw[1]]; e <- r$est; se <- r$se; nt <- r$n_treated_est }
      cl <- est_cells(e, se, 2, st); paste(rw[2], cl$top, cl$bot, fmt(nt, 0), sep = " & ") |> paste("\\\\") })
    co <- rn$contrast_oper_contract_med
    if (!is.null(co)) { cl <- est_cells(co$diff, co$se, 2, st); irows[[length(irows) + 1]] <- paste("Difference, operation minus contract", cl$top, cl$bot, "", sep = " & ") |> paste("\\\\") }
    write_tab(st, "tab_ident", "tab:ident", "Identification Checks of the Clearing Effect", "Identification checks of the clearing effect", "lccc",
      paste0("& Tree-cover loss (pp) & ", "SE", " & Operating deals \\\\"), irows,
      paste0("Double machine learning, mean effect in years 0--5 inside footprints; every row is a median over ten cross-fitting splits. ",
             "Difference: median over splits of the difference, with its joint standard error. ",
             sprintf("Operating deals: those in cohorts of at least four deals, which enter the estimate; the last three rows use the same %s operating deals, whose contract year lies between 2003 and operation and whose cohorts hold at least four deals under both datings. ", fmt(RV[spec == "cs_oper_median", n_treated_est], 0)),
             ci_txt, sig), size = "\\footnotesize")
  }

  write_tab(st, "tab_het", "tab:het", "Effects by Initial Land Cover and Crop", "Effects by initial land cover and crop",
    "lcccc", "& Tree-cover loss & Forest & Cropland & Operating \\\\\n& (pp) & (pp) & (pp) & deals \\\\",
    rows, paste0("Average effect in years 0--5 inside footprints; each group is estimated against all comparison deals. Operating deals: those in cohorts that enter the estimate. ",
                 "Tree-cover loss in all groups: median over ten cross-fitting splits; forest and cropland: one split. Standard errors of the differences account for the comparison deals that both groups share. ", ci_txt, sig), size = "\\footnotesize")

  # Table 5: carbon
  crow <- function(lab, a, b) paste(lab, a, b, sep = " & ") |> paste("\\\\")
  rows <- list(crow("Effect on tree-cover loss, years 0--5 (pp)", fmt(num$in_loss_cum_post, 2), fmt(num$het_forest_loss_cum, 2)),
               crow("Tree cover cleared per 1{,}000 ha of footprint (ha)", fmt(cbn$carbon_ha_per_1000, 0), fmt(cbn$carbon_ha_fs_per_1000, 0)),
               crow("Biomass carbon of forested land (Mg C ha$^{-1}$)", fmt(cbn$carbon_c_forest, 1), fmt(cbn$carbon_c_forest_fs, 1)),
               crow("CO$_2$ released per 1{,}000 ha of footprint (t)", fmt(round(cbn$carbon_co2_per_1000, -2), 0), fmt(round(cbn$carbon_co2_fs_per_1000, -2), 0)),
               crow(sprintf("Social cost per ha of footprint (USD, at USD %d/t CO$_2$)", cbn$scc_usd), fmt(round(cbn$carbon_usd_per_ha_fp, -1), 0), fmt(round(cbn$carbon_usd_fs_per_ha_fp, -1), 0)))
  write_tab(st, "tab_carbon", "tab:carbon", "Carbon Released by Clearing After Operation", "Carbon released by clearing after operation",
    "lcc", "& All operating & Forested \\\\\n& deals & sites \\\\", rows,
    paste0("Biomass carbon above and below ground in 2010 on cells with at least 30\\% tree cover in 2000. ",
           "CO$_2$ = 44/12 $\\times$ carbon. Social cost of carbon from ", ctt("rennert2022"), ", in 2020 USD. ",
           "Gross emissions from biomass in an illustrative scenario that values the mean effect in years 0--5 at deal weights."), size = "\\footnotesize")

  # ---------------------------------------------------------------- appendix tables
  # A: data sources
  SRC <- list(
    c("Deals, contract size, crops, investor, status history", ct("landmatrix2026", "Land Matrix database, accessed 17 August 2026"), "Polygon or point", "2000--2026"),
    c("Cropland and forest classes", ct("zhang2024glc", "GLC\\_FCS30D"), "30 m", "2000--2022"),
    c("Tree-cover loss; tree cover in 2000", ct("hansen2013", "Global Forest Change v1.13"), "30 m", "2001--2025 (2001--2022 used)"),
    c("Impervious surface", ct("gong2020gaia", "GAIA"), "30 m", "1985--2018"),
    c("NDVI (mean and peak of 16-day composites)", ct("didan2021mod13", "MODIS MOD13Q1 v061"), "250 m", "2001--2024"),
    c("Net primary production", ct("running2021mod17", "MODIS MOD17A3HGF v061"), "500 m", "2001--2023"),
    c("Burned area", ct("giglio2021mcd64", "MODIS MCD64A1 v061"), "500 m", "2001--2024"),
    c("Night lights", ct("li2020ntl", "Harmonized DMSP--VIIRS"), "1 km", "1992--2021"),
    c("Rainfall", ct("funk2015", "CHIRPS daily"), "5 km", "1981--2024"),
    c("Biomass carbon density", ct("spawn2020", "Biomass carbon maps"), "300 m", "2010"),
    c("Elevation and slope", ct("yamazaki2017", "MERIT DEM"), "90 m", "Static"),
    c("Travel time to cities", ct("weiss2018", "Accessibility map"), "1 km", "2015"),
    c("Soil clay, sand and organic carbon", ct("hengl2021", "iSDAsoil"), "30 m", "Static"),
    c("Population density", ct("ciesin2018gpw", "GPW v4.11"), "1 km", "2000"),
    c("Protected areas", ct("wdpa2026", "WDPA"), "Polygon", "Designated by 2002"),
    c("Surface water occurrence", ct("pekel2016", "JRC Global Surface Water"), "30 m", "1984--2021"),
    c("Precipitation, evapotranspiration, temperature", ct("abatzoglou2018", "TerraClimate"), "4 km", "2000--2002"))
  rows <- lapply(SRC, function(s) paste(paste(s, collapse = " & "), "\\\\"))
  write_tab(st, "tabA_sources", "tab:sources", "Data Sources", "Data sources", "p{5.0cm}p{5.2cm}p{1.9cm}p{2.1cm}",
    "Variable & Source & Resolution & Years \\\\", rows,
    "All raster layers are averaged over each footprint and ring in Google Earth Engine.", size = "\\footnotesize", wide = TRUE)

  # A: sample construction
  FS <- list(c("all_africa", "Land Matrix deals in Africa"), c("ssa", "In sub-Saharan Africa"),
             c("located", "With an outline or an exact point"), c("universe", "Without mining, oil or gas"),
             c("not_agri", "\\quad Not agricultural (forestry, conservation, tourism, other)"),
             c("op_before_2003", "\\quad Operating before 2003"), c("op_no_year", "\\quad Operating, year unknown"),
             c("startup_only", "\\quad Start-up phase only"), c("treated_all", "Operating from 2003--2020"),
             c("treated_observed", "\\quad Year of operation dated (main sample)"), c("treated_imputed", "\\quad Year of operation imputed"),
             c("never", "Never operating (comparison)"), c("late", "Operating after 2020 (comparison)"))
  rows <- lapply(FS, function(f) paste(f[2], "&", fmt(fun[step == f[1], deals], 0), "\\\\"))
  write_tab(st, "tabA_funnel", "tab:funnel", "Construction of the Deal Sample", "Construction of the deal sample", "lc",
    "Step & Deals \\\\", rows, "Indented rows split the line above them.", size = "\\footnotesize")

  # A: balance
  rows <- lapply(seq_len(nrow(bal)), function(i) {
    b <- bal[i]; d <- if (b$var == "y_init") 1 else if (abs(b$m1) >= 100) 0 else 2
    paste(b$lab, fmt(b$m1, d, comma = b$var != "y_init"), fmt(b$m0, d, comma = b$var != "y_init"), tnum(b$nd, 2), sep = " & ") |> paste("\\\\") })
  write_tab(st, "tabA_balance", "tab:balance", "Characteristics of Operating and Comparison Deals",
    "Characteristics of operating and comparison deals", "lccc",
    paste0("& Operating & Comparison & ", "Normalised", " \\\\\n& deals & deals & difference \\\\"), rows,
    paste0("Means over ", num$n_treated, " operating and ", num$n_never + num$n_late,
           " comparison deals. ", "Normalised", " difference: difference in means over the square root of the average variance."),
    size = "\\footnotesize")

  # A: cohorts
  cc <- rbind(coh, data.table(G = integer(0), N = integer(0)))
  k <- ceiling(nrow(cc) / 3); cc <- rbind(cc, data.table(G = rep(NA_integer_, 3 * k - nrow(cc)), N = NA_integer_))
  rows <- lapply(seq_len(k), function(i) paste(paste(ifelse(is.na(cc$G[c(i, i + k, i + 2 * k)]), "", cc$G[c(i, i + k, i + 2 * k)]),
                                                     ifelse(is.na(cc$N[c(i, i + k, i + 2 * k)]), "", cc$N[c(i, i + k, i + 2 * k)]), sep = " & "),
                                               collapse = " & ") |> paste("\\\\"))
  write_tab(st, "tabA_cohorts", "tab:cohorts", "Operating Deals by Year of Operation", "Operating deals by year of operation",
    "cccccc", "Year & Deals & Year & Deals & Year & Deals \\\\", rows,
    "Year in which the Land Matrix first records operation or production.", size = "\\footnotesize")

  # A: event-time estimates, inside and rings
  es_tab <- function(z, outs, name, title, sentence) {
    rows <- lapply(c(-6:-3, -1:8), function(ev) {
      cells <- lapply(outs, function(o) { m <- rd(z, o)[e == ev]; est_cells(m$est, m$se, dig(o), st) })
      row2(as.character(ev), cells)
    })
    ms <- lapply(outs, function(o) { m <- rd(z, o)[term == "post"]; est_cells(m$est, m$se, dig(o), st) })
    rows[[length(rows) + 1]] <- row2("Mean, years 0--5", ms)
    write_tab(st, name, paste0("tab:", sub("tabA_", "", name)), title, sentence, paste0("l", strrep("c", length(outs))),
      paste0("Year & ", paste(SHORT[outs], collapse = " & "), " \\\\"), rows,
      paste0("Effects by year relative to operation (year 0); year $-2$ is the base. ", ci_txt, sig), size = "\\scriptsize")
  }
  zt <- c(`in` = "Inside Footprints", r02 = "in the 0.5--2 km Ring", r25 = "in the 2--5 km Ring")
  zs <- c(`in` = "inside footprints", r02 = "in the 0.5--2 km ring", r25 = "in the 2--5 km ring")
  for (z in c("in", "r02", "r25")) {
    es_tab(z, OUT[1:5], sprintf("tabA_es_%s_a", z), paste("Event-Time Estimates", zt[z], "(I)"), paste("Event-time estimates", zs[z], "(I)"))
    es_tab(z, OUT[6:10], sprintf("tabA_es_%s_b", z), paste("Event-Time Estimates", zt[z], "(II)"), paste("Event-time estimates", zs[z], "(II)"))
  }

  # A: event-time estimates by group (tree-cover loss)
  rows <- lapply(c(-6:-3, -1:8), function(ev) {
    cells <- lapply(c("het_forest", "het_open", "het_plant", "het_other"), function(h) { m <- rd("in", "loss_cum", h)[e == ev]; est_cells(m$est, m$se, 2, st) })
    row2(as.character(ev), cells) })
  write_tab(st, "tabA_es_het", "tab:es_het", "Event-Time Estimates of Tree-Cover Loss by Group",
    "Event-time estimates of tree-cover loss by group", "lcccc",
    "& Forest $\\geq$ 50\\% & Forest $<$ 50\\% & Plantation & Field crops \\\\\nYear & in 2001--02 & in 2001--02 & crops & and other \\\\",
    rows, paste0("Tree-cover loss since 2001, percent of footprint area; year $-2$ is the base. ", ci_txt, sig), size = "\\scriptsize")

  # A: benchmarks in the rings
  rows <- list()
  for (o in OUT) {
    d <- dig(o)
    cells <- unlist(lapply(c("r02", "r25"), function(z) {
      m <- rd(z, o)[term == "post"]; b <- rb(z, o)
      list(est_cells(m$est, m$se, d, st), est_cells(b[model == "none" & term == "post", est], b[model == "none" & term == "post", se], d, st),
           est_cells(b[model == "dr" & term == "post", est], b[model == "dr" & term == "post", se], d, st)) }), recursive = FALSE)
    rows[[length(rows) + 1]] <- row2(SHORT[o], cells)
  }
  write_tab(st, "tabA_bench_rings", "tab:bench_rings", "Estimators Compared in the Rings", "Estimators compared in the rings",
    "lcccccc", paste0("& \\multicolumn{3}{c}{0.5--2 km ring} & \\multicolumn{3}{c}{2--5 km ring} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\n",
                      "& DML & CS & CS-DR & DML & CS & CS-DR \\\\"), rows,
    paste0("Average effect in years 0--5. DML: double machine learning; CS: Callaway--Sant'Anna, unconditional; CS-DR: doubly robust with linear covariates. ",
           ci_txt, sig), size = "\\scriptsize", wide = TRUE)

  # A: inference
  rows <- lapply(OUT, function(o) {
    m <- rd("in", o)[term == "post"]; d <- dig(o)
    paste(SHORT[o], tnum(m$est, d), fmt(m$se, d), fmt(m$se_analytic, d), fmt(m$se_country, d), pfmt(m$p),
          pfmt(pv(m$est, m$se_country)), sep = " & ") |> paste("\\\\") })
  write_tab(st, "tabA_inference", "tab:inference", "Standard Errors of the Main Effects", "Standard errors of the main effects",
    "lcccccc", "& Effect, & \\multicolumn{3}{c}{Standard error} & \\multicolumn{2}{c}{\\textit{P} value} \\\\\n\\cmidrule(lr){3-5}\\cmidrule(lr){6-7}\n& years 0--5 & Bootstrap & Analytic & Country & Bootstrap & Country \\\\",
    rows, "Inside footprints. Bootstrap: Mammen multiplier bootstrap of the influence function (999 draws); analytic: influence-function variance; country: clustered by country.",
    size = "\\footnotesize")

  # A: further checks, tree-cover loss inside footprints, mean of years 0-5
  if (!is.null(RV)) {
    CK <- list(
      list("Timing", list(c("main_median", "Main specification (median of ten splits)"), c("main", "Main specification, first split"), c("d1c", "Anticipation 1 year, cohorts 2005--2020"),
           c("d2c", "Anticipation 2 years, cohorts 2005--2020"), c("d3c", "Anticipation 3 years, cohorts 2005--2020"),
           c("contract", "Treatment dated by the contract year"))),
      list("Comparison deals", list(c("allocated", "Contract concluded by the base year"), c("notyet", "Later-operating deals only"),
           c("never", "Never-operating and post-2020 deals only"))),
      list("Covariates and learners", list(c("cov_strict", "Covariates fixed before operation only"), c("cov_noreport", "Without reporting-based covariates"),
           c("cov_short", "Seven linear covariates of the benchmark"), c("lasso", "Lasso as the only learner"))),
      list("Shocks and sample", list(c("localdiff", "Footprint minus 2--5 km ring"), c("balanced", "Cohorts observed to year 5 (2004--2017)"),
           c("noestate", "Without former commercial estates"), c("points", "Point-located deals only"))),
      list("Outcome", list(c("loss_tc30", "Loss on pixels with tree cover $\\geq$30\\% in 2000"), c("loss_tc50", "Loss on pixels with tree cover $\\geq$50\\% in 2000"),
           c("crop_herb", "Cropland, herbaceous"), c("crop_tree", "Cropland, tree or shrub cover"), c("crop_irr", "Cropland, irrigated"))),
      list("Footprint", list(c("polyref", "Outlined deals, outline"), c("disc_poly", "Outlined deals, disc around reported point"),
           c("cap2", "Point-located deals, radius cap 2 km"), c("cap5", "Point-located deals, radius cap 5 km"))),
      list("Common deals, two dates", list(c("cs_oper", "Dated by the start of operation"), c("cs_contract", "Dated by the contract"))),
      list("Siting", list(c("rel_forest", "Loss per unit of 2000 tree cover, forested sites"), c("rel_open", "Loss per unit of 2000 tree cover, open sites"),
           c("base_forest", "Forest $\\geq$50\\% in the base year"), c("base_open", "Forest $<$50\\% in the base year"),
           c("terc1", "Lowest tercile of forest cover in 2001--02"), c("terc2", "Middle tercile"), c("terc3", "Highest tercile"))))
    rows <- list()
    for (blk in CK) {
      rows[[length(rows) + 1]] <- panel_head(blk[[1]], 4)
      for (rw in blk[[2]]) {
        if (rw[1] == "main_median") { e <- num$in_loss_cum_post; se <- num$in_loss_cum_post_se; nt <- dg$n_treat_est
        } else { r <- RV[spec == rw[1]]; if (!nrow(r)) next; e <- r$est; se <- r$se; nt <- if (rw[1] == "main") dg$n_treat_est else r$n_treated_est }
        cl <- est_cells(e, se, 2, st)
        rows[[length(rows) + 1]] <- paste(rw[2], cl$top, cl$bot, fmt(nt, 0), sep = " & ") |> paste("\\\\")
      }
    }
    write_tab(st, "tabA_checks", "tab:checks", "Further Checks of the Clearing Effect", "Further checks of the clearing effect", "lccc",
      paste0("& Tree-cover loss (pp) & ", "SE", " & Operating deals \\\\"), rows,
      paste0("Double machine learning, mean effect in years 0--5 inside footprints, one cross-fitting split except the first row. ",
             "Cropland rows: share of the footprint in the class. ", ci_txt, sig), size = "\\scriptsize\\setlength{\\rowsepgap}{1pt}")
  }

  # A: learners and overlap
  lw2 <- rbind(lw, lw_all)
  rows <- lapply(seq_len(nrow(lw2)), function(i) {
    l <- lw2[i]; lab <- if (l$o == "all") "All outcomes" else SHORT[l$o]
    paste(lab, fmt(l$lasso, 2), fmt(l$rf, 2), fmt(l$xgb, 2), fmt(l$clip, 1), fmt(l$ess, 0), fmt(l$ncell, 0), sep = " & ") |> paste("\\\\") })
  write_tab(st, "tabA_learners", "tab:learners", "Ensemble Weights and Overlap", "Ensemble weights and overlap", "lcccccc",
    "& \\multicolumn{3}{c}{Mean ensemble weight} & Clipped & Median & Cohort--year \\\\\n\\cmidrule(lr){2-4}\n& Lasso & Forest & Boosting & scores (\\%) & ESS & cells \\\\",
    rows, paste0("Inside footprints, main specification. Weights of the stacked propensity-score learner averaged over cohort--year cells; ",
                 "clipped: comparison scores set to 0.01 or 0.99; ESS: effective number of comparison deals."), size = "\\footnotesize")
}

# ------------------------------------------------------------------ numbers.tex
keys <- sort(names(R))
lines <- c("% generated by code/15_paper_tables.R from output/numbers.json, output/numbers_carbon.json and data/",
           sprintf("\\resdef{%s}{%s}", keys, unlist(R[keys])))
writeLines(lines, file.path(D_TAB, "numbers.tex"), useBytes = TRUE)
msg("numbers.tex: ", length(keys), " numbers; tables in ", paste(STYLES, collapse = ", "))
