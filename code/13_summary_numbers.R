# 13_summary_numbers.R -- summary tables and the numbers quoted in the text
# Inputs:  output/estimates/*.csv, data/deals.rds, panel.parquet
# Outputs: output/tables/table1_sample.csv      deals by role and footprint
#          output/tables/table2_main.csv        inside the footprint: DML and CS estimates for every outcome
#          output/tables/table3_rings.csv       DML mean effect in years 0-5 by zone
#          output/tables/table4_heterogeneity.csv
#          output/numbers.json                  numbers quoted in the text
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
LAB <- c(loss_cum = "Tree-cover loss since 2001 (% of area)", forest = "Forest share (%)", crop = "Cropland share (%)",
         ndvimax = "Peak NDVI", ndvi = "Mean NDVI", npp = "Net primary production (g C/m2)",
         burn = "Burned share (%)", imp = "Impervious share (%)", ntl = "Night lights (DMSP DN)",
         rain = "Rainfall, placebo (mm)")
ORDER <- names(LAB)
rd <- function(z, o, s = "main") { f <- file.path(D_EST, sprintf("%s_%s_%s.csv", z, o, s)); if (file.exists(f)) fread(f) }
fmt <- function(x, d) formatC(x, format = "f", digits = d, big.mark = ",")
dig <- function(o) if (o %in% c("ndvi", "ndvimax")) 3 else if (o %in% c("npp", "rain")) 1 else 2
star <- function(p) ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.1, "*", "")))
cell <- function(est, se, d, p = 2 * pnorm(-abs(est / se))) paste0(fmt(est, d), star(p), " (", fmt(se, d), ")")

dd <- readRDS(file.path(D_DER, "deals.rds"))
s <- dd[role %in% c("never", "late") | (role == "treated" & t_src %in% "observed")]
t1 <- s[, .(deals = .N, outlines = sum(footprint == "polygon"), countries = uniqueN(iso3),
            median_ha = round(median(fp_ha)), foreign = sum(investor_foreign %in% TRUE)), by = role]
t1[, role := c(treated = "Started operating 2003-2020", never = "Never operating", late = "Started operating after 2020")[role]]
fwrite(t1, file.path(D_TAB, "table1_sample.csv"))

# ---- Table 2: inside the footprint
t2 <- rbindlist(lapply(ORDER, function(o) {
  m <- rd("in", o); if (is.null(m)) return(NULL)
  b <- fread(file.path(D_EST, sprintf("bench_in_%s.csv", o)))
  d <- dig(o)
  data.table(outcome = LAB[o], okey = o,
             pre_mean = fmt(m$y_pre_treat[1], d),
             dml_post = cell(m[term == "post", est], m[term == "post", se], d),
             dml_pre = cell(m[term == "pre", est], m[term == "pre", se], d),
             dml_ant = cell(m[term == "e-1", est], m[term == "e-1", se], d),
             cs_none = cell(b[model == "none" & term == "post", est], b[model == "none" & term == "post", se], d),
             cs_dr = if (nrow(b[model == "dr" & term == "post"])) cell(b[model == "dr" & term == "post", est], b[model == "dr" & term == "post", se], d) else "",
             post_est = m[term == "post", est], post_se = m[term == "post", se], post_se_country = m[term == "post", se_country],
             post_p = m[term == "post", p], n_units = m$n_units[1], n_treated = m$n_deals_treated[1])
}))
fwrite(t2, file.path(D_TAB, "table2_main.csv"))

# ---- Table 3: rings
t3 <- rbindlist(lapply(ORDER, function(o) {
  r <- lapply(c("in", "r02", "r25"), function(z) rd(z, o)); if (any(sapply(r, is.null))) return(NULL)
  d <- dig(o)
  data.table(outcome = LAB[o], okey = o,
             inside = cell(r[[1]][term == "post", est], r[[1]][term == "post", se], d),
             r02 = cell(r[[2]][term == "post", est], r[[2]][term == "post", se], d),
             r25 = cell(r[[3]][term == "post", est], r[[3]][term == "post", se], d),
             r02_pre_mean = fmt(r[[2]]$y_pre_treat[1], d), r25_pre_mean = fmt(r[[3]]$y_pre_treat[1], d))
}))
fwrite(t3, file.path(D_TAB, "table3_rings.csv"))

# ---- Table 4: heterogeneity
HL <- c(het_plant = "Plantation and labour-intensive crops", het_other = "Field crops and other",
        het_forest = "Forest share >= 50% in 2001-02", het_open = "Forest share < 50% in 2001-02")
t4 <- rbindlist(lapply(names(HL), function(h) rbindlist(lapply(c("loss_cum", "forest", "crop"), function(o) {
  m <- rd("in", o, h); if (is.null(m)) return(NULL)
  data.table(group = HL[h], okey = o, est = m[term == "post", est], se = m[term == "post", se],
             txt = cell(m[term == "post", est], m[term == "post", se], 2), n_treated = m$n_deals_treated[1],
             pre_mean = m$y_pre_treat[1])
}))))
if (nrow(t4)) fwrite(t4, file.path(D_TAB, "table4_heterogeneity.csv"))

# ---- robustness summary (inside, key outcomes)
rob <- rbindlist(lapply(c("loss_cum", "forest", "crop", "ndvimax", "ntl"), function(o)
  rbindlist(lapply(c("main", "delta0", "all_timing", "polygons", "no_overlap"), function(sp) {
    m <- rd("in", o, sp); if (is.null(m)) return(NULL)
    data.table(okey = o, spec = sp, est = m[term == "post", est], se = m[term == "post", se], n_treated = m$n_deals_treated[1])
  }))))
fwrite(rob, file.path(D_TAB, "robustness.csv"))

# ---- numbers for the text
num <- list(
  n_universe = 766L,
  n_treated = s[role == "treated", .N], n_never = s[role == "never", .N], n_late = s[role == "late", .N],
  n_countries = uniqueN(s$iso3), n_outlines_treated = s[role == "treated" & footprint == "polygon", .N],
  median_fp_ha = round(s[role == "treated", median(fp_ha)]),
  n_imputed = dd[role == "treated" & t_src %in% "imputed", .N],
  cohort_min = min(s[role == "treated", G]), cohort_max = max(s[role == "treated", G]))
for (o in ORDER) for (z in c("in", "r02", "r25")) {
  m <- rd(z, o); if (is.null(m)) next
  num[[paste0(z, "_", o, "_post")]] <- round(m[term == "post", est], 4)
  num[[paste0(z, "_", o, "_post_se")]] <- round(m[term == "post", se], 4)
  num[[paste0(z, "_", o, "_post_se_country")]] <- round(m[term == "post", se_country], 4)
  num[[paste0(z, "_", o, "_pre")]] <- round(m[term == "pre", est], 4)
  num[[paste0(z, "_", o, "_pre_se")]] <- round(m[term == "pre", se], 4)
  num[[paste0(z, "_", o, "_ant")]] <- round(m[term == "e-1", est], 4)
  num[[paste0(z, "_", o, "_ant_se")]] <- round(m[term == "e-1", se], 4)
  num[[paste0(z, "_", o, "_premean")]] <- round(m$y_pre_treat[1], 4)
  num[[paste0(z, "_", o, "_hi")]] <- round(m[term == "post", hi], 4)
  num[[paste0(z, "_", o, "_lo")]] <- round(m[term == "post", lo], 4)
  bf <- file.path(D_EST, sprintf("bench_%s_%s.csv", z, o))
  if (file.exists(bf)) { b <- fread(bf)[term == "post"]
    for (md in b$model) { num[[paste0("cs_", md, "_", z, "_", o)]] <- round(b[model == md, est], 4)
                          num[[paste0("cs_", md, "_", z, "_", o, "_se")]] <- round(b[model == md, se], 4) } }
  for (ev in c(0, 3, 5, 8)) { tm <- paste0("e", ev); if (nrow(m[term == tm])) num[[paste0(z, "_", o, "_e", ev)]] <- round(m[term == tm, est], 4) }
}
for (i in seq_len(nrow(rob))) num[[paste0("rob_", rob$okey[i], "_", rob$spec[i])]] <- round(rob$est[i], 4)
for (i in seq_len(nrow(rob))) num[[paste0("rob_", rob$okey[i], "_", rob$spec[i], "_se")]] <- round(rob$se[i], 4)
if (nrow(t4)) for (i in seq_len(nrow(t4))) {
  h <- names(HL)[match(t4$group[i], HL)]
  num[[paste0(h, "_", t4$okey[i])]] <- round(t4$est[i], 4); num[[paste0(h, "_", t4$okey[i], "_se")]] <- round(t4$se[i], 4)
  num[[paste0(h, "_n")]] <- t4$n_treated[i]
}
gtw <- rbindlist(lapply(list.files(file.path(D_EST, "gt"), "^in_.*_main\\.csv$", full.names = TRUE), fread))
num$learner_w_lasso <- round(mean(gtw$w_lasso), 2); num$learner_w_rf <- round(mean(gtw$w_rf), 2)
num$learner_w_xgb <- round(mean(gtw$w_xgb), 2); num$share_clipped <- round(mean(gtw$share_clipped), 3)
num$ess_comp_median <- round(median(gtw$ess_comp), 1)
jsonlite::write_json(num, file.path(ROOT, "output/numbers.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
msg("tables and numbers written:", length(num), "numbers")
print(t2[, .(outcome, pre_mean, dml_post, dml_pre, dml_ant, cs_none, cs_dr)])
