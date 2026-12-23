# 06_benchmarks.R -- Callaway and Sant'Anna (2021) estimates without machine learning, same samples
#
# For each zone and outcome of the main specification: (a) no covariates; (b) doubly robust with a short
# linear covariate list (baseline level of the outcome, baseline cropland and forest share, log deal size,
# travel time, region). Not-yet-treated and never-operating comparison deals, one anticipation year,
# universal base period, did 2.x. Bootstrap at the deal level.
# Output: output/estimates/bench_<zone>_<outcome>.csv (both models; event study, post mean e = 0-5, pre mean e <= -3)
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
suppressPackageStartupMessages(library(did))
OUT_YEARS <- list(crop = 2001:2022, forest = 2001:2022, loss_cum = 2001:2022, ndvi = 2001:2022, ndvimax = 2001:2022,
                  npp = 2001:2022, burn = 2001:2022, imp = 2001:2018, ntl = 2001:2013, rain = 2001:2022)
dd <- readRDS(file.path(D_DER, "deals.rds"))
u <- dd[role %in% c("never", "late") | (role == "treated" & t_src %in% "observed")]
u[, Gd := fifelse(role == "never", 0L, as.integer(G))]
u[Gd > G_MAX, Gd := 0L]                       # did: late deals enter as never treated within the window...
pan <- as.data.table(read_parquet(file.path(D_DER, "panel.parquet")))
cv <- as.data.table(read_parquet(file.path(D_DER, "covariates.parquet")))

summ <- function(es, lab) {
  ix <- es$egt >= 0 & es$egt <= 5; ip <- es$egt <= -3
  V <- es$inf.function$dynamic.inf.func.e
  n <- nrow(V)
  f <- function(w) { est <- sum(es$att.egt * w); se <- sd(as.numeric(V %*% w)) / sqrt(n); c(est, se) }
  a <- f(ix / sum(ix)); b <- f(ip / sum(ip))
  rbind(data.table(term = paste0("e", es$egt), e = es$egt, est = es$att.egt, se = es$se.egt),
        data.table(term = c("post", "pre"), e = NA, est = c(a[1], b[1]), se = c(a[2], b[2])))[, model := lab][]
}

set.seed(SEED)
for (z in c("in", "r02", "r25")) for (o in names(OUT_YEARS)) {
  yrs <- OUT_YEARS[[o]]
  # ...but only until they start: late deals' years from G - 1 on are dropped (anticipation year included)
  d <- merge(pan[zone == z & year %in% yrs, .(deal_id, year, y = get(o))], u[, .(deal_id, Gd, G, role)], by = "deal_id")
  d <- d[!(role == "late" & year >= G - 1)]
  d <- merge(d, cv[zone == z], by = "deal_id")
  d <- d[is.finite(y)]
  res <- list()
  for (cvm in c("none", "dr")) {
    xf <- if (cvm == "none") ~1 else as.formula(paste("~", paste(c(if (paste0("b_", o) %in% names(d)) paste0("b_", o),
                                                                       "b_crop", "b_forest", "log_size", "travel_min", "r_W", "r_C", "r_S"), collapse = "+")))
    a <- tryCatch(att_gt(yname = "y", tname = "year", idname = "deal_id", gname = "Gd", data = as.data.frame(d),
                         xformla = xf, control_group = "notyettreated", anticipation = 1, base_period = "universal",
                         est_method = if (cvm == "none") "reg" else "dr", allow_unbalanced_panel = TRUE,
                         bstrap = TRUE, biters = 999, print_details = FALSE),
                  error = function(e) { msg(z, o, cvm, "failed:", conditionMessage(e)); NULL })
    if (is.null(a)) next
    es <- aggte(a, type = "dynamic", min_e = E_MIN, max_e = E_MAX, na.rm = TRUE)
    res[[cvm]] <- summ(es, cvm)
  }
  if (length(res)) {
    out <- rbindlist(res)[, `:=`(zone = z, outcome = o)]
    fwrite(out, file.path(D_EST, paste0("bench_", z, "_", o, ".csv")))
    msg(z, o, paste(out[term == "post", sprintf("%s %.3f (%.3f)", model, est, se)], collapse = " | "))
  }
}
