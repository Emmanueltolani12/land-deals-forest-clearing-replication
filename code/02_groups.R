# 02_groups.R -- main specification for groups of operating deals (inside the footprint)
#   het_plant  plantation and other labour-intensive crops (oil palm, sugar, tree crops, horticulture, tobacco)
#   het_other  field crops, livestock and deals without a crop class
#   het_forest forest share >= 50 percent in 2001-2002 (GLC-FCS30D)
#   het_open   forest share < 50 percent in 2001-2002
# All comparison deals are kept; only the operating deals are split. Cohort-year cells with fewer than four
# operating deals are skipped, so each group estimate averages over the cohorts large enough to estimate.
# Output: output/estimates/in_<outcome>_het_<group>.csv (same layout as 01_main_estimates.R)
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
suppressPackageStartupMessages(library(parallel))
HET <- c("het_plant", "het_other", "het_forest", "het_open")
OUTS <- c("loss_cum", "forest", "crop")

run_group <- function(h) {
  OUTS <- c("loss_cum", "forest", "crop")
  source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
  source(file.path(ROOT, "code/00_functions.R"))
  set.seed(SEED)
  dd <- readRDS(file.path(D_DER, "deals.rds"))
  cv <- as.data.table(read_parquet(file.path(D_DER, "covariates.parquet")))[zone == "in"]
  u <- dd[role %in% c("never", "late") | (role == "treated" & t_src %in% "observed")]
  u <- merge(u, cv[, .(deal_id, b_forest)], by = "deal_id")
  keep_t <- switch(h,
    het_plant  = u$labour_class %in% "labour_intensive",
    het_other  = !(u$labour_class %in% "labour_intensive"),
    het_forest = u$b_forest >= 50,
    het_open   = u$b_forest < 50)
  u <- u[role != "treated" | keep_t]
  u[, G := fifelse(role == "never", 0L, as.integer(G))]
  X <- as.matrix(cv[match(u$deal_id, deal_id), !c("deal_id", "zone")]); rownames(X) <- u$deal_id
  units <- u[, .(id = deal_id, G, iso3)]
  folds <- make_folds(units); cache <- new.env()
  cohorts <- sort(unique(units$G[units$G >= G_MIN & units$G <= G_MAX]))
  pan <- as.data.table(read_parquet(file.path(D_DER, "panel.parquet")))[zone == "in"]
  for (o in OUTS) {
    fit <- dml_sdid(pan[, .(id = deal_id, year, y = get(o))], units, X, delta = 1, cohorts = cohorts, folds = folds,
                    ps_cache = cache, years = Y0:Y1, verbose = FALSE)
    res <- aggregate_es(fit, cluster = "iso3")
    res[, `:=`(zone = "in", outcome = o, spec = h, n_units = fit$N, n_deals_treated = sum(units$G %in% cohorts))]
    res[, n_cells_post := fit$gt[e >= 0, .N]]
    fwrite(res, file.path(D_EST, sprintf("in_%s_%s.csv", o, h)))
    fwrite(fit$gt, file.path(D_EST, "gt", sprintf("in_%s_%s.csv", o, h)))
  }
  h
}

cl <- makeCluster(4)
on.exit(stopCluster(cl))
done <- parLapply(cl, HET, run_group)
msg("heterogeneity done:", paste(unlist(done), collapse = ", "))
