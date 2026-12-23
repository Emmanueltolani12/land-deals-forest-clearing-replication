# 04_diagnostics.R -- diagnostics of the main estimate
#
# (1) Estimated cohorts: operating deals in cohorts that enter the estimates and all operating deals.
# (2) Contract timing: year the contract was concluded relative to the base year (g - 2) of operating deals,
#     and contract years of the comparison deals.
# (3) Weight concentration: cohort-year cells (years 0-5, tree-cover loss inside footprints) whose comparison
#     deals have an effective sample size below 5, and the mean effect in years 0-5 when those cells are
#     replaced by the unadjusted difference-in-differences of the same cell.
# Inputs:  data/deals.rds, panel.parquet, covariates.parquet, startup_dates.csv;
#          output/estimates/gt/in_loss_cum_main.csv (01_main_estimates.R)
# Outputs: output/estimates/cell_diagnostics.csv, output/numbers_diag.json
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
suppressPackageStartupMessages({library(jsonlite); library(arrow)})

ESS_MIN <- 5
u <- as.data.table(readRDS(file.path(D_DER, "deals.rds")))[role %in% c("treated", "never", "late")]
u <- u[role != "treated" | t_src %in% "observed"]
u[, G := fifelse(role == "never", 0L, as.integer(G))]
cv <- as.data.table(read_parquet(file.path(D_DER, "covariates.parquet")))[zone == "in"]
u <- u[deal_id %in% cv$deal_id]
gt <- fread(file.path(D_EST, "gt", "in_loss_cum_main.csv"))
out <- list()

# (1) estimated cohorts
tr <- u[role == "treated"]
est_coh <- sort(unique(gt$g))
out$n_treat_est <- tr[G %in% est_coh, .N]
out$n_treat_skipped <- tr[!G %in% est_coh, .N]
out$cohorts_skipped <- paste(sort(unique(tr[!G %in% est_coh, G])), collapse = " and ")

# (2) contract timing
trc <- tr[!is.na(y_concl)]
out$n_op_contract <- nrow(trc)
out$share_op_contract_after_base <- 100 * mean(trc$y_concl > trc$G - 2)
out$median_op_minus_contract <- median(trc$G - trc$y_concl)
out$n_never_no_contract <- u[G == 0, sum(is.na(y_concl))]
out$n_late_contract_after_2015 <- u[role == "late", sum(y_concl > 2015, na.rm = TRUE)]
# dated start-up phase (Land Matrix "start-up" entries: clearing and building before production)
lm <- fread(file.path(D_IN, "startup_dates.csv"))
su <- merge(tr[, .(deal_id, G)], lm, by = "deal_id")[!is.na(y_startup)]
out$n_op_startup <- nrow(su)
out$median_op_minus_startup <- median(su[y_startup <= G, G - y_startup])

# (3) weight concentration in the cohort-year cells of the main estimate
p <- as.data.table(read_parquet(file.path(D_DER, "panel.parquet")))[zone == "in" & deal_id %in% u$deal_id]
w <- dcast(p, deal_id ~ year, value.var = "loss_cum"); setkey(w, deal_id)
raw_did <- function(g, t) {
  b <- g - 2; trd <- u[G == g, deal_id]; co <- u[G == 0 | G > max(t, b) + 1, deal_id]
  dy <- function(ids) w[J(ids)][[as.character(t)]] - w[J(ids)][[as.character(b)]]
  mean(dy(trd), na.rm = TRUE) - mean(dy(co), na.rm = TRUE)
}
cells <- gt[e >= 0 & e <= 5]
cells[, raw := mapply(raw_did, g, t)]
cells[, low_ess := ess_comp < ESS_MIN]
fwrite(cells[, .(g, t, e, att, raw, n_treat, n_comp, ess_comp, share_clipped, low_ess)], file.path(D_EST, "cell_diagnostics.csv"))
mean_es <- function(x) { d <- copy(cells); d[, y := x]; mean(d[, .(th = sum(y * n_treat) / sum(n_treat)), by = e]$th) }
for (ev in c(0, 3, 5, 8)) out[[paste0("n_treat_e", ev)]] <- gt[e == ev, sum(n_treat)]
out$n_cohorts_e5 <- gt[e == 5, .N]
out$n_cells_post <- nrow(cells)
out$n_cells_low_ess <- sum(cells$low_ess)
out$cells_low_ess <- paste(cells[low_ess == TRUE, sprintf("%d cohort in %d", g, t)], collapse = "; ")
out$post_dml <- mean_es(cells$att)
out$post_raw <- mean_es(cells$raw)
out$post_low_ess_raw <- mean_es(ifelse(cells$low_ess, cells$raw, cells$att))
write_json(out, "output/numbers_diag.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
msg("diagnostics:", out$n_treat_est, "deals in estimated cohorts;", out$n_cells_low_ess, "of", out$n_cells_post,
    "cells with ESS <", ESS_MIN, "; mean 0-5:", round(out$post_dml, 2), "->", round(out$post_low_ess_raw, 2))
