# 08_inference_checks.R -- inference checks on the main estimate (tree-cover loss inside footprints)
#
#   pretest     joint Wald test that the event-time effects of years -6 to -3 are zero (influence-function
#               covariance, deal level and country clusters)
#   honestdid   Rambachan and Roth (2023) bounds on the mean effect in years 0-5 under relative-magnitude and
#               smoothness restrictions on departures from parallel trends (pre: -6..-3, reference -2, post: -1..5)
#   wildcl      wild cluster bootstrap-t by country (Webb six-point weights, studentised in every draw) and t(G - 1) p-values
#   support     treated deals, cohorts, comparison deals and effective sample size by event time
#   rawpaths    raw mean cumulative loss of operating deals and of never-operating and post-2020 deals by event time
# Inputs:  output/fits/ps/fit_in_loss_cum_main.rds (01_main_estimates.R), data/panel.parquet, deals.rds
# Outputs: output/checks/inference_*.csv
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
source(file.path(ROOT, "code/00_functions.R"))
suppressPackageStartupMessages(library(HonestDiD))
D_CHK <- file.path(ROOT, "output/checks"); dir.create(D_CHK, showWarnings = FALSE, recursive = TRUE)

fit <- readRDS(file.path(D_FIT, "ps", "fit_in_loss_cum_main.rds"))
gt <- fit$gt; inf <- fit$inf; N <- fit$N; units <- fit$units
ng <- units[G > 0, .N, by = G]; pg <- setNames(ng$N / N, ng$G); Gi <- units$G
agg <- function(rows) {                               # as in aggregate_es()
  p <- pg[as.character(gt$g[rows])]; w <- p / sum(p)
  IF <- as.numeric(inf[, rows, drop = FALSE] %*% w)
  ind <- matrix(vapply(gt$g[rows], function(gg) as.numeric(Gi == gg), numeric(N)), nrow = N)
  w1 <- sweep(ind, 2, p) / sum(p)
  w2 <- matrix(rowSums(sweep(ind, 2, p)), ncol = 1) %*% matrix(p / sum(p)^2, nrow = 1)
  list(est = sum(w * gt$att[rows]), IF = IF + as.numeric((w1 - w2) %*% gt$att[rows]))
}
es <- sort(unique(gt$e)); L <- lapply(es, function(e) agg(which(gt$e == e)))
th <- setNames(sapply(L, `[[`, "est"), es); IFm <- sapply(L, `[[`, "IF"); colnames(IFm) <- es
V_dl <- crossprod(IFm) / N^2                                       # deal-level covariance of theta(e)
S_c <- rowsum(IFm, units$iso3); Gc <- nrow(S_c)
V_cl <- crossprod(S_c) * Gc / (Gc - 1) / N^2                       # country-cluster covariance

# ---- joint pre-test
pre <- as.character(-6:-3)
wald <- function(V) { b <- th[pre]; s <- drop(t(b) %*% solve(V[pre, pre]) %*% b); c(stat = s, df = length(pre), p = 1 - pchisq(s, length(pre))) }
pt <- rbind(data.table(cov = "deal", t(wald(V_dl))), data.table(cov = "country", t(wald(V_cl))))
pt[, `:=`(pre_coefs = paste(round(th[pre], 2), collapse = " "), n_clusters = Gc)]
fwrite(pt, file.path(D_CHK, "inference_pretest.csv")); print(pt)

# ---- HonestDiD: pre -6..-3, reference -2 (omitted), post -1..5; target = mean of years 0..5
post <- as.character(-1:5); ix <- c(pre, post)
lvec <- matrix(c(0, rep(1 / 6, 6)), ncol = 1)
hd <- list()
for (cv in c("deal", "country")) {
  V <- if (cv == "deal") V_dl else V_cl
  b <- th[ix]; S <- V[ix, ix]
  orig <- constructOriginalCS(betahat = b, sigma = S, numPrePeriods = 4, numPostPeriods = 7, l_vec = lvec)
  rm <- createSensitivityResults_relativeMagnitudes(betahat = b, sigma = S, numPrePeriods = 4, numPostPeriods = 7,
                                                    l_vec = lvec, Mbarvec = c(0.25, 0.5, 0.75, 1, 1.5, 2))
  sd <- createSensitivityResults(betahat = b, sigma = S, numPrePeriods = 4, numPostPeriods = 7, l_vec = lvec,
                                 Mvec = c(0, 0.1, 0.2, 0.3, 0.5))
  hd[[cv]] <- rbind(data.table(cov = cv, restriction = "original", M = NA_real_, lb = as.numeric(orig$lb), ub = as.numeric(orig$ub)),
                    data.table(cov = cv, restriction = "relative magnitude", M = rm$Mbar, lb = as.numeric(rm$lb), ub = as.numeric(rm$ub)),
                    data.table(cov = cv, restriction = "smoothness", M = sd$M, lb = as.numeric(sd$lb), ub = as.numeric(sd$ub)))
}
hd <- rbindlist(hd); fwrite(hd, file.path(D_CHK, "inference_honestdid.csv")); print(hd)

# ---- wild cluster bootstrap by country (Webb weights)
IFp <- rowMeans(IFm[, as.character(0:5)])
Sp <- rowsum(IFp, units$iso3)[, 1]
set.seed(SEED); B <- 99999
webb <- c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5))
Wb <- matrix(sample(webb, Gc * B, replace = TRUE), Gc, B)
est <- mean(th[as.character(0:5)]); se_cl <- sqrt(sum(Sp^2) * Gc / (Gc - 1)) / N
S <- Wb * Sp                                                         # country scores with random weights
t_b <- (colSums(S) / N) / (sqrt(colSums(sweep(S, 2, colMeans(S))^2) * Gc / (Gc - 1)) / N)
q_b <- quantile(abs(t_b), 0.95, names = FALSE)
wc <- data.table(est = est, se_country = se_cl, p_normal = 2 * pnorm(-abs(est / se_cl)),
                 p_t = 2 * pt(-abs(est / se_cl), df = Gc - 1), p_boot = mean(abs(t_b) >= abs(est / se_cl)),
                 lo_boot = est - q_b * se_cl, hi_boot = est + q_b * se_cl, draws = B, clusters = Gc,
                 share_largest_cluster = max(table(units$iso3[units$G > 0])) / sum(units$G > 0))
fwrite(wc, file.path(D_CHK, "inference_wildcluster.csv")); print(wc)

# ---- support by event time
sup <- gt[, .(cohorts = .N, treated = sum(n_treat), comp_median = median(n_comp), ess_median = median(ess_comp),
              ess_min = min(ess_comp), clipped = mean(share_clipped)), by = e][order(e)]
fwrite(sup, file.path(D_CHK, "inference_support.csv")); print(sup)

# ---- raw paths: operating deals by event time vs never-operating and post-2020 deals in the same calendar years
pan <- as.data.table(read_parquet(file.path(D_DER, "panel.parquet")))[zone == "in"]
u <- units[, .(id, G)]
p <- merge(pan[, .(id = deal_id, year, y = loss_cum)], u, by = "id")
cm <- p[G == 0 | G > G_MAX, .(comp = mean(y, na.rm = TRUE)), by = year]
tr <- p[G >= G_MIN & G <= G_MAX][, e := year - G][e >= -6 & e <= 8]
tr <- merge(tr, cm, by = "year")
rp <- tr[, .(treated = mean(y, na.rm = TRUE), comparison_same_years = mean(comp), deals = uniqueN(id)), by = e][order(e)]
fwrite(rp, file.path(D_CHK, "inference_rawpaths.csv")); print(rp)
