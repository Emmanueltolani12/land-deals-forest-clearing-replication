# 03_simulation_check.R -- the estimator of 00_functions.R on simulated data with known effects
#
# Design (fixed seed): 320 units over 2001-2022; six cohorts operating in 2006, 2008, ..., 2016 (40 units each) and
# 80 never-operating units; six covariates. Selection into cohorts and the outcome trend both depend on the
# covariates, so an unconditional comparison is biased. True effects: 0.5 in the year before operation
# (anticipation), 1.5 + 0.7 e in years e = 0, ..., 5 after operation (mean 3.25), none before.
# Output: output/estimates/simulation_check.csv (true and estimated mean effects for years 0-5, years <= -3 and
#         year -1, with bootstrap standard errors)
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
source(file.path(ROOT, "code", "00_functions.R"))
set.seed(SEED)

N <- 320; years <- 2001:2022; cohorts <- seq(2006, 2016, 2)
X <- matrix(rnorm(N * 6), N, 6, dimnames = list(as.character(1:N), paste0("x", 1:6)))
score <- 0.8 * X[, 1] - 0.6 * X[, 2] + 0.4 * X[, 3] * (X[, 4] > 0)
rk <- rank(score + rnorm(N, sd = 0.5))                       # higher score -> treated, and earlier
G <- integer(N)
treated <- order(-rk)[1:240]
G[treated] <- rep(cohorts, each = 40)[rank(-rk[treated] + rnorm(240, sd = 30), ties.method = "first")]
units <- data.table(id = 1:N, G = G, iso3 = paste0("C", sample(1:25, N, replace = TRUE)))
te <- function(e) ifelse(e == -1, 0.5, ifelse(e >= 0 & e <= 99, 1.5 + 0.7 * pmin(e, 5), 0))
dat <- CJ(id = 1:N, year = years)
a_u <- rnorm(N); trend_u <- 0.15 * X[, 1] + 0.10 * X[, 2]^2 - 0.10 * X[, 5]
dat[, `:=`(a = a_u[id], trend = trend_u[id], G = G[id])]
dat[, y := 5 + a + trend * (year - 2001) + rnorm(.N, sd = 0.6) + fifelse(G > 0, te(year - G), 0)]

fit <- dml_sdid(dat[, .(id, year, y)], units, X, delta = 1, cohorts = cohorts, verbose = FALSE)
res <- aggregate_es(fit, B = 499, cluster = "iso3")
true <- c(post = mean(te(0:5)), pre = 0, `e-1` = 0.5)
out <- res[term %in% names(true), .(term, true = true[term], est, se)]
fwrite(out, file.path(D_EST, "simulation_check.csv"))
print(out)
