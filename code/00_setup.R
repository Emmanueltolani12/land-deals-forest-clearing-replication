# 00_setup.R -- paths, constants and helpers, sourced by every script. Run the scripts from the package root.
suppressPackageStartupMessages({ library(data.table); library(sf); library(arrow) })
ROOT <- Sys.getenv("LSLA_DML_ROOT", unset = "")
if (!nzchar(ROOT)) ROOT <- normalizePath(".", winslash = "/")
if (!file.exists(file.path(ROOT, "code", "00_setup.R"))) stop("Run the scripts from the package root (the folder that holds code/).")
Sys.setenv(LSLA_DML_ROOT = ROOT)
D_IN <- D_RAW <- D_DER <- file.path(ROOT, "data")          # cleaned analysis data (read only)
D_FIT <- file.path(ROOT, "output/fits")                     # fitted models and propensity scores (intermediate)
D_EST <- file.path(ROOT, "output/estimates"); D_FIG <- file.path(ROOT, "output/figures"); D_TAB <- file.path(ROOT, "output/tables")
for (d in c(D_FIT, D_EST, D_FIG, D_TAB, file.path(ROOT, "logs"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
AEA <- "ESRI:102022"; Y0 <- 2001; Y1 <- 2022; G_MIN <- 2003; G_MAX <- 2020; E_MIN <- -6; E_MAX <- 8; SEED <- 20261220
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
