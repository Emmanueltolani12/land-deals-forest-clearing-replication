# 14_carbon.R -- carbon released by the clearing that operation causes, and its social cost.
#
# Inputs: data/carbon_density.csv (Spawn et al. 2020 biomass carbon, 2010), deals.rds, covariates.parquet (baseline
#         forest share); output/numbers.json (13_summary_numbers.R)
# Output: output/numbers_carbon.json (read by 15_paper_tables.R)
#
# Clearing per 1,000 ha of footprint = 10 x the average effect on cumulative tree-cover loss (percent of area,
# years 0-5). Carbon per cleared hectare = mean biomass carbon (above + below ground, Mg C/ha) on forested
# 300 m cells of the treated footprints; CO2 = C x 44/12. Social cost of carbon USD 185 per t CO2
# (Rennert et al. 2022, 2020 dollars, near-term 2 percent discounting). Totals assume that each footprint loses
# the average share; they are illustrations, not estimates.
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
suppressPackageStartupMessages({library(jsonlite); library(arrow)})

num <- fromJSON("output/numbers.json")
cb  <- fread(file.path(D_RAW, "carbon_density.csv"))
dl  <- as.data.table(readRDS(file.path(D_DER, "deals.rds")))
cv  <- as.data.table(read_parquet(file.path(D_DER, "covariates.parquet")))[zone == "in", .(deal_id, b_forest)]
tr  <- dl[role == "treated" & t_src == "observed", .(deal_id, fp_ha)]
tr  <- merge(merge(tr, cb, by = "deal_id"), cv, by = "deal_id")
stopifnot(nrow(tr) == num$n_treated)

SCC <- 185
m <- fread(file.path(D_EST, "in_loss_cum_main.csv"))[term == "post"]; att <- m$est; att_se <- m$se   # full precision
att_f <- fread(file.path(D_EST, "in_loss_cum_het_forest.csv"))[term == "post", est]
c_for <- mean(tr$c_forest, na.rm = TRUE)                 # Mg C per forested ha, treated footprints
c_for_fs <- mean(tr[b_forest >= 50]$c_forest, na.rm = TRUE)
co2_per_ha <- c_for * 44 / 12
ha_per_1000 <- 10 * att                                  # ha cleared per 1,000 ha of footprint
co2_per_1000 <- ha_per_1000 * co2_per_ha                 # t CO2 per 1,000 ha of footprint
usd_per_1000 <- co2_per_1000 * SCC
fp_total <- sum(tr$fp_ha)
ha_total <- att / 100 * fp_total
co2_total_mt <- ha_total * co2_per_ha / 1e6
usd_total_bn <- co2_total_mt * 1e6 * SCC / 1e9
# forested sites: larger clearing on denser forest
fs <- tr[b_forest >= 50]
ha_fs_per_1000 <- 10 * att_f
co2_fs_per_1000 <- ha_fs_per_1000 * c_for_fs * 44 / 12

out <- list(
  carbon_n = nrow(tr), carbon_c_forest = c_for, carbon_c_forest_fs = c_for_fs,
  carbon_c_all = mean(tr$c_all, na.rm = TRUE), carbon_co2_per_ha = co2_per_ha, scc_usd = SCC,
  carbon_ha_per_1000 = ha_per_1000, carbon_ha_per_1000_lo = 10 * (att - 1.96 * att_se),
  carbon_ha_per_1000_hi = 10 * (att + 1.96 * att_se),
  carbon_co2_per_1000 = co2_per_1000, carbon_usd_per_1000_m = usd_per_1000 / 1e6,
  carbon_usd_per_ha_fp = usd_per_1000 / 1000,
  carbon_fp_total_mha = fp_total / 1e6, carbon_ha_total = ha_total, carbon_co2_total_mt = co2_total_mt,
  carbon_usd_total_bn = usd_total_bn,
  carbon_ha_fs_per_1000 = ha_fs_per_1000, carbon_co2_fs_per_1000 = co2_fs_per_1000,
  carbon_usd_fs_per_ha_fp = co2_fs_per_1000 * SCC / 1000)
# upper scenario: the 2010 carbon density of the pixels actually lost after operation began (loss years from 2011,
# after the biomass map's year; 09_landcover_checks.R), in place of the forest-cell density
fd <- file.path(ROOT, "output/checks/landcover_density.csv")
if (file.exists(fd)) {
  c_clr <- fread(fd)[period == "operating, from year -1", density_MgC_ha]
  out$carbon_c_cleared <- c_clr
  out$carbon_usd_per_ha_fp_hi <- ha_per_1000 * c_clr * 44 / 12 * SCC / 1000
  out$carbon_usd_fs_per_ha_fp_hi <- ha_fs_per_1000 * c_clr * 44 / 12 * SCC / 1000
  out$carbon_usd_total_bn_hi <- ha_total * c_clr * 44 / 12 * SCC / 1e9
}
write_json(out, "output/numbers_carbon.json", auto_unbox = TRUE, digits = 8, pretty = TRUE)
msg("carbon: ", round(c_for, 1), " Mg C/ha forested; ", round(co2_per_1000), " t CO2 per 1,000 ha footprint; total ",
    round(co2_total_mt, 2), " Mt CO2, USD ", round(usd_total_bn, 2), " bn")
