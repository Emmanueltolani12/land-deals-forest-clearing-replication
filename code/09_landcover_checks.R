# 09_landcover_checks.R -- what the cleared land was and became, and its carbon density
#
# From the pixel histograms (lost pixels by loss year, oil palm 2019, tree cover 2000, cover class 2000 and
# class 2022) and the biomass of lost pixels:
#   transitions  area shares of lost pixels by cover in 2000, tree-cover bin in 2000, class in 2022 and oil palm,
#                for operating deals after the start of preparation (loss year >= G - 1), operating deals before
#                (loss year <= G - 3) and comparison deals (never-operating and post-2020 deals, loss 2004-2020)
#   density      2010 biomass carbon (Mg C/ha) of the pixels lost after operation began, for loss years >= 2011
#                (after the biomass map's year), against the forest-cell density used in the carbon scenario
# Inputs:  data/cleared_pixels.csv, loss_canopy_biomass.csv, deals.rds
# Outputs: output/checks/landcover_transitions.csv, output/checks/landcover_density.csv
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
suppressPackageStartupMessages(library(jsonlite))
D_CHK <- file.path(ROOT, "output/checks")

u <- as.data.table(readRDS(file.path(D_DER, "deals.rds")))[role %in% c("treated", "never", "late")]
u <- u[role != "treated" | t_src %in% "observed"]
h <- fread(file.path(D_RAW, "cleared_pixels.csv"))[zone == "in" & deal_id %in% u$deal_id]
px <- rbindlist(lapply(seq_len(nrow(h)), function(i) {
  x <- fromJSON(gsub("\"\"", "\"", h$hist[i], fixed = TRUE)); if (!length(x)) return(NULL)
  k <- as.numeric(names(x)); data.table(deal_id = h$deal_id[i], code = k, n = as.numeric(unlist(x)))
}))
px[, `:=`(ly = code %/% 1e6 + 2000, op = (code %/% 1e5) %% 10, tcb = (code %/% 1e4) %% 10,
          g00 = (code %/% 1e3) %% 10, c22 = code %% 1000)]
grp22 <- function(c) fcase(c %in% c(10, 11), "cropland, herbaceous", c == 12, "cropland, tree or shrub", c == 20, "cropland, irrigated",
                           c >= 51 & c <= 92, "forest", c >= 120 & c <= 122, "shrubland", c == 130, "grassland",
                           c >= 181 & c <= 187, "wetland", c %in% c(140, 150, 152, 153, 200, 201, 202), "sparse or bare",
                           c == 190, "built-up", c == 210, "water", default = "other")
g00l <- c(`0` = "other", `1` = "cropland, herbaceous", `2` = "cropland, tree or shrub", `3` = "cropland, irrigated", `4` = "forest",
          `5` = "shrubland", `6` = "grassland", `7` = "wetland", `8` = "sparse or bare", `9` = "built-up or water")
tcl <- c(`0` = "<10%", `1` = "10-29%", `2` = "30-49%", `3` = ">=50%")
opl <- c(`0` = "no oil palm", `1` = "industrial oil palm", `2` = "smallholder oil palm")
px <- merge(px, u[, .(deal_id, role, G)], by = "deal_id")
px[, period := fcase(role == "treated" & ly >= G - 1, "operating, from year -1",
                     role == "treated" & ly <= G - 3, "operating, before base year",
                     role %in% c("never", "late") & ly >= 2004 & ly <= 2020, "comparison, 2004-2020", default = NA_character_)]
px <- px[!is.na(period)]
tab <- function(v, lab) px[, .(n = sum(n)), by = .(period, cat = lab[as.character(get(v))])][, share := n / sum(n), by = period][, dim := v]
tr <- rbind(tab("g00", g00l), tab("tcb", tcl), tab("op", opl),
            px[, .(n = sum(n)), by = .(period, cat = grp22(c22))][, share := n / sum(n), by = period][, dim := "class2022"])
tr[, ha := n * 0.09]
tr <- dcast(tr, dim + cat ~ period, value.var = "share", fill = 0)
fwrite(tr, file.path(D_CHK, "landcover_transitions.csv")); print(tr)

# carbon density of pixels lost after operation began (loss years >= 2011 only: the biomass map describes 2010)
r <- fread(file.path(D_RAW, "loss_canopy_biomass.csv"))[zone == "in" & deal_id %in% u$deal_id]
den <- rbindlist(lapply(2001:2022, function(y) data.table(deal_id = r$deal_id, ha = r$zone_ha, year = y,
                                                          bio = r[[paste0("bio_", y)]], lm = r[[paste0("lm_", y)]])))
den <- merge(den, u[, .(deal_id, role, G)], by = "deal_id")
den[, period := fcase(role == "treated" & year >= G - 1, "operating, from year -1",
                      role %in% c("never", "late") & year >= 2004, "comparison, 2004-2022", default = NA_character_)]
out <- den[!is.na(period) & year >= 2011, .(lost_ha = sum(lm * ha), density_MgC_ha = sum(bio * ha) / sum(lm * ha),
                                             deals = uniqueN(deal_id[lm > 0])), by = period]
fwrite(out, file.path(D_CHK, "landcover_density.csv")); print(out)
