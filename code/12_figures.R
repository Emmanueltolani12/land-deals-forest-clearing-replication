# 12_figures.R -- figures of the paper (300 dpi PNG and PDF)
#   fig1_map.png              analysis deals by operation year; comparison deals (Figure 1)
#   fig2_event_study.png      DML event studies inside the footprint, eight outcomes (Figure 2)
#   fig3_rings.png            mean effect in years 0-5 inside the footprint and in the 0.5-2 and 2-5 km rings (Figure 3)
#   fig4_robustness.png       mean effect in years 0-5 across specifications and estimators (Figure 4)
#   figA1_common_support.png  cross-fitted propensity scores (Figure A1)
# Inputs: output/estimates/*.csv, output/fits/ps/in_main.rds, data/deals.rds
source(file.path(Sys.getenv("LSLA_DML_ROOT", "."), "code", "00_setup.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggspatial) })

LAB <- c(loss_cum = "Tree-cover loss since 2001 (% of area)", forest = "Forest share (%)", crop = "Cropland share (%)",
         ndvimax = "Peak NDVI", ndvi = "Mean NDVI", npp = "Net primary production (g C/m\u00b2)",
         burn = "Burned share (%)", imp = "Impervious share (%)", ntl = "Night lights (DMSP DN)",
         rain = "Rainfall, placebo (mm)")
ORDER <- c("loss_cum", "forest", "crop", "ndvimax", "burn", "imp", "ntl", "rain")
NAVY <- "#1F4E79"; TEAL <- "#1B6F66"; PURPLE <- "#4B3F8C"; GREY <- "#7F8C99"
card <- theme_minimal(base_size = 9, base_family = "sans") +
  theme(panel.background = element_rect(fill = "#F5F7FA", colour = NA),
        panel.border = element_rect(fill = NA, colour = "#AEB8C2", linewidth = 0.45),
        panel.grid.major = element_line(colour = "white", linewidth = 0.4), panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "#E2E9F1", colour = "#AEB8C2", linewidth = 0.45),
        strip.text = element_text(face = "bold", hjust = 0, size = 8),
        panel.spacing = unit(0.85, "lines"), legend.position = "bottom")
save2 <- function(p, f, w, h) {
  ggsave(file.path(D_FIG, paste0(f, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(D_FIG, paste0(f, ".pdf")), p, width = w, height = h, bg = "white", device = cairo_pdf)   # fonts embedded
}
rd <- function(z, o, s = "main") { f <- file.path(D_EST, sprintf("%s_%s_%s.csv", z, o, s)); if (file.exists(f)) fread(f) }

# ---- Figure 2: event studies inside the footprint --------------------------------------------
es <- rbindlist(lapply(ORDER, function(o) rd("in", o)), fill = TRUE)[!is.na(e)]
es <- rbind(es, unique(es[, .(outcome)])[, `:=`(e = -2L, est = 0, se = 0, lo = 0, hi = 0, lo_unif = 0, hi_unif = 0)], fill = TRUE)
# panel letters (a, b, ...) in the strips
lettered <- function(keys) setNames(paste0(letters[seq_along(keys)], "    ", LAB[keys]), keys)
LL <- lettered(ORDER)
es[, panel := factor(LL[outcome], levels = LL)]
p2 <- ggplot(es, aes(e, est)) +
  geom_ribbon(aes(ymin = lo_unif, ymax = hi_unif), fill = NAVY, alpha = 0.12) +
  geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.35) +
  geom_vline(xintercept = -0.5, colour = "grey55", linewidth = 0.3, linetype = "dashed") +
  geom_linerange(aes(ymin = lo, ymax = hi), colour = NAVY, linewidth = 0.45) +
  geom_point(aes(shape = e == -2), colour = NAVY, fill = "white", size = 1.5) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
  scale_x_continuous(breaks = seq(-6, 8, 2)) +
  facet_wrap(~panel, ncol = 4, scales = "free_y", labeller = label_wrap_gen(width = 26)) +
  labs(x = "Years since the deal started operating", y = "Effect relative to two years before operation") + card
save2(p2, "fig2_event_study", 7.2, 4.4)

# ---- Figure 3: footprint and rings -----------------------------------------------------------
ZL <- c(`in` = "Inside the footprint", r02 = "Ring 0.5\u20132 km", r25 = "Ring 2\u20135 km")
rg <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(names(ZL), function(z) rd(z, o)), fill = TRUE)), fill = TRUE)[term == "post"]
rg[, `:=`(panel = factor(LL[outcome], levels = LL), zl = factor(ZL[zone], levels = rev(ZL)))]
p3 <- ggplot(rg, aes(est, zl)) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = zone == "in"), height = 0, linewidth = 0.5) +
  geom_point(aes(colour = zone == "in"), size = 1.8) +
  scale_colour_manual(values = c(`TRUE` = NAVY, `FALSE` = TEAL), guide = "none") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  facet_wrap(~panel, ncol = 4, scales = "free_x", labeller = label_wrap_gen(width = 26)) +
  labs(x = "Mean effect in years 0\u20135 after operation (95% confidence interval)", y = NULL) + card
save2(p3, "fig3_rings", 7.2, 3.6)

# ---- Figure 4: robustness ----------------------------------------------------------------------
SL <- c(main = "DML, main", delta0 = "DML, no anticipation year", all_timing = "DML, with imputed years",
        polygons = "DML, outlines only", no_overlap = "DML, no overlapping deals",
        dr = "CS, doubly robust (linear)", none = "CS, no covariates")
KEY <- c("loss_cum", "forest", "crop", "ndvimax", "ntl")
rb <- rbindlist(lapply(KEY, function(o) rbindlist(lapply(c("main", "delta0", "all_timing", "polygons", "no_overlap"),
                                                          function(s) rd("in", o, s)), fill = TRUE)), fill = TRUE)[term == "post"]
rb[, model := spec]
bn <- rbindlist(lapply(KEY, function(o) { f <- file.path(D_EST, sprintf("bench_in_%s.csv", o)); if (file.exists(f)) fread(f) }), fill = TRUE)[term == "post"]
bn[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se)]
rb <- rbind(rb[, .(outcome, model, est, lo, hi)], bn[, .(outcome, model, est, lo, hi)])
LK <- lettered(KEY)
rb[, `:=`(panel = factor(LK[outcome], levels = LK), ml = factor(SL[model], levels = rev(SL)))]
p4 <- ggplot(rb, aes(est, ml)) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = grepl("^CS", ml)), height = 0, linewidth = 0.5) +
  geom_point(aes(colour = grepl("^CS", ml)), size = 1.8) +
  scale_colour_manual(values = c(`FALSE` = NAVY, `TRUE` = PURPLE), guide = "none") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  facet_wrap(~panel, ncol = 5, scales = "free_x", labeller = label_wrap_gen(width = 17)) +
  labs(x = "Mean effect in years 0\u20135 after operation, inside the footprint (95% confidence interval)", y = NULL) + card +
  theme(panel.spacing.x = unit(1.6, "lines"), plot.margin = margin(5, 12, 5, 5))
save2(p4, "fig4_robustness", 8.0, 3.3)

# ---- Figure 1: map -----------------------------------------------------------------------------
dd <- readRDS(file.path(D_DER, "deals.rds"))
dd <- dd[role %in% c("never", "late") | (role == "treated" & t_src %in% "observed")]
pts <- st_transform(st_as_sf(dd, coords = c("lon", "lat"), crs = 4326), AEA)
pts$grp <- ifelse(pts$role == "treated", "treated", "Comparison: never operating or operating after 2020")
af <- rnaturalearth::ne_countries(scale = 50, continent = "Africa", returnclass = "sf")
af <- st_transform(st_make_valid(af[, c("name", "iso_a3")]), AEA)
win <- st_bbox(st_transform(st_as_sfc(st_bbox(c(xmin = -18, xmax = 52, ymin = -35.5, ymax = 21), crs = 4326)), AEA))
pad <- 1.2e5
fx <- c(win[["xmin"]] - pad, win[["xmax"]] + pad); fy <- c(win[["ymin"]] - pad, win[["ymax"]] + pad)
strip <- 0.09 * diff(fy)
frame <- st_as_sfc(st_bbox(c(xmin = fx[1], xmax = fx[2], ymin = fy[1], ymax = fy[2]), crs = st_crs(AEA)))
afc <- suppressWarnings(st_intersection(af, frame))
# Country names: one font size, inside the border and as close to its centre as they fit. Order of preference:
# horizontal on one line, horizontal on two lines, vertical, slanted. Countries too small for their name in any
# direction, or filled with deal markers, are named only if they hold three deals or more; that name runs over the border.
LAB_MM <- 2.1                                   # font size of all names (mm)
U_MM <- diff(fx) / 134.6                       # map units per printed mm (the map panel is 134.6 mm wide)
text_mm <- function(s) { pdf(NULL); on.exit(dev.off())
  max(vapply(strsplit(s, "\n")[[1]], function(l) grid::convertWidth(grid::grobWidth(grid::textGrob(l,
    gp = grid::gpar(fontsize = LAB_MM * .pt, fontface = "italic", fontfamily = "sans"))), "mm", valueOnly = TRUE), 0)) }
two_lines <- c("C\u00f4te d'Ivoire" = "C\u00f4te\nd'Ivoire", "Sierra Leone" = "Sierra\nLeone", "South Africa" = "South\nAfrica",
               "Burkina Faso" = "Burkina\nFaso", "Central African Rep." = "Central\nAfrican Rep.", "S. Sudan" = "South\nSudan",
               "Dem. Rep. Congo" = "Dem. Rep.\nCongo", "Guinea-Bissau" = "Guinea-\nBissau", "Eq. Guinea" = "Eq.\nGuinea")
box_at <- function(x, y, w, h, a) {             # rectangle of width w and height h around (x, y), turned by a degrees
  r <- a * pi / 180; cx <- c(-w, w, w, -w, -w) / 2; cy <- c(-h, -h, h, h, -h) / 2
  st_polygon(list(cbind(x + cx * cos(r) - cy * sin(r), y + cx * sin(r) + cy * cos(r)))) }
place_name <- function(poly, name, pxy, deals, land, taken) {
  ctr <- st_coordinates(suppressWarnings(st_centroid(poly)))[1, ]; size <- sqrt(as.numeric(st_area(poly)))
  full <- switch(name, "S. Sudan" = "South Sudan", "eSwatini" = "Eswatini", name)
  forms <- c(full, if (name %in% names(two_lines)) two_lines[[name]])
  g <- st_coordinates(st_make_grid(poly, cellsize = max(size / 28, 0.25 * U_MM), what = "centers")); g <- rbind(ctr, g)
  g <- g[lengths(st_intersects(st_as_sf(as.data.frame(g), coords = 1:2, crs = st_crs(poly)), poly)) > 0, , drop = FALSE]
  fit <- function(f, angles, share) {           # positions and angles at which the text box lies inside the border
    n <- length(strsplit(f, "\n")[[1]]); w <- text_mm(f) * U_MM
    h <- ((if (grepl("[gjpqy]", f)) 1.0 else 0.76) + 0.9 * (n - 1)) * LAB_MM * U_MM
    cand <- CJ(i = seq_len(nrow(g)), a = angles)
    bx <- st_sfc(Map(function(i, a) box_at(g[i, 1], g[i, 2], w, h, a), cand$i, cand$a), crs = st_crs(poly))
    if (share == 1) ok <- lengths(st_covered_by(bx, poly)) > 0 else {
      x <- suppressWarnings(st_intersection(st_sf(k = seq_along(bx), geometry = bx), poly)); v <- numeric(length(bx))
      v[x$k] <- as.numeric(st_area(x)) / (w * h); ok <- v >= share }
    if (!any(ok)) return(NULL)
    cand <- cand[ok]; bx <- bx[ok]
    cand[, `:=`(text = f, X = g[i, 1], Y = g[i, 2])][, off := sqrt((X - ctr[1])^2 + (Y - ctr[2])^2) / size]
    cand[, markers := lengths(st_intersects(st_buffer(bx, 0.25 * U_MM), pxy))]   # under the letters
    x <- suppressWarnings(st_intersection(st_sf(k = seq_along(bx), geometry = bx), disc)); cand[, covered := 0]
    if (nrow(x)) cand[x$k, covered := as.numeric(st_area(x)) / (w * h)]                  # share of the name on markers
    cand[, cost := off + 1.5 * covered + fifelse(a == 0, 0, 0.08 + 0.002 * abs(a - 90)) +
           5 * (lengths(st_intersects(bx, taken)) > 0)][] }
  disc <- st_union(st_buffer(pxy[lengths(st_intersects(pxy, st_buffer(poly, 3 * U_MM))) > 0], 0.62 * U_MM))
  near <- function(A, lim) if (NROW(A)) A[off <= lim] else data.table()   # not too far from the centre
  best <- NULL; turn <- c(seq(20, 85, 5), seq(95, 105, 5), seq(-70, -20, 5))
  for (share in c(1, 0.97)) if (is.null(best)) { # letters leave the corners of their box empty, hence 0.97, 0.94 and 0.90
    H <- near(rbindlist(lapply(forms, fit, angles = 0, share = share)), 0.30)
    if (nrow(H)) { if (any(H$text == full)) H <- H[text == full]; best <- H[which.min(cost)] } }
  if (is.null(best)) { V <- near(fit(full, 90, if (size^2 < 1.5e11) 0.94 else 1), 0.25)   # narrow countries (under 150,000 km2)
    if (nrow(V)) best <- V[which.min(cost)] }
  for (share in c(1, 0.90)) if (is.null(best)) {
    A <- rbindlist(lapply(forms, fit, angles = c(90, turn), share = share)); if (nrow(A)) best <- A[which.min(cost)] }
  if (!is.null(best) && best$markers > 5 && as.numeric(st_area(poly)) < 1e11) best <- NULL   # a small country full of markers
  if (!is.null(best)) return(best[, .(name, text, X, Y, angle = a, inside = TRUE, off, markers, deals)])
  # too small in every direction: horizontal, touching the country, moved from its centre only as far as its markers require
  w <- text_mm(full) * U_MM; h <- 0.76 * LAB_MM * U_MM
  cand <- CJ(dx = seq(-1, 1, 0.05) * w, dy = seq(-1.4, 1.4, 0.2) * h)
  bx <- st_sfc(Map(function(dx, dy) box_at(ctr[1] + dx, ctr[2] + dy, w, h, 0), cand$dx, cand$dy), crs = st_crs(poly))
  cand[, markers := lengths(st_intersects(st_buffer(bx, 0.5 * U_MM), pxy))][, d := sqrt(dx^2 + dy^2) / U_MM]
  cand[, over := lengths(st_intersects(bx, taken))]; cand[, abroad := lengths(st_intersects(bx, land)) > 1]
  cand <- cand[lengths(st_intersects(bx, poly)) > 0][order(d + 3 * markers + 5 * over + 8 * abroad)][1]
  data.table(name, text = full, X = ctr[1] + cand$dx, Y = ctr[2] + cand$dy, angle = 0, inside = FALSE, off = cand$d, markers = cand$markers, deals)
}
parts <- suppressWarnings(st_cast(st_cast(afc, "MULTIPOLYGON"), "POLYGON")); parts$a <- as.numeric(st_area(parts))
seen <- tapply(parts$a, parts$name, sum); parts <- parts[order(-parts$a), ]; parts <- parts[!duplicated(parts$name), ]
parts <- parts[seen[parts$name] > 0.5 * as.numeric(st_area(af))[match(parts$name, af$name)] & parts$name != "Somaliland", ]   # mostly on the map
nd <- dd[, .N, by = iso3]; parts$deals <- fcoalesce(nd$N[match(parts$iso_a3, nd$iso3)], 0L)
lab <- NULL; taken <- st_sfc(crs = st_crs(parts))
for (k in order(parts$a < 1e11, parts$a)) {    # from narrow to large countries, then the smallest: names keep clear of those placed before
  l <- place_name(st_geometry(parts)[k], parts$name[k], st_geometry(pts), parts$deals[k], st_geometry(afc), taken)
  lab <- rbind(lab, l); n <- length(strsplit(l$text, "\n")[[1]])
  if (l$inside) taken <- c(taken, st_sfc(box_at(l$X, l$Y, text_mm(l$text) * U_MM, (0.76 + 0.9 * (n - 1)) * LAB_MM * U_MM, l$angle), crs = st_crs(parts))) }
stopifnot(sum(lengths(st_intersects(taken))) == length(taken))     # no name on another
lab <- lab[inside == TRUE | deals >= 3]
over <- lab[inside == FALSE]
p1 <- ggplot() +
  geom_sf(data = frame, fill = "#EEF3F8", colour = NA) +
  geom_sf(data = afc, fill = "white", colour = "#8A96A3", linewidth = 0.25) +
  geom_sf(data = pts[pts$role != "treated", ], aes(shape = grp), size = 1.15, fill = "white", colour = "grey25", stroke = 0.4) +
  geom_sf(data = pts[pts$role == "treated", ], aes(fill = G), shape = 21, size = 1.4, colour = "grey15", stroke = 0.22) +
  geom_text(data = lab, aes(X, Y, label = text, angle = angle), colour = "#3F4B57", fontface = "italic", size = LAB_MM, lineheight = 0.9) +
  geom_sf(data = frame, fill = NA, colour = "grey30", linewidth = 0.4) +
  scale_shape_manual(values = 24, name = NULL) +
  scale_fill_viridis_c(name = "Started operating", option = "viridis", breaks = c(2004, 2008, 2012, 2016, 2020)) +
  annotation_scale(location = "bl", width_hint = 0.22, style = "ticks", text_cex = 0.6, pad_y = unit(0.15, "cm")) +
  annotation_north_arrow(location = "br", which_north = "grid", height = unit(0.85, "cm"), width = unit(0.65, "cm"),
                         pad_y = unit(0.1, "cm"), pad_x = unit(0.2, "cm"), style = north_arrow_fancy_orienteering(text_size = 6)) +
  coord_sf(xlim = fx, ylim = c(fy[1] - strip, fy[2]), expand = FALSE, crs = st_crs(AEA), datum = NA) +
  guides(fill = guide_colourbar(order = 1, title.position = "top"), shape = guide_legend(order = 2)) +
  theme_void(base_size = 9) +
  theme(legend.position = "bottom", legend.box = "horizontal", legend.key.width = unit(1.1, "cm"),
        legend.key.height = unit(0.25, "cm"), legend.title = element_text(size = 8), legend.text = element_text(size = 7))
save2(p1, "fig1_map", 6.2, 5.6)
msg("map names:", nrow(lab), "| over the border:", paste(over$name, collapse = ", "), "| turned:", paste0(lab[angle != 0]$name, " ", lab[angle != 0]$angle, collapse = ", "))
msg("figures written")

# ---- Figure A1: common support (cross-fitted propensity scores, inside the footprint, main) -----
ps <- readRDS(file.path(D_FIT, "ps", "in_main.rds"))$cache
ps <- rbindlist(lapply(names(ps), function(k) if (!is.null(ps[[k]])) ps[[k]][, .(D, p_raw, key = k)]))
ps[, grp := factor(ifelse(D == 1, "Cohort starting operation", "Comparison deals"),
                   levels = c("Cohort starting operation", "Comparison deals"))]
p5 <- ggplot(ps, aes(p_raw, after_stat(density), fill = grp)) +
  geom_histogram(binwidth = 0.025, boundary = 0, position = "identity", alpha = 0.55, colour = NA) +
  geom_vline(xintercept = c(0.01, 0.99), colour = "grey40", linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = c(NAVY, TEAL), name = NULL) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  labs(x = "Cross-fitted propensity score (all cohort and comparison-set pairs)", y = "Density") + card
save2(p5, "figA1_common_support", 5.2, 3.0)
msg("overlap figure written")
