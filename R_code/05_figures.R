# =============================================================================
# 05_figures.R  --  Fig 1 (participant flow), Fig 2 (provincial prevalence map),
#                   Fig 3 (LISA cluster maps)
#
# Boundary data: geoBoundaries gbOpen, Zambia (Runfola et al. 2020), released under CC BY 4.0
#   ADM1 provinces  : Zambia Data Hub               (geoBoundaries-ZMB-ADM1)
#   ADM2 districts  : GRID3 / Office of the Surveyor General (geoBoundaries-ZMB-ADM2)
# Files are read from R_code/geodata/ (see README for the download URL).
# =============================================================================
source("R_code/00_config.R")
FIG_DIR <- file.path(OUT_DIR, "figures"); dir.create(FIG_DIR, showWarnings = FALSE)

res  <- fromJSON(RESULTS_FILE, simplifyVector = FALSE)
prov <- read.csv(file.path(OUT_DIR, "province_prevalence.csv"))
adm1 <- st_read(file.path(GEO_DIR, "geoBoundaries-ZMB-ADM1-simplified.geojson"), quiet = TRUE)
adm2 <- st_read(file.path(GEO_DIR, "geoBoundaries-ZMB-ADM2-simplified.geojson"), quiet = TRUE)

save_fig <- function(p, name, w, h) {
  # PLOS ONE: TIFF, 300-600 dpi, <= 6.83 in wide.  PNG copy is used for the Word file.
  ggsave(file.path(FIG_DIR, paste0(name, ".tif")), p, width = w, height = h, dpi = 300,
         device = "tiff", compression = "lzw", bg = "white")
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}
base_theme <- theme_minimal(base_size = 9) +
  theme(panel.grid.major = element_line(colour = "grey88", linewidth = 0.2),
        panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
        axis.title = element_blank(), plot.title = element_text(face = "bold", size = 10))

# 8-point (star) compass rose: four long cardinal points, four shorter
# intercardinal points, letters N, E, S, W. Returns a grid grob usable as
# the `style` argument of ggspatial::annotation_north_arrow().
north_arrow_star_rose <- function(text_size = 7, line_col = "grey15", fill = c("grey15", "white")) {
  r_card <- 0.36; r_int <- 0.21; w_card <- 0.075; w_int <- 0.06; r_lab <- 0.455
  pt <- function(r, a) c(0.5 + r * sin(a * pi / 180), 0.5 + r * cos(a * pi / 180))
  halves <- function(angles, r, w) {
    out <- list()
    for (a in angles) {
      tip <- pt(r, a); left <- pt(w, a - 45); right <- pt(w, a + 45)
      out[[length(out) + 1]] <- grid::polygonGrob(c(0.5, tip[1], left[1]), c(0.5, tip[2], left[2]),
                                                  gp = grid::gpar(fill = fill[1], col = line_col, lwd = 0.5))
      out[[length(out) + 1]] <- grid::polygonGrob(c(0.5, tip[1], right[1]), c(0.5, tip[2], right[2]),
                                                  gp = grid::gpar(fill = fill[2], col = line_col, lwd = 0.5))
    }
    out
  }
  labs <- lapply(list(c("N", 0), c("E", 90), c("S", 180), c("W", 270)), function(l) {
    p <- pt(r_lab, as.numeric(l[2]))
    grid::textGrob(l[1], x = p[1], y = p[2], gp = grid::gpar(fontsize = text_size, fontface = "bold", col = line_col))
  })
  grid::gTree(children = do.call(grid::gList, c(halves(c(45, 135, 225, 315), r_int, w_int),
                                               halves(c(0, 90, 180, 270), r_card, w_card),
                                               list(grid::circleGrob(0.5, 0.5, r = 0.012, gp = grid::gpar(fill = line_col, col = line_col))),
                                               labs)))
}

# ---------------------------------------------------------------- Fig 1: flow chart
fl <- res$flow
ex <- fl$D_sequential_exclusions
ex <- ex[unlist(ex) > 0]
pretty_lab <- c("pregnant (BMI and waist not valid)" = "pregnant (BMI/waist not valid)",
                "missing: edu_f" = "education", "missing: marital_f" = "marital status",
                "missing: occ_f" = "occupation", "missing: oil_f" = "cooking oil", "missing: salt_f" = "salt use",
                "missing: chol_f" = "cholesterol", "missing: bmi_f" = "BMI", "missing: dm_f" = "HbA1c",
                "missing: waist" = "waist circumference")
ex_txt <- paste(sapply(names(ex), function(n) sprintf("%s: %s", pretty_lab[[n]], unlist(ex[[n]]))), collapse = "\n")
n <- function(x) formatC(x, format = "d", big.mark = ",")
box <- function(x, y, w, h, txt, fill = "white", size = 2.9)
  list(annotate("rect", xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2,
                fill = fill, colour = "grey25", linewidth = 0.4),
       annotate("text", x = x, y = y, label = txt, size = size, lineheight = 0.95))
arr <- function(x, y, xend, yend)
  annotate("segment", x = x, y = y, xend = xend, yend = yend,
           arrow = arrow(length = unit(0.12, "inches"), type = "closed"), linewidth = 0.4, colour = "grey25")
segment_only <- function(x, y, xend, yend)
  annotate("segment", x = x, y = y, xend = xend, yend = yend, linewidth = 0.4, colour = "grey25")
p1 <- ggplot() + xlim(0, 100) + ylim(0, 100) + theme_void() +
  box(30, 92, 46, 10, sprintf("Records in the 2017 Zambia STEPS dataset\nN = %s", n(fl$A_records)), "grey93") +
  arr(30, 87, 30, 77.5) +
  segment_only(30, 82.5, 54.5, 82.5) +
  arr(54.5, 82.5, 55, 82.5) +
  box(77, 82.5, 44, 17, sprintf("Excluded: no classifiable blood pressure status\nn = %s\n(Step 2 not completed: %s;\nincomplete or invalid readings, not treated: %s)",
                                n(fl$B_no_valid_bp), n(fl$B_missing_bp_not_treated_breakdown$step2_not_done),
                                n(fl$B_missing_bp_not_treated_breakdown$incomplete_or_invalid_readings))) +
  box(30, 72, 46, 11, sprintf("Descriptive analysis (Table 1)\nn = %s\n%s with hypertension", n(fl$B_descriptive),
                              n(res$n_hypertensive_unweighted)), "#dbe9f6") +
  segment_only(30, 66.5, 30, 63) + segment_only(20, 63, 68, 63) +
  arr(20, 63, 20, 56.5) + arr(68, 63, 68, 58.5) +
  box(20, 50, 34, 12, sprintf("Excluded from spatial analysis:\nmissing or invalid GPS\ncoordinates, n = %s", n(fl$C_missing_gps))) +
  arr(20, 44, 20, 24.5) +
  box(20, 18, 34, 12, sprintf("Spatial analysis\n(Moran's I, LISA; Figs 2-3)\nn = %s", n(fl$C_spatial)), "#dbe9f6") +
  box(68, 44, 56, 28, sprintf("Excluded from multilevel analysis:\nn = %s (sequential exclusions)\n%s",
                              n(fl$B_descriptive - fl$D_multilevel), ex_txt), size = 2.5) +
  arr(68, 30, 68, 24.5) +
  box(68, 18, 56, 12, sprintf("Multilevel analysis (Table 2)\nn = %s participants in %s PSUs",
                              n(fl$D_multilevel), res$n_psu_multilevel), "#dbe9f6")
save_fig(p1, "Fig1", 6.8, 6.0)

# ---------------------------------------------------------------- Fig 2: provincial prevalence
m <- adm1 %>% left_join(prov, by = c("shapeName" = "level"))
cent <- st_point_on_surface(m)
cc <- cbind(st_drop_geometry(m), st_coordinates(cent))
cc$lab <- sprintf("%s\n%.1f%%", cc$shapeName, cc$est)
p2 <- ggplot(m) +
  geom_sf(aes(fill = est), colour = "white", linewidth = 0.5) +
  geom_text(data = cc, aes(X, Y, label = lab, colour = est > 21), size = 2.5, lineheight = 0.9) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "black"), guide = "none") +
  scale_fill_viridis_c(option = "plasma", direction = -1, name = "Weighted\nprevalence (%)",
                       limits = c(10, 28), breaks = c(10, 15, 20, 25)) +
  annotation_scale(location = "bl", width_hint = 0.25, text_cex = 0.7) +
  annotation_north_arrow(location = "tr", which_north = "true", height = unit(1.6, "cm"), width = unit(1.6, "cm"),
                         style = north_arrow_star_rose(text_size = 7)) +
  labs(title = "Hypertension prevalence by province, Zambia (2017 STEPS)") + base_theme +
  theme(legend.position = "right")
save_fig(p2, "Fig2", 6.8, 5.4)

# ---------------------------------------------------------------- Fig 3: LISA maps
pts <- readRDS(file.path(OUT_DIR, "spatial_points.rds"))
psu <- readRDS(file.path(OUT_DIR, "psu_prevalence.rds"))
cols <- c("High-High (hot spot)" = "#b2182b", "High-Low" = "#ef8a62", "Low-High" = "#67a9cf",
          "Low-Low (cold spot)" = "#2166ac", "Not significant" = "grey70")
lisa_map <- function(df, title, size_sig, size_ns) {
  df <- df[order(df$lisa != "Not significant"), ]
  ggplot() +
    geom_sf(data = adm2, fill = NA, colour = "grey85", linewidth = 0.15) +
    geom_sf(data = adm1, fill = NA, colour = "grey30", linewidth = 0.35) +
    geom_point(data = df, aes(lon, lat, colour = lisa, size = lisa != "Not significant"), alpha = 0.85) +
    scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
    scale_size_manual(values = c("TRUE" = size_sig, "FALSE" = size_ns), guide = "none") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.5))) +
    coord_sf(xlim = c(21.9, 33.8), ylim = c(-18.2, -8.0), expand = FALSE) +
    annotation_scale(location = "bl", width_hint = 0.25, text_cex = 0.6) +
    labs(title = title) + base_theme + theme(legend.position = "bottom", legend.title = element_text(size = 8),
                                             legend.text = element_text(size = 7))
}
pa <- lisa_map(as.data.frame(pts), "A. Respondent level (k = 8)", 1.3, 0.35) + theme(legend.position = "none")
pb <- lisa_map(as.data.frame(psu), "B. Cluster (PSU) level (k = 5)", 2.2, 1.0)
p3 <- (pa | pb) + plot_layout(guides = "collect") +
  plot_annotation(theme = theme(legend.position = "bottom"))
save_fig(p3, "Fig3", 6.8, 4.9)
cat("Figures written to", FIG_DIR, "\n")
