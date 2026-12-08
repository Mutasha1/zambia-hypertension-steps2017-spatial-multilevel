# =============================================================================
# 04_spatial.R  --  provincial prevalence, global Moran's I, LISA
# =============================================================================
source("R_code/00_config.R")
d <- readRDS(file.path(OUT_DIR, "analysis_data.rds"))

ds <- d %>% filter(in_spatial)          # classifiable BP + valid GPS coordinates
cat("Spatial sample:", nrow(ds), "of", sum(d$in_desc), "participants in the descriptive sample\n")
store_result("n_spatial", nrow(ds))

# ---- 1. Point layer; duplicated coordinates are separated by a ~10 m jitter ----------
dup <- duplicated(ds[, c("lon", "lat")]) | duplicated(ds[, c("lon", "lat")], fromLast = TRUE)
store_result("n_duplicate_coordinates", sum(dup))
set.seed(SEED)
ds$lon_j <- ds$lon; ds$lat_j <- ds$lat
ds$lon_j[dup] <- ds$lon[dup] + runif(sum(dup), -1e-4, 1e-4)
ds$lat_j[dup] <- ds$lat[dup] + runif(sum(dup), -1e-4, 1e-4)
pts <- st_as_sf(ds, coords = c("lon_j", "lat_j"), crs = 4326, remove = FALSE)

# ---- 2. Global Moran's I (individual level, k-nearest neighbours, great-circle) -------------
K <- 8
xy  <- as.matrix(ds[, c("lon_j", "lat_j")])
nb  <- knn2nb(knearneigh(xy, k = K, longlat = TRUE))
lw  <- nb2listw(nb, style = "W")
mt  <- moran.test(ds$htn, lw, randomisation = FALSE)      # normal approximation
ncomp <- n.comp.nb(nb)$nc
cat(sprintf("Individual-level Moran's I (k = %d): I = %.4f, E[I] = %.5f, z = %.2f, p = %s; %d disconnected components\n",
            K, mt$estimate[1], mt$estimate[2], mt$statistic, format.pval(mt$p.value), ncomp))
store_result("moran_individual", list(k = K, I = unname(mt$estimate[1]), expected = unname(mt$estimate[2]),
                                      var = unname(mt$estimate[3]), z = unname(mt$statistic),
                                      p = mt$p.value, n = nrow(ds), components = ncomp))

# ---- 3. Sensitivity: PSU-level Moran's I on weighted PSU prevalence ---------------------------
# Neighbouring respondents in the individual-level test are mostly members of the same PSU, so
# the individual-level statistic mainly reflects within-PSU similarity.  A PSU-level analysis
# (one point per cluster) addresses between-place autocorrelation more directly.
des <- svydesign(ids = ~psu, strata = ~stratum, weights = ~wstep2, nest = TRUE, data = ds)
psu_prev <- ds %>% group_by(psu) %>%
  summarise(n = n(), lon = mean(lon), lat = mean(lat),
            prev = weighted.mean(htn, wstep2), .groups = "drop") %>% filter(n >= 5)
psu_res <- list()
for (kk in c(5, 10)) {
  nbp <- knn2nb(knearneigh(as.matrix(psu_prev[, c("lon", "lat")]), k = kk, longlat = TRUE))
  mp <- moran.test(psu_prev$prev, nb2listw(nbp, style = "W"), randomisation = FALSE)
  psu_res[[paste0("k", kk)]] <- list(k = kk, I = unname(mp$estimate[1]), z = unname(mp$statistic),
                                     p = mp$p.value, n_psu = nrow(psu_prev))
  cat(sprintf("PSU-level Moran's I (k = %d, %d PSUs with >=5 respondents): I = %.4f, z = %.2f, p = %s\n",
              kk, nrow(psu_prev), mp$estimate[1], mp$statistic, format.pval(mp$p.value)))
}
store_result("moran_psu", psu_res)

# ---- 4. Local indicators of spatial association (LISA) ---------------------------------------
li <- localmoran(ds$htn, lw)
x  <- ds$htn - mean(ds$htn)
lagx <- lag.listw(lw, x)
pv <- li[, "Pr(z != E(Ii))"]
ds$lisa <- factor(case_when(pv >= 0.05              ~ "Not significant",
                            x > 0 & lagx > 0        ~ "High-High (hot spot)",
                            x < 0 & lagx < 0        ~ "Low-Low (cold spot)",
                            x > 0 & lagx < 0        ~ "High-Low",
                            x < 0 & lagx > 0        ~ "Low-High",
                            TRUE                    ~ "Not significant"),
                  levels = c("High-High (hot spot)", "High-Low", "Low-High", "Low-Low (cold spot)", "Not significant"))
print(table(ds$lisa))
store_result("lisa_counts", as.list(table(ds$lisa)))
# provinces containing the hot / cold spots
print(table(ds$prov_f, ds$lisa))
# PSU-level LISA (k = 5): more interpretable than individual-level LISA for a binary outcome
nbp5 <- knn2nb(knearneigh(as.matrix(psu_prev[, c("lon", "lat")]), k = 5, longlat = TRUE))
lwp5 <- nb2listw(nbp5, style = "W")
lip  <- localmoran(psu_prev$prev, lwp5)
xp <- psu_prev$prev - mean(psu_prev$prev); lagp <- lag.listw(lwp5, xp)
pvp <- lip[, "Pr(z != E(Ii))"]
psu_prev$lisa <- factor(case_when(pvp >= 0.05 ~ "Not significant",
                                  xp > 0 & lagp > 0 ~ "High-High (hot spot)",
                                  xp < 0 & lagp < 0 ~ "Low-Low (cold spot)",
                                  xp > 0 & lagp < 0 ~ "High-Low",
                                  xp < 0 & lagp > 0 ~ "Low-High", TRUE ~ "Not significant"),
                        levels = levels(ds$lisa))
print(table(psu_prev$lisa))
store_result("lisa_psu_counts", as.list(table(psu_prev$lisa)))
saveRDS(ds[, c("row_id", "psu", "lon", "lat", "lon_j", "lat_j", "htn", "prov_f", "lisa")],
        file.path(OUT_DIR, "spatial_points.rds"))
saveRDS(psu_prev, file.path(OUT_DIR, "psu_prevalence.rds"))

# ---- 5. Spatial sample reconciliation ---------------------------------------------------------
excl <- d %>% filter(in_desc, !in_spatial)
store_result("spatial_exclusions", list(n_excluded = nrow(excl),
                                        reason = "missing or invalid GPS coordinates",
                                        missing_lat_lon = sum(is.na(excl$lat) | is.na(excl$lon))))

# ---- 6. Location of PSU-level hot / cold spots -------------------------------------------------
psu_prov <- ds %>% group_by(psu) %>% summarise(province = as.character(first(prov_f)), .groups = "drop")
tab <- table(province = psu_prov$province[match(psu_prev$psu, psu_prov$psu)], lisa = psu_prev$lisa)
print(tab)
store_result("lisa_psu_by_province", lapply(split(as.data.frame(tab), as.data.frame(tab)$province),
                                            function(x) setNames(as.list(x$Freq), as.character(x$lisa))))
