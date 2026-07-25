library(readxl)
library(dplyr)
library(sf)
library(terra)
library(elevatr)
library(here)
library(geodata)

xls_rd <- here("Data", "2026-04-09 RD centers_enclosures.xlsx")

# =========================================================
# UTILITY FUNCTIONS
# =========================================================

add_scale_bar <- function(xlim, ylim,
                          length_km    = 50,
                          height_ratio = 0.012,
                          text_cex     = 1,
                          pad_x        = 0.1,
                          pad_y        = 0.1) {
  par(xpd = NA, family = "serif")
  dx <- diff(xlim); dy <- diff(ylim)
  lat_mid            <- mean(ylim)
  meters_per_deg_lon <- 111320 * cos(lat_mid * pi / 180)
  length_deg         <- (length_km * 1000) / meters_per_deg_lon
  height_deg         <- height_ratio * dy
  x_end   <- xlim[2] - pad_x * dx
  x_start <- x_end - length_deg
  y_start <- ylim[1] + pad_y * dy
  rect(x_start,                  y_start,
       x_start + length_deg / 2, y_start + height_deg,
       col = "black", border = "black", lwd = 0.4)
  rect(x_start + length_deg / 2, y_start,
       x_start + length_deg,      y_start + height_deg,
       col = "white", border = "black", lwd = 0.4)
  text(x_start + length_deg / 2,
       y_start + height_deg * 3.2,
       labels = paste0(length_km, " km"),
       cex = text_cex, font = 2)
}

add_north_arrow <- function(xlim, ylim,
                            pad_x = 0.85, pad_y = 0.15,
                            size = 0.035, cex_n = 1.1) {
  par(xpd = NA, family = "serif")
  dx <- diff(xlim); dy <- diff(ylim)
  cx <- xlim[2] - pad_x * dx
  cy <- ylim[2] - pad_y * dy
  r  <- size * dy
  polygon(c(cx - r*0.45, cx, cx + r*0.45, cx),
          c(cy - r, cy + r, cy - r, cy - r),
          col = "black", border = "black", lwd = 0.8)
  text(cx, cy + r * 1.9, labels = "N", cex = cex_n, font = 2)
}

# =========================================================
# 1. BORDERS — GADM
# =========================================================
guyane   <- st_read("https://geodata.ucdavis.edu/gadm/gadm4.1/json/gadm41_GUF_0.json", quiet = TRUE)
brazil   <- st_read("https://geodata.ucdavis.edu/gadm/gadm4.1/json/gadm41_BRA_0.json", quiet = TRUE)
suriname <- st_read("https://geodata.ucdavis.edu/gadm/gadm4.1/json/gadm41_SUR_0.json", quiet = TRUE)
voisins  <- rbind(brazil, suriname)

bb <- st_bbox(guyane)
pad_x_left  <- 0.55
pad_x_right <- 0.005
pad_y       <- 0.015

xlim <- c(bb["xmin"] - pad_x_left,
          bb["xmax"] + pad_x_right)

ylim <- c(bb["ymin"] - pad_y,
          bb["ymax"] + pad_y)

zone_rect <- st_as_sf(st_as_sfc(st_bbox(
  st_buffer(guyane, 0.05)
)), crs = 4326)

# =========================================================
# 2. DEM — zoom 5
# =========================================================
message("Downloading DEM zoom 5 ...")
mnt <- get_elev_raster(zone_rect, z = 5, src = "aws")
mnt <- rast(mnt)

if (!grepl("4326", crs(mnt, describe = TRUE)$code, ignore.case = TRUE)) {
  mnt <- project(mnt, "EPSG:4326")
}

mnt_crop <- crop(mnt, vect(zone_rect))

slope  <- terrain(mnt_crop, "slope",  unit = "radians")
aspect <- terrain(mnt_crop, "aspect", unit = "radians")
hs     <- shade(slope, aspect, angle = 40, direction = 315)

mnt_r <- as(mnt_crop, "Raster")

# =========================================================
# 3. PRECIPITATION — WorldClim v2.1 (2.5 arcmin)
#    Annual total = sum of 12 monthly layers (mm/month each)
# =========================================================
message("Downloading WorldClim precipitation data ...")

prec_wc <- worldclim_global(var = "prec", res = 2.5, path = tempdir())

# app() correctly sums a multi-layer SpatRaster (sum() would give per-cell stats)
prec_annual <- app(prec_wc, fun = sum)

# Diagnostic — should be ~1500–4000 mm/yr for French Guiana
message(sprintf("  Annual precip range: %.0f – %.0f mm/yr",
                global(prec_annual, "min", na.rm = TRUE)[1,1],
                global(prec_annual, "max", na.rm = TRUE)[1,1]))

prec_crop <- crop(prec_annual, vect(zone_rect))

# ----------------------------------------------------------
# Smoothing: bilinear upscaling x6 + Gaussian focal filter
# ----------------------------------------------------------
prec_fine <- disagg(prec_crop, fact = 6, method = "bilinear")

gauss_kernel <- function(size = 9, sigma = 2.5) {
  half <- floor(size / 2)
  idx  <- -half:half
  mat  <- outer(idx, idx, function(x, y) exp(-(x^2 + y^2) / (2 * sigma^2)))
  mat / sum(mat)
}
w           <- matrix(gauss_kernel(9, 2.5), nrow = 9, ncol = 9)
prec_smooth <- focal(prec_fine, w = w, fun = "sum", na.rm = TRUE)

# Mask to French Guiana territory only
guyane_vect <- vect(guyane)
prec_masked <- mask(prec_smooth, guyane_vect)

# =========================================================
# 4. RD CENTERS
# =========================================================
sites    <- c("GALB", "MC87", "NOUR")
couleurs <- c("red",  "blue", "darkgreen")
pch_site <- 4

rd_all <- read_excel(xls_rd) |>
  dplyr::filter(Site %in% sites, Type == "RD center") |>
  dplyr::select(
    Site,
    x = `Longitude X (E) degré décimal WGS84`,
    y = `Latitude Y (N) degré décimal WGS84`
  ) |>
  st_as_sf(coords = c("x", "y"), crs = 4326)

# =========================================================
# 5. PNG EXPORT
# =========================================================
png("carte_guyane_pluie_smooth.png", width = 3600, height = 3000, res = 600)

# Wider margins to accommodate axis labels
par(mar = c(3.5, 2.5, 1.5, 1.5), family = "serif")
# ----------------------------------------------------------
# Precipitation palette — WMO-style, anchored at 2000 mm/yr
# Yellow-green → green → teal → blue → deep blue → dark navy
# Clean, professional, no pink/magenta
# ----------------------------------------------------------
n_col    <- 256

# Hard-clamp display range: 2000–4000 mm/yr
# (French Guiana minimum ~1800, so anything below 2000 gets same colour)
rain_display_min <- 2000
rain_display_max <- ceiling(global(prec_masked, "max", na.rm = TRUE)[1,1] / 100) * 100
rain_display_max <- max(rain_display_max, 3200)  # ensure at least 3200 as upper end

pal_rain <- colorRampPalette(
  c(
    "#ffffb2",   # pale yellow       ~2000 mm/yr
    "#c7e9b4",   # yellow-green
    "#7fcdbb",   # mint / teal
    "#41b6c4",   # medium teal-blue
    "#1d91c0",   # sky blue
    "#225ea8",   # medium blue
    "#0c2c84"    # deep navy         ~3800+ mm/yr
  )
)(n_col)

breaks_rain <- seq(rain_display_min, rain_display_max, length.out = n_col + 1)

# Values below 2000 mm use the lowest palette colour (pale yellow)
prec_plot <- clamp(prec_masked, lower = rain_display_min, upper = rain_display_max)

# ----------------------------------------------------------
# 5.1 — Base: white fill for French Guiana
# ----------------------------------------------------------
plot(st_geometry(guyane),
     col    = "white",
     border = NA,
     xlim   = xlim, ylim = ylim,
     axes   = FALSE)

axis(1, cex.axis = 0.65, las = 1)
axis(2, cex.axis = 0.65, las = 1)
box()

# Axis labels
mtext("Longitude (°E)", side = 1, line = 2.2, cex = 0.7, font = 2)
mtext("Latitude (°N)",  side = 2, line = 2.2, cex = 0.7, font = 2)

# ----------------------------------------------------------
# 5.2 — Precipitation heatmap
# ----------------------------------------------------------
plot(prec_plot,
     col    = pal_rain,
     breaks = breaks_rain,
     add    = TRUE,
     legend = FALSE,
     axes   = FALSE)

# ----------------------------------------------------------
# 5.3 — Colour bar legend, bottom-left
# ----------------------------------------------------------
par(xpd = NA)

dx <- diff(xlim)
dy <- diff(ylim)

bar_width <- 0.15   # barre plus étroite (était 0.15)

leg_x0 <- xlim[1] + 0.04
leg_x1 <- leg_x0 + 0.08
leg_y0 <- ylim[1] + 0.07 * dy
leg_y1 <- ylim[1] + 0.35 * dy

leg_ys <- seq(leg_y0, leg_y1, length.out = n_col + 1)

for (k in seq_len(n_col)) {
  rect(leg_x0, leg_ys[k], leg_x1, leg_ys[k + 1],
       col = pal_rain[k], border = NA)
}

rect(leg_x0, leg_y0, leg_x1, leg_y1, border = "black", lwd = 0.5)

tick_vals <- seq(rain_display_min, rain_display_max, by = 200)
tick_ys <- leg_y0 +
  (tick_vals - rain_display_min) /
  (rain_display_max - rain_display_min) *
  (leg_y1 - leg_y0)

segments(leg_x1, tick_ys,
         leg_x1 + 0.02, tick_ys,   # tirets courts
         lwd = 0.7)

text(leg_x1 + 0.03, tick_ys,       # texte juste après les tirets
     labels = formatC(tick_vals, format = "d", big.mark = ","),
     cex = 0.85,
     adj = 0)

# Titre AU-DESSUS de la barre, centré
text((leg_x0 + leg_x1) / 2,
     leg_y1 + 0.06 * dy,           # plus d'espace au-dessus
     labels = "Rainfall (mm/yr)",
     cex = 0.85,
     font = 2,
     adj = 0.5)

par(xpd = FALSE)

# ----------------------------------------------------------
# 5.4 — Country borders
# ----------------------------------------------------------
plot(st_geometry(voisins),
     add = TRUE, col = NA, border = "grey50", lwd = 0.7, lty = 1)

plot(st_geometry(guyane),
     add = TRUE, col = NA, border = "black", lwd = 1.4)

# ----------------------------------------------------------
# 5.5 — RD center points
# ----------------------------------------------------------
for (i in seq_along(sites)) {
  sub <- rd_all[rd_all$Site == sites[i], ]
  if (nrow(sub) == 0) next
  plot(st_geometry(sub),
       add = TRUE, pch = pch_site, cex = 3.5, lwd = 3, col = couleurs[i])
}

coords_rd <- st_coordinates(rd_all)
text(coords_rd[, "X"] + 0.15,
     coords_rd[, "Y"] + 0.22,
     labels = rd_all$Site,
     cex = 0.8, font = 2, family = "serif")

# ----------------------------------------------------------
# 5.6 — Cartographic elements
# ----------------------------------------------------------
add_scale_bar(xlim, ylim, length_km = 50, pad_x = 0.08, pad_y = 0.06, text_cex = 0.8)
add_north_arrow(xlim, ylim, pad_x = 0.9, pad_y = 0.08, size = 0.03, cex_n = 0.8)

dev.off()

message("Done: carte_guyane_pluie_smooth.png written to working directory.")