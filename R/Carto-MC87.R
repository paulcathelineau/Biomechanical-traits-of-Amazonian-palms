# ============================================================================
# Carto-MC87.R
# ----------------------------------------------------------------------------
# Author  : Paul Cathelineau
# ROLE    : Cartography of the MC87 ring-ditch site — two standalone base-R maps
#           (coloured topography + hillshade + contours + RD enclosure/centre +
#           palm points; and a contours-only version).
# INPUTS  : Data/2026-02-10 Biomechanics data.xlsx      (palm points, sheet 1)
#           Data/2026-04-09 RD centers_enclosures.xlsx  (RD line + centre)
#           AWS DEM tiles (via elevatr::get_elev_raster)
# OUTPUTS : carte_MC87_full.png, carte_MC87_sans_couleur.png (working directory)
# REQUIRES: readxl, dplyr, sf, elevatr, terra, here.
# WORKFLOW
#   A  sp.X toggle + utility functions (scale bar, north arrow)
#   1  Display area   2  RD line   3  MC87 points (sp.X filtered)   4  RD centre
#   5  AWS DEM (+ 5b hillshade)    6  Topographic palette
#   7  Full colour map            8  Contours-only map
# ============================================================================

library(readxl)
library(dplyr)
library(sf)
library(elevatr)
library(terra)
library(here)

xls_palm <- here("Data", "2026-02-10 Biomechanics data.xlsx")
xls_rd   <- here("Data", "2026-04-09 RD centers_enclosures.xlsx")
# ----------------------------------------------------------------------------
# BLOCK A — SP.X
# ----------------------------------------------------------------------------

exclude_sp.X <- TRUE
sp.X_label   <- "sp. X (rodriguesii?)"   # exact value in the "Species" column

# =========================================================
# UTILITY FUNCTIONS
# =========================================================

# --- Scale bar: line + ticks (clean, readable) ------------
add_scale_bar_line <- function(xlim, ylim,
                               length_km    = 0.5,
                               text_cex     = 0.8,
                               pad_x        = 0.08,
                               pad_y        = 0.10,
                               tick_h_ratio = 0.008) {
  par(xpd = NA, family = "serif")
  
  dx <- diff(xlim);  dy <- diff(ylim)
  lat_mid            <- mean(ylim)
  meters_per_deg_lon <- 111320 * cos(lat_mid * pi / 180)
  length_deg <- (length_km * 1000) / meters_per_deg_lon
  tick_h     <- tick_h_ratio * dy
  
  x_end   <- xlim[2] - pad_x * dx
  x_start <- x_end - length_deg
  y_base  <- ylim[1] + pad_y * dy
  
  lines(c(x_start, x_end), c(y_base, y_base), lwd = 1.5, col = "black")
  
  ticks <- c(x_start, x_start + length_deg / 2, x_end)
  for (xt in ticks) {
    lines(c(xt, xt), c(y_base - tick_h, y_base + tick_h),
          lwd = 1.5, col = "black")
  }
  
  labels_txt <- c("0",
                  paste0(length_km / 2, " km"),
                  paste0(length_km,     " km"))
  for (i in seq_along(ticks)) {
    text(ticks[i], y_base - tick_h * 3.2,
         labels = labels_txt[i],
         cex    = text_cex,
         adj    = c(0.5, 1),
         font   = 1)
  }
}

# --- North arrow -------------------------------------------
add_north_arrow <- function(xlim, ylim,
                            pad_x = 0.85,
                            pad_y = 0.15,
                            size  = 0.035,
                            cex_n = 1.1) {
  par(xpd = NA, family = "serif")
  
  dx <- diff(xlim)
  dy <- diff(ylim)
  
  cx <- xlim[2] - pad_x * dx
  cy <- ylim[2] - pad_y * dy
  r  <- size * dy
  
  polygon(c(cx - r*0.45, cx, cx + r*0.45, cx),
          c(cy - r,       cy + r, cy - r,  cy - r),
          col    = "black",
          border = "black",
          lwd    = 0.8)
  
  text(cx, cy + r * 1.9,
       labels = "N",
       cex    = cex_n,
       font   = 2)
}

# =========================================================
# 1. DISPLAY AREA
# =========================================================
zone_poly_MC87 <- st_as_sf(
  st_sfc(st_polygon(list(rbind(
    c(-52.0887, 4.0609),
    c(-52.0884, 4.0552),
    c(-52.0776, 4.0549),
    c(-52.0789, 4.0606),
    c(-52.0887, 4.0609)
  )))),
  crs = 4326
)
bb        <- st_bbox(zone_poly_MC87)
zone_rect <- st_as_sf(st_as_sfc(bb), crs = 4326)
xlim      <- c(bb["xmin"], bb["xmax"])
ylim      <- c(bb["ymin"], bb["ymax"])

# =========================================================
# 2. RD LINE
# =========================================================
ligne_vertex <- read_excel(xls_rd) |>
  dplyr::filter(Site == "MC87", Type == "RD enclosure polygon") |>
  dplyr::select(
    x = `Longitude X (E) degré décimal WGS84`,
    y = `Latitude Y (N) degré décimal WGS84`
  ) |>
  st_as_sf(coords = c("x", "y"), crs = 4326) |>
  summarise(do_union = FALSE) |>
  st_cast("LINESTRING")

# =========================================================
# 3. MC87 POINTS (Biomechanics) — sp.X filtered here
# =========================================================
pts_MC87_raw <- read_excel(xls_palm, sheet = 1) |>
  dplyr::filter(Site == "MC87")

if (exclude_sp.X) {
  n_before <- nrow(pts_MC87_raw)
  pts_MC87_raw <- pts_MC87_raw |>
    dplyr::filter(Species != sp.X_label)
  cat("[i] sp.X excluded from the map (exclude_sp.X = TRUE). Rows:",
      n_before, "->", nrow(pts_MC87_raw), "\n")
} else {
  cat("[i] sp.X included on the map (exclude_sp.X = FALSE).\n")
}

pts_MC87 <- pts_MC87_raw |>
  dplyr::select(
    x = `Longitude X (E)`,
    y = `Latitude Y (N)`
  ) |>
  st_as_sf(coords = c("x", "y"), crs = 4326)

# =========================================================
# 4. RD CENTER
# =========================================================
rd_center <- read_excel(xls_rd) |>
  dplyr::filter(Site == "MC87", Type == "RD center") |>
  dplyr::select(
    x = `Longitude X (E) degré décimal WGS84`,
    y = `Latitude Y (N) degré décimal WGS84`
  ) |>
  st_as_sf(coords = c("x", "y"), crs = 4326)

# =========================================================
# 5. AWS DEM
# =========================================================
mnt <- get_elev_raster(zone_rect, z = 14, src = "aws")
mnt <- rast(mnt)

if (!grepl("4326", crs(mnt, describe = TRUE)$code)) {
  mnt <- project(mnt, "EPSG:4326")
}

mnt_crop <- crop(mnt, vect(zone_rect))

if (global(mnt_crop, "isNA")[1,1] == 1) {
  stop("Empty raster after crop")
}

val_min <- floor(global(mnt_crop,   "min", na.rm = TRUE)[1,1] / 10) * 10
val_max <- ceiling(global(mnt_crop, "max", na.rm = TRUE)[1,1] / 10) * 10

niveaux_all   <- seq(val_min, val_max, by = 10)
niveaux_major <- niveaux_all[niveaux_all %% 50 == 0]
niveaux_minor <- niveaux_all[niveaux_all %% 50 != 0]

mnt_r <- mnt_crop

# =========================================================
# 5b. HILLSHADE
# =========================================================
slope  <- terrain(mnt_r, v = "slope",  unit = "radians")
aspect <- terrain(mnt_r, v = "aspect", unit = "radians")
hs     <- shade(slope, aspect, angle = 35, direction = 315)

# =========================================================
# 6. CLASSIC TOPOGRAPHIC PALETTE (green -> ochre -> brown -> white)
# =========================================================
topo_pal <- colorRampPalette(c(
  "#C6ECFF",
  "#A7DFD2",
  "#ACD0A5",
  "#94BF8B",
  "#A8C68F",
  "#BDCC96",
  "#D1D7AB",
  "#E1E4B5",
  "#EFEBC0",
  "#E8E1B6",
  "#DED6A3",
  "#D3CA9D",
  "#CAB982"
))(100)

# =========================================================
# 7. FULL PLOT — COLOUR
# =========================================================
png("carte_MC87_full.png", width = 3000, height = 3000, res = 600)

plot(0, type = "n",
     xlim = xlim, ylim = ylim,
     axes = FALSE, xlab = "", ylab = "",
     asp  = 1)

plot(mnt_r,
     add    = TRUE,
     col    = topo_pal,
     legend = FALSE)

plot(hs,
     add    = TRUE,
     col    = grey(seq(0, 1, length = 256)),
     legend = FALSE,
     alpha  = 0.4)

contour(mnt_r,
        levels     = niveaux_minor,
        add        = TRUE,
        col        = "#00000088",
        lwd        = 0.8,
        drawlabels = TRUE,
        labcex     = 0.35,
        method     = "edge")

contour(mnt_r,
        levels     = niveaux_major,
        add        = TRUE,
        col        = "#000000cc",
        lwd        = 1.6,
        drawlabels = TRUE,
        labcex     = 0.6,
        method     = "edge")

bbox_large <- st_as_sf(
  st_sfc(st_polygon(list(rbind(
    c(xlim[1] - 0.05, ylim[1] - 0.05),
    c(xlim[2] + 0.05, ylim[1] - 0.05),
    c(xlim[2] + 0.05, ylim[2] + 0.05),
    c(xlim[1] - 0.05, ylim[2] + 0.05),
    c(xlim[1] - 0.05, ylim[1] - 0.05)
  )))),
  crs = 4326
)
masque <- st_difference(bbox_large, zone_rect)
plot(st_geometry(masque),
     add    = TRUE,
     col    = "#ffffffaa",
     border = NA)

plot(st_geometry(zone_rect),
     add    = TRUE,
     border = "#0000ff",
     col    = NA,
     lty    = 2,
     lwd    = 2.5)

plot(st_geometry(ligne_vertex),
     add = TRUE,
     lty = 2,
     lwd = 3,
     col = "red")

plot(st_geometry(pts_MC87), add = TRUE, pch = 16, cex = 0.8,
     col = adjustcolor("black", alpha.f = 0.45))

plot(st_geometry(rd_center),
     add = TRUE,
     pch = 4,
     cex = 2.8,
     lwd = 3,
     col = "red")

add_scale_bar_line(xlim, ylim, length_km = 0.5)
add_north_arrow(xlim, ylim)

dev.off()

# =========================================================
# 8. PLOT WITHOUT COLOUR (contours only)
# =========================================================
png("carte_MC87_sans_couleur.png", width = 3000, height = 3000, res = 600)

plot(0, type = "n",
     xlim = xlim, ylim = ylim,
     axes = FALSE, xlab = "", ylab = "",
     asp  = 1)

contour(mnt_r,
        levels     = niveaux_minor,
        add        = TRUE,
        col        = "black",
        lwd        = 1,
        drawlabels = TRUE,
        labcex     = 0.35,
        method     = "edge")

contour(mnt_r,
        levels     = niveaux_major,
        add        = TRUE,
        col        = "black",
        lwd        = 1.5,
        drawlabels = TRUE,
        labcex     = 0.6,
        method     = "edge")

masque_sc <- st_difference(bbox_large, zone_rect)
plot(st_geometry(masque_sc),
     add    = TRUE,
     col    = "#ffffffaa",
     border = NA)

plot(st_geometry(zone_rect),    add = TRUE, border = "black", lty = 2, lwd = 2)
plot(st_geometry(ligne_vertex), add = TRUE, lty = 2, lwd = 1.5, col = "red")
plot(st_geometry(pts_MC87),     add = TRUE, pch = 16, cex = 0.5, col = "black")
plot(st_geometry(rd_center),    add = TRUE, pch = 4, cex = 1.8, lwd = 1.5, col = "red")
add_scale_bar_line(xlim, ylim, length_km = 0.5)
add_north_arrow(xlim, ylim)

dev.off()