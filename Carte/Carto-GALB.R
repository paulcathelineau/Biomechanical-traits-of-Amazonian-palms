library(readxl)
library(dplyr)
library(sf)
library(elevatr)
library(terra)
library(raster)
library(here)

xls_palm <- here("Data", "2026-02-10 Biomechanics data.xlsx")
xls_rd   <- here("Data", "2026-04-09 RD centers_enclosures.xlsx")

# =========================================================
# FONCTIONS UTILITAIRES
# =========================================================

add_scale_bar_line <- function(xlim, ylim,
                               length_km    = 0.5,
                               text_cex     = 0.8,
                               pad_x        = 0.08,
                               pad_y        = 0.10,
                               tick_h_ratio = 0.008) {
  par(xpd = NA, family = "serif")
  dx <- diff(xlim); dy <- diff(ylim)
  lat_mid            <- mean(ylim)
  meters_per_deg_lon <- 111320 * cos(lat_mid * pi / 180)
  length_deg <- (length_km * 1000) / meters_per_deg_lon
  tick_h     <- tick_h_ratio * dy
  x_end   <- xlim[2] - pad_x * dx
  x_start <- x_end - length_deg
  y_base  <- ylim[1] + pad_y * dy
  lines(c(x_start, x_end), c(y_base, y_base), lwd = 1.5, col = "black")
  ticks <- c(x_start, x_start + length_deg / 2, x_end)
  for (xt in ticks)
    lines(c(xt, xt), c(y_base - tick_h, y_base + tick_h), lwd = 1.5, col = "black")
  labels_txt <- c("0", paste0(length_km / 2, " km"), paste0(length_km, " km"))
  for (i in seq_along(ticks))
    text(ticks[i], y_base - tick_h * 3.2,
         labels = labels_txt[i], cex = text_cex, adj = c(0.5, 1), font = 1)
}

add_north_arrow <- function(xlim, ylim,
                            pad_x = 0.85,
                            pad_y = 0.15,
                            size  = 0.035,
                            cex_n = 1.1) {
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
# 1. ZONE D'AFFICHAGE
# =========================================================
zone_poly_GALB <- st_as_sf(
  st_sfc(st_polygon(list(rbind(
    c(-53.2946, 3.6001),
    c(-53.2943, 3.5928),
    c(-53.2872, 3.5931),
    c(-53.2867, 3.5999),
    c(-53.2946, 3.6001)
  )))),
  crs = 4326
)
bb        <- st_bbox(zone_poly_GALB)
zone_rect <- st_as_sf(st_as_sfc(bb), crs = 4326)
xlim      <- c(bb["xmin"], bb["xmax"])
ylim      <- c(bb["ymin"], bb["ymax"])

# =========================================================
# 2. LIGNE RD
# =========================================================
ligne_vertex <- read_excel(xls_rd) |>
  dplyr::filter(Site == "GALB", Type == "RD enclosure polygon") |>
  dplyr::select(
    x = `Longitude X (E) degré décimal WGS84`,
    y = `Latitude Y (N) degré décimal WGS84`
  ) |>
  st_as_sf(coords = c("x", "y"), crs = 4326) |>
  summarise(do_union = FALSE) |>
  st_cast("LINESTRING")

# =========================================================
# 3. POINTS GALB (Biomechanics)
# =========================================================
pts_GALB <- read_excel(xls_palm, sheet = 1) |>
  dplyr::filter(Site == "GALB") |>
  dplyr::select(
    x = `Longitude X (E)`,
    y = `Latitude Y (N)`
  ) |>
  st_as_sf(coords = c("x", "y"), crs = 4326)

# =========================================================
# 4. RD CENTER
# =========================================================
rd_center <- read_excel(xls_rd) |>
  dplyr::filter(Site == "GALB", Type == "RD center") |>
  dplyr::select(
    x = `Longitude X (E) degré décimal WGS84`,
    y = `Latitude Y (N) degré décimal WGS84`
  ) |>
  st_as_sf(coords = c("x", "y"), crs = 4326)

# =========================================================
# 5. MNT AWS
# =========================================================
mnt <- get_elev_raster(zone_rect, z = 14, src = "aws")
mnt <- rast(mnt)

if (!grepl("4326", crs(mnt, describe = TRUE)$code)) {
  mnt <- project(mnt, "EPSG:4326")
}

mnt_crop <- crop(mnt, vect(zone_rect))

if (global(mnt_crop, "isNA")[1,1] == 1) {
  stop("Raster vide après crop")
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
# 6. PALETTE TOPO
# =========================================================
topo_pal <- colorRampPalette(c(
  "#C6ECFF",
  "#A7DFD2",
  "#ACD0A5",  # Vert forêt dense (transition nette eau→terre)
  "#94BF8B",  # Vert moyen — forêt mi-pente
  "#A8C68F",  # Vert clair — forêt haute
  "#BDCC96",  # Vert très clair — crêtes
  "#D1D7AB",
  "#E1E4B5",
  "#EFEBC0",
  "#E8E1B6",
  "#DED6A3",
  "#D3CA9D",
  "#CAB982"
))(100)

# =========================================================
# 7. PLOT FULL — COULEUR
# =========================================================
png("carte_GALB_full.png", width = 3000, height = 3000, res = 600)

plot(0, type = "n",
     xlim = xlim, ylim = ylim,
     axes = FALSE, xlab = "", ylab = "",
     asp  = 1)

# 1. Fond topo
image(mnt_r, add = TRUE, col = topo_pal)

# 2. Hillshade avec transparence réelle
hs_cols <- adjustcolor(grey(seq(0, 1, length = 256)), alpha.f = 0.4)
image(hs, add = TRUE, col = hs_cols)

# 3-4. Contours (inchangés)
contour(mnt_r, levels = niveaux_minor, add = TRUE,
        col = "#00000088", lwd = 0.8, drawlabels = TRUE,
        labcex = 0.35, method = "edge")
contour(mnt_r, levels = niveaux_major, add = TRUE,
        col = "#000000cc", lwd = 1.6, drawlabels = TRUE,
        labcex = 0.6, method = "edge")

# 5. Masque hors-zone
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

# 6. Contour zone d'étude
plot(st_geometry(zone_rect),
     add    = TRUE,
     border = "#ff0000",
     col    = NA,
     lty    = 2,
     lwd    = 2.5)

# 7. Ligne RD
plot(st_geometry(ligne_vertex),
     add = TRUE, lty = 2, lwd = 3, col = "red")

# 8. Points biomech
plot(st_geometry(pts_GALB), add = TRUE, pch = 16, cex = 0.8,
     col = adjustcolor("black", alpha.f = 0.45))

# 9. RD center
plot(st_geometry(rd_center),
     add = TRUE, pch = 4, cex = 2.8, lwd = 3, col = "red")

# 10. Éléments carto
add_scale_bar_line(xlim, ylim, length_km = 0.5)
add_north_arrow(xlim, ylim)

dev.off()

# =========================================================
# 8. PLOT SANS COULEUR
# =========================================================
png("carte_GALB_sans_couleur.png", width = 3000, height = 3000, res = 600)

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

plot(st_geometry(zone_rect),
     add = TRUE, border = "black", lty = 2, lwd = 2)
plot(st_geometry(ligne_vertex),
     add = TRUE, lty = 2, lwd = 1.5, col = "red")
plot(st_geometry(pts_GALB),
     add = TRUE, pch = 16, cex = 0.5, col = "black")
plot(st_geometry(rd_center),
     add = TRUE, pch = 4, cex = 1.8, lwd = 1.5, col = "red")

add_scale_bar_line(xlim, ylim, length_km = 0.5)
add_north_arrow(xlim, ylim)

dev.off()

cat("xlim plot:", xlim, "\n")
cat("xmin raster:", ext(mnt_r)[1], "xmax:", ext(mnt_r)[2], "\n")
cat("ymin raster:", ext(mnt_r)[3], "ymax:", ext(mnt_r)[4], "\n")