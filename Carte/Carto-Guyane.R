library(readxl)
library(dplyr)
library(sf)
library(terra)
library(elevatr)
library(here)

xls_rd <- here("Data", "2026-04-09 RD centers_enclosures.xlsx")

# =========================================================
# FONCTIONS UTILITAIRES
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
# 1. CONTOURS — GADM
# =========================================================
guyane  <- st_read("https://geodata.ucdavis.edu/gadm/gadm4.1/json/gadm41_GUF_0.json", quiet = TRUE)
brazil  <- st_read("https://geodata.ucdavis.edu/gadm/gadm4.1/json/gadm41_BRA_0.json", quiet = TRUE)
suriname <- st_read("https://geodata.ucdavis.edu/gadm/gadm4.1/json/gadm41_SUR_0.json", quiet = TRUE)
voisins <- rbind(brazil, suriname)

bb <- st_bbox(guyane)

# padding minimal (carto publication)
pad_x <- 0.02
pad_y <- 0.03

xlim <- c(bb["xmin"] - pad_x, bb["xmax"] + pad_x)
ylim <- c(bb["ymin"] - pad_y, bb["ymax"] + pad_y)

# Polygone d'emprise pour elevatr
zone_rect <- st_as_sf(st_as_sfc(st_bbox(
  st_buffer(guyane, 0.05)   # inclure la marge
)), crs = 4326)

# =========================================================
# 2. MNT — zoom 5 (basse résolution, rapide)
# =========================================================
message("Téléchargement MNT zoom 5 ...")
mnt <- get_elev_raster(zone_rect, z = 5, src = "aws")
mnt <- rast(mnt)

if (!grepl("4326", crs(mnt, describe = TRUE)$code, ignore.case = TRUE)) {
  mnt <- project(mnt, "EPSG:4326")
}

mnt_crop <- crop(mnt, vect(zone_rect))

# --- Hillshade ---
slope  <- terrain(mnt_crop, "slope",  unit = "radians")
aspect <- terrain(mnt_crop, "aspect", unit = "radians")
hs     <- shade(slope, aspect, angle = 40, direction = 315)

# --- Courbes de niveau (pas large = 50 m à cette échelle) ---
val_min <- floor(global(mnt_crop,   "min", na.rm = TRUE)[1,1] / 100) * 100
val_max <- ceiling(global(mnt_crop, "max", na.rm = TRUE)[1,1] / 100) * 100
niveaux <- seq(val_min, val_max, by = 50)

mnt_r <- as(mnt_crop, "Raster")   # pour contour() base R

# =========================================================
# 3. LECTURE DES TROIS RD CENTERS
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
# 4. EXPORT PNG
# =========================================================
png("carte_guyane_topo.png", width = 3000, height = 3000, res = 600)

par(mar = c(2, 2, 2, 2), family = "serif")

# --- Hillshade coloré en base ---
# Palette terrain semi-transparente par-dessus l'ombrage
pal_hs    <- colorRampPalette(c("grey10", "grey95"))(200)
pal_topo  <- colorRampPalette(
  c("#2e6f2e", "#6aaa4f", "#c8b46e", "#a07840", "#d4c8a0", "white")
)(200)

# plot(hs,
#      col  = pal_hs,
#      axes = FALSE, legend = FALSE,
#      xlim = xlim, ylim = ylim)
# 
# # Superposition du MNT coloré avec transparence (alpha via adjustcolor)
# plot(mnt_crop,
#      col     = pal_topo,
#      alpha   = 0.55,
#      add     = TRUE,
#      legend  = FALSE)

plot(st_geometry(guyane),
     col = "white",
     border = NA,
     xlim = xlim, ylim = ylim,
     asp = 1,
     axes = FALSE)

# Réafficher les axes par-dessus
axis(1, cex.axis = 0.65, las = 1)
axis(2, cex.axis = 0.65, las = 1)
box()



# --- Courbes de niveau (pas 100 m, fines) ---
# contour(mnt_r,
#         levels     = niveaux,
#         add        = TRUE,
#         col        = adjustcolor("black", alpha.f = 0.35),
#         lwd        = 0.4,
#         drawlabels = TRUE,
#         labcex     = 0.25,
#         method     = "flattest")

# --- Contours pays ---
plot(st_geometry(voisins),
     add = TRUE, col = NA, border = "grey50", lwd = 0.7, lty = 1)

plot(st_geometry(guyane),
     add = TRUE, col = NA, border = "black", lwd = 1.4)

# --- Points RD center ---
for (i in seq_along(sites)) {
  sub <- rd_all[rd_all$Site == sites[i], ]
  if (nrow(sub) == 0) next
  plot(st_geometry(sub),
       add = TRUE, pch = pch_site, cex = 3.5, lwd = 3, col = couleurs[i])
}

# --- Labels ---
coords_rd <- st_coordinates(rd_all)
text(coords_rd[, "X"] + 0.15,
     coords_rd[, "Y"] + 0.22,
     labels = rd_all$Site,
     cex = 0.8, font = 2, family = "serif")

# --- Habillage ---
# legend("bottomleft",
#        legend = sites, col = couleurs, pch = pch_site,
#        pt.lwd = 2, pt.cex = 1.4, bty = "o", bg = "white",
#        box.lwd = 0.5, cex = 0.5, title = "Sites")

add_scale_bar(xlim, ylim, length_km = 50, pad_x = 0.08, pad_y = 0.06, text_cex = 0.6)
add_north_arrow(xlim, ylim, pad_x = 0.9, pad_y = 0.08, size = 0.03, cex_n = 0.8)

dev.off()

message("✔  carte_guyane_topo.png générée dans le répertoire de travail.")