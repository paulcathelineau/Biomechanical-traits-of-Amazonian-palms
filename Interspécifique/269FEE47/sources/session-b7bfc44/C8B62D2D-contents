# ======================================================================
# Auteur : Paul Cathelineau
# Date   : 01-12-2025
# Objet  : Spatialisation palmiers — distances, KDE, 3D
# ======================================================================

################################################################################
# Librairies
################################################################################
library(tidyverse)
library(readxl)
library(janitor)
library(sf)
library(ggplot2)
library(plotly)
library(akima)
library(MASS)
library(gstat)
library(sp)
library(automap)

################################################################################
# Importation et mise en forme des données
################################################################################

setwd("E:/R/04082025_MAIN_QII/Data/")
xls_file <- "2025-10-06 Biomechanics data.xlsx"

morpho <- read_excel(xls_file, sheet = 1) |> clean_names()
biomech <- read_excel(xls_file, sheet = 2) |> clean_names()

# Nettoyage des identifiants
morpho2 <- morpho |> mutate(base_id = gsub("-", "_", non_redundant_palm_id))
biomech2 <- biomech |> mutate(
  maximal_deformation = maximal_deformation / 100,
  base_id = sub("_(\\d+)$", "", sample_id),
  replica = as.integer(sub(".*_(\\d+)$", "\\1", sample_id))
)

# Fusion
df <- biomech2 |> left_join(morpho2, by = "base_id") |>
  mutate(
    elevation = elevation_when_available |>
      str_replace_all(",", ".") |>
      str_replace_all("[^0-9\\.]", "") |>
      as.numeric()
  )

################################################################################
# Définition des centres
################################################################################

site <- c("NOUR", "GALB", "MC87")
lon  <- c(-52.671464832, -53.292717237, -52.086183986)
lat  <- c(4.079122928,   3.595974071,   4.057157649)

centers_df <- data.frame(site, lon, lat)

centers_sf <- st_as_sf(centers_df, coords = c("lon", "lat"), crs = 4326)
centers_sf_m <- st_transform(centers_sf, 32622)
centers_m <- st_coordinates(centers_sf_m)
rownames(centers_m) <- centers_df$site

################################################################################
# Ajout XY + distance aux centres
################################################################################

df_sf <- df |>
  st_as_sf(coords = c("longitude_x_e", "latitude_y_n"), crs = 4326) |>
  st_transform(32622)

coords_df <- st_coordinates(df_sf)

df <- df |>
  mutate(
    X_m = coords_df[,1],
    Y_m = coords_df[,2],
    distance_rd = sqrt((X_m - centers_m[site,"X"])^2 + (Y_m - centers_m[site,"Y"])^2)
  )

################################################################################
# ⭐ ALTITUDE DES CENTRES = ALTITUDE DU PALMIER LE PLUS PROCHE
################################################################################

get_center_alt_nearest <- function(df, centers_m, site_code) {
  df_s <- df |> filter(site == site_code, !is.na(elevation))
  if (nrow(df_s) == 0) return(NA_real_)
  d <- sqrt((df_s$X_m - centers_m[site_code,"X"])^2 +
              (df_s$Y_m - centers_m[site_code,"Y"])^2)
  df_s$elevation[which.min(d)]
}

center_elev <- sapply(site, function(s) get_center_alt_nearest(df, centers_m, s))
names(center_elev) <- site
print(center_elev)

################################################################################
# Couleurs espèces
################################################################################

species_pal <- c(
  "bataua"     = "#FFD84D", 
  "bacaba"     = "#3CB371", 
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)

df$species <- as.character(df$species)
df$color_species <- species_pal[df$species]

sites <- c("MC87", "NOUR", "GALB")

################################################################################
# Fonctions utilitaires
################################################################################

# krigeage sur grille + OPTION "snap" sur les points observés
krig_surface <- function(df_s, nx = 200, ny = 200, snap_points = TRUE) {
  
  # Objet spatial pour automap
  df_sp <- df_s
  sp::coordinates(df_sp) <- ~ X_m + Y_m
  
  # Grille régulière sur l'emprise du site
  x_seq <- seq(min(df_s$X_m), max(df_s$X_m), length.out = nx)
  y_seq <- seq(min(df_s$Y_m), max(df_s$Y_m), length.out = ny)
  
  grid <- expand.grid(X = x_seq, Y = y_seq)
  sp::coordinates(grid) <- ~ X + Y
  sp::gridded(grid) <- TRUE
  
  # Krigeage automatique
  kr <- automap::autoKrige(elevation ~ 1, df_sp, grid)
  
  # Passage en matrice (ordre cohérent avec x_seq, y_seq)
  Z <- matrix(kr$krige_output$var1.pred, nrow = ny, ncol = nx, byrow = TRUE)
  # (rows = y, cols = x)
  
  # Option : forcer la surface à passer exactement par les points observés
  if (snap_points) {
    for (i in seq_len(nrow(df_s))) {
      ix <- which.min(abs(x_seq - df_s$X_m[i]))
      iy <- which.min(abs(y_seq - df_s$Y_m[i]))
      Z[iy, ix] <- df_s$elevation[i]
    }
  }
  
  list(x = x_seq, y = y_seq, z = Z)
}

################################################################################
# 1) Topographie empirique (scatter 3D) + distance_rd couleur
################################################################################

dist_min <- min(df$distance_rd)
dist_max <- max(df$distance_rd)

for (s in sites) {
  
  data_s <- df |> filter(site == s)
  cx <- centers_m[s,"X"]
  cy <- centers_m[s,"Y"]
  cz <- center_elev[s]    # altitude vraie du centre
  
  p <- plot_ly(
    data_s,
    x = ~X_m,
    y = ~Y_m,
    z = ~elevation,
    type = "scatter3d",
    mode = "markers",
    marker = list(
      size = 6,
      color = ~distance_rd,
      colorscale = "Viridis",
      cmin = dist_min,
      cmax = dist_max,
      colorbar = list(title="Distance (m)")
    )
  ) %>%
    add_trace(
      x = cx, y = cy, z = cz,
      type="scatter3d", mode="markers",
      marker=list(symbol="cross", size=14, color="red", line=list(width=4)),
      name="Centre"
    ) %>%
    layout(
      title = paste("Site", s, "— 3D Distance"),
      scene=list(
        xaxis=list(title="X (m)"),
        yaxis=list(title="Y (m)"),
        zaxis=list(title="Altitude (m)")
      )
    )
  
  print(p)
}

################################################################################
# 2) Topographie lissée (krigeage + snap) + 3D surface + carte 2D
################################################################################

species_pal <- c(
  "bataua"     = "#FFD84D", 
  "bacaba"     = "#3CB371", 
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)

global_z_min <- min(df$elevation, na.rm = TRUE)
global_z_max <- max(df$elevation, na.rm = TRUE)

for (s in sites) {
  
  message(" → Topographie lissée (krigeage + snap) pour ", s)
  
  df_s0 <- df |> filter(site == s, !is.na(elevation))
  
  df_s <- df_s0 |>
    group_by(base_id) |>
    summarise(
      X_m = first(X_m),
      Y_m = first(Y_m),
      elevation = mean(elevation, na.rm = TRUE),
      species = first(species),
      color_species = first(color_species),
      .groups = "drop"
    )
  
  cx <- centers_m[s,"X"]
  cy <- centers_m[s,"Y"]
  
  # --- INTERPOLATION ---
  surf <- krig_surface(df_s, nx = 600, ny = 600, snap_points = TRUE)
  x_seq <- surf$x
  y_seq <- surf$y
  z_mat <- surf$z
  
  # centre
  ix <- which.min(abs(x_seq - cx))
  iy <- which.min(abs(y_seq - cy))
  center_z <- z_mat[iy, ix]
  
  # --- LÉGENDE ESPÈCES ---
  annot_species <- lapply(seq_along(species_pal), function(i) {
    list(
      x = 0.5, y = 1 - (i-1)*0.06,
      text = paste0("● ", names(species_pal)[i]),
      xref = "paper", yref = "paper",
      showarrow = FALSE,
      font = list(color = species_pal[i], size = 14)
    )
  })
  
  # --- AFFICHAGE 3D ---
  p3d <- plot_ly() %>%
    
    add_surface(
      x = x_seq, y = y_seq, z = z_mat,
      colorscale = "Viridis",
      cmin = global_z_min, cmax = global_z_max,
      opacity = 0.95, showscale = TRUE,
      colorbar = list(title = "Altitude (m)"),
      contours = list(
        z = list(
          show = TRUE,
          start = global_z_min,
          end   = global_z_max,
          size  = (global_z_max - global_z_min) / 200,  # 200 isolignes
          usecolormap = FALSE,
          project = list(z = TRUE, x = TRUE, y = TRUE),
          color = "black",
          width = 1
        )
      )
    ) %>%
    
    add_markers(
      data = df_s,
      x = ~X_m, y = ~Y_m, z = ~elevation,
      marker = list(
        size = 5,
        color = df_s$color_species,
        line = list(width = 1, color = "black")
      ),
      name = "Palmiers", showlegend = FALSE
    ) %>%
    
    add_markers(
      x = cx, y = cy, z = center_z,
      marker = list(symbol="cross", size=14, color="red"),
      name="Centre", showlegend = FALSE
    ) %>%
    
    layout(
      title = paste("Topographie —", s),
      scene = list(
        xaxis = list(title="X (m)"),
        yaxis = list(title="Y (m)"),
        zaxis = list(title="Altitude (m)", 
                     range = c(global_z_min, global_z_max)),
        aspectratio = list(x = 1, y = 1, z = 1.3),   # <<< EXAGÉRATION VERTICALE
        camera = list(eye = list(x = 1.35, y = 1.35, z = 1))
      ),
      annotations = annot_species
    )
  
  print(p3d)
}

################################################################################
# 3) Spatialisation 3d avec densité de variables
################################################################################
