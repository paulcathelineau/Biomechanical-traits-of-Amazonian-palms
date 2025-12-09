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

# --- noyau gaussien 2D pour lisser une matrice (surface) ---
gaussian_kernel <- function(size = 7, sigma = 2) {
  # size doit être impair
  if (size %% 2 == 0) stop("size doit être impair")
  k <- (size - 1) / 2
  ax <- -k:k
  g  <- exp(-(ax^2) / (2 * sigma^2))
  K  <- outer(g, g)
  K / sum(K)
}

smooth_matrix <- function(mat, K) {
  nr <- nrow(mat)
  nc <- ncol(mat)
  ks <- nrow(K)
  pad <- (ks - 1) / 2
  
  # padding avec NA autour
  ext <- matrix(NA_real_, nrow = nr + 2 * pad, ncol = nc + 2 * pad)
  ext[(pad + 1):(pad + nr), (pad + 1):(pad + nc)] <- mat
  
  res <- matrix(NA_real_, nrow = nr, ncol = nc)
  
  for (i in 1:nr) {
    for (j in 1:nc) {
      sub <- ext[i:(i + 2 * pad), j:(j + 2 * pad)]
      res[i, j] <- sum(sub * K, na.rm = TRUE)
    }
  }
  res
}

# Bilinear interpolation inside a grid
bilinear_interp <- function(x_vec, y_vec, z_mat, x0, y0) {
  # Trouver indices voisins
  ix <- findInterval(x0, x_vec)
  iy <- findInterval(y0, y_vec)
  
  # Cas où le point est en dehors de la grille → extrapolation
  if (ix <= 0) ix <- 1
  if (iy <= 0) iy <- 1
  if (ix >= length(x_vec)) ix <- length(x_vec) - 1
  if (iy >= length(y_vec)) iy <- length(y_vec) - 1
  
  # Coordonnées
  x1 <- x_vec[ix]
  x2 <- x_vec[ix+1]
  y1 <- y_vec[iy]
  y2 <- y_vec[iy+1]
  
  # Valeurs dans les 4 coins
  Q11 <- z_mat[iy, ix]
  Q12 <- z_mat[iy+1, ix]
  Q21 <- z_mat[iy, ix+1]
  Q22 <- z_mat[iy+1, ix+1]
  
  # Interpolation bilinéaire
  wx <- (x0 - x1) / (x2 - x1)
  wy <- (y0 - y1) / (y2 - y1)
  
  z_interp <- 
    (1-wx)*(1-wy)*Q11 +
    (1-wx)*(wy)*Q12 +
    (wx)*(1-wy)*Q21 +
    (wx)*(wy)*Q22
  
  return(z_interp)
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
  cz <- center_elev[s]    # ★ altitude vraie du centre
  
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
# Topographie lissée (interp linéaire + lissage) + 3D surface + carte 2D
################################################################################

species_pal <- c(
  "bataua"     = "#FFD84D", 
  "bacaba"     = "#3CB371", 
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)

df$species       <- as.character(df$species)
df$color_species <- species_pal[df$species]

for (s in sites) {
  
  message(" → 3D topographie (interp + lissage) pour ", s)
  
  # Sous-ensemble du site
  df_s <- df |> filter(site == s, !is.na(elevation))
  if (nrow(df_s) < 10) {
    message("   ❌ Pas assez de points pour ", s)
    next
  }
  
  # Coordonnées du centre en UTM
  cx <- centers_m[s, "X"]
  cy <- centers_m[s, "Y"]
  
  # Grille avec petite marge pour extrapolation
  nx <- 200
  ny <- 200
  
  x_range <- range(df_s$X_m, na.rm = TRUE)
  y_range <- range(df_s$Y_m, na.rm = TRUE)
  pad_x   <- 0.05 * diff(x_range)
  pad_y   <- 0.05 * diff(y_range)
  
  x_seq <- seq(x_range[1] - pad_x, x_range[2] + pad_x, length.out = nx)
  y_seq <- seq(y_range[1] - pad_y, y_range[2] + pad_y, length.out = ny)
  
  # ---------- Étape 1 : interpolation point-par-point (akima::interp) ----------
  # interpolation linéaire (piècewise plane), extrapolation activée
  interp_res <- akima::interp(
    x       = df_s$X_m,
    y       = df_s$Y_m,
    z       = df_s$elevation,
    xo      = x_seq,
    yo      = y_seq,
    linear  = TRUE,
    extrap  = TRUE,
    duplicate = "mean"  # si plusieurs points ont les mêmes coords
  )
  
  x_grid <- interp_res$x
  y_grid <- interp_res$y
  z_raw  <- interp_res$z        # matrice brute (non lissée)
  
  # ---------- Étape 2 : lissage 2D gaussien de la surface ----------
  K <- gaussian_kernel(size = 7, sigma = 2)  # à ajuster si tu veux plus / moins lisse
  z_mat <- smooth_matrix(z_raw, K)
  
  # Altitude du centre interpolée (à partir de la surface brute pour rester fidèle)
  center_z <- bilinear_interp(x_grid, y_grid, z_raw, cx, cy)
  
  
  # ===================== 3D SURFACE + CONTOURS ======================
  
  n_levels <- 80
  
  p3d <- plot_ly() %>%
    
    add_surface(
      x = x_grid,
      y = y_grid,
      z = z_mat,
      colorscale = "Viridis",
      opacity = 0.90,
      showscale = TRUE,
      colorbar = list(title = "Altitude (m)"),
      contours = list(
        z = list(
          show = TRUE,
          start = min(z_mat, na.rm = TRUE),
          end   = max(z_mat, na.rm = TRUE),
          size  = (max(z_mat, na.rm = TRUE) - min(z_mat, na.rm = TRUE)) / n_levels,
          usecolormap = TRUE,
          project = list(z = TRUE)
        )
      )
    ) %>%
    
    # Points mesurés
    add_markers(
      data = df_s,
      x = ~X_m,
      y = ~Y_m,
      z = ~elevation,
      marker = list(
        size = 4,
        color = ~elevation,
        colorscale = "Viridis",
        line = list(width = 1, color = "black"),
        showscale = FALSE
      ),
      name = "Palmiers"
    ) %>%
    
    # Centre MC
    add_markers(
      x = cx,
      y = cy,
      z = center_z,
      marker = list(
        symbol = "cross",
        size   = 12,
        color  = "red",
        line   = list(width = 4)
      ),
      name = "Centre MC"
    ) %>%
    
    layout(
      title = paste("Topographie lissée (interp + lissage) —", s),
      scene = list(
        xaxis = list(title = "X (m)", zeroline = FALSE),
        yaxis = list(title = "Y (m)", zeroline = FALSE),
        zaxis = list(title = "Altitude (m)", zeroline = FALSE),
        aspectmode  = "manual",
        aspectratio = list(x = 1, y = 1, z = 0.25),
        camera = list(
          eye = list(x = 1.35, y = 1.35, z = 1)
        )
      )
    )
  
  print(p3d)
  
  # ===================== CARTE 2D À COURBES =========================
  
  grid_df <- expand.grid(
    X = x_grid,
    Y = y_grid
  )
  grid_df$Z <- as.vector(z_mat)
  
  p2d <- ggplot(grid_df, aes(X, Y)) +
    
    geom_raster(aes(fill = Z)) +
    scale_fill_viridis_c(name = "Altitude (m)") +
    
    geom_contour(
      aes(z = Z),
      colour = "white",
      size = 0.3,
      alpha = 0.7,
      bins = n_levels
    ) +
    
    geom_point(
      data = df_s,
      aes(X_m, Y_m),
      colour = "black",
      size = 1.4,
      alpha = 0.7
    ) +
    
    geom_point(
      aes(x = cx, y = cy),
      colour = "red",
      shape = 4,
      size = 3.2,
      stroke = 1.2
    ) +
    
    coord_equal() +
    theme_minimal() +
    labs(
      title = paste("Carte topographique lissée (interp + lissage) —", s),
      x = "X (m)",
      y = "Y (m)"
    )
  
  print(p2d)
}

