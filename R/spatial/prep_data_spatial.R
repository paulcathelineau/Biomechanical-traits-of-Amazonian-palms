# prep_data_spatial.R ---------------------------------------------------------------

library(tidyverse)
library(lme4)
library(DHARMa)
library(influence.ME)
library(janitor)
library(readxl)
library(sf)
library(terra)
library(elevatr)
library(sf)

# ----------------------------------------------------------------------
# 1 : Fonction pour importer / nettoyer les données
# ----------------------------------------------------------------------

prepare_data <- function(xls_file,
                         scale_deformation = FALSE,   # optionnel
                         include_deformation = TRUE   # optionnel
) {
  
  # Import ----------------------------------------------------------
  morpho <- read_excel(xls_file, sheet = 1) |> clean_names()
  biomech <- read_excel(xls_file, sheet = 2) |> clean_names()
  
  # Nettoyage des identifiants --------------------------------------
  morpho2 <- morpho |>
    mutate(base_id = gsub("-", "_", non_redundant_palm_id, fixed = TRUE))
  
  biomech2 <- biomech |>
    mutate(
      base_id = sub("_(\\d+)$", "", sample_id),
      replica = as.integer(sub(".*_(\\d+)$", "\\1", sample_id))
    )
  
  # Option : division deformation par 100 ----------------------------
  if (scale_deformation && "maximal_deformation" %in% names(biomech2)) {
    biomech2 <- biomech2 |>
      mutate(maximal_deformation = maximal_deformation / 100)
  }
  
  # Fusion -----------------------------------------------------------
  df <- biomech2 |>
    left_join(morpho2, by = "base_id", suffix = c("_bio", "_morpho")) |>
    mutate(
      base_id = factor(base_id),
      species = factor(species),
      site = factor(site),
      elevation = elevation_when_available |>
        str_replace_all(",", ".") |>
        str_replace_all("[^0-9\\.]", "") |>
        as.numeric()
    ) |>
    dplyr::select(sample_id, base_id, replica, everything())
  
  # Option : retirer la colonne deformation si inutile
  if (!include_deformation && "maximal_deformation" %in% names(df)) {
    df <- df |> select(-maximal_deformation)
  }
  
  return(df)
}



# ----------------------------------------------------------------------
# 2 : Fonction pour calculer le centre des MC avec elevation SRTM
# ----------------------------------------------------------------------
mc_centers <- function(df,
                       site,
                       lon,
                       lat,
                       utm_epsg = 32622) {
  
  stopifnot(
    all(c("site", "longitude_x_e", "latitude_y_n", "elevation") %in% names(df)),
    length(site) == length(lon),
    length(lon)  == length(lat)
  )
  
  # 1 Palmiers : GPS -> UTM
  palms_sf <- sf::st_as_sf(
    df,
    coords = c("longitude_x_e", "latitude_y_n"),
    crs = 4326,
    remove = FALSE
  )
  
  palms_sf_m <- sf::st_transform(palms_sf, utm_epsg)
  palms_xy <- sf::st_coordinates(palms_sf_m)
  
  df$X_m <- palms_xy[, "X"]
  df$Y_m <- palms_xy[, "Y"]
  
  # 2 Centres : GPS -> UTM
  centers_sf <- sf::st_as_sf(
    data.frame(site = site, lon = lon, lat = lat),
    coords = c("lon", "lat"),
    crs = 4326
  )
  
  centers_sf_m <- sf::st_transform(centers_sf, utm_epsg)
  centers_xy <- sf::st_coordinates(centers_sf_m)
  
  centers_m <- data.frame(
    site = site,
    X_m  = centers_xy[, "X"],
    Y_m  = centers_xy[, "Y"]
  )
  
  # 3 Altitude = palmier LiDAR le plus proche
  centers_m$altitude_m <- vapply(site, function(s) {
    
    df_s <- df |> dplyr::filter(site == s, !is.na(elevation))
    if (nrow(df_s) == 0) return(NA_real_)
    
    d <- sqrt(
      (df_s$X_m - centers_m$X_m[centers_m$site == s])^2 +
        (df_s$Y_m - centers_m$Y_m[centers_m$site == s])^2
    )
    
    df_s$elevation[which.min(d)]
    
  }, numeric(1))
  
  centers_m$site <- factor(centers_m$site)
  
  return(centers_m)
}

# ----------------------------------------------------------------------
# 3 : Fonction pour calculer la distance au centre MC
# ----------------------------------------------------------------------

add_xy_and_distance_to_centers <- function(df,
                                           centers_m,
                                           lon_col = "longitude_x_e",
                                           lat_col = "latitude_y_n",
                                           utm_epsg = 32622) {
  
  # 1 Vérifications
  stopifnot(
    all(c("site", lon_col, lat_col) %in% names(df)),
    all(c("site", "X_m", "Y_m") %in% names(centers_m))
  )
  
  # 2 Projection des palmiers en UTM
  df_sf <- sf::st_as_sf(
    df,
    coords = c(lon_col, lat_col),
    crs = 4326,
    remove = FALSE
  )
  
  df_sf_m <- sf::st_transform(df_sf, utm_epsg)
  coords_df <- sf::st_coordinates(df_sf_m)
  
  # 3 Ajout X, Y et distance au centre du site
  df <- df |>
    dplyr::mutate(
      X_m = coords_df[, "X"],
      Y_m = coords_df[, "Y"],
      distance_rd = sqrt(
        (X_m - centers_m$X_m[match(site, centers_m$site)])^2 +
          (Y_m - centers_m$Y_m[match(site, centers_m$site)])^2
      )
    )
  
  return(df)
}

# ----------------------------------------------------------------------
# 4 : Fonction pour calculer le seuil de la distance hors MC
# ----------------------------------------------------------------------
build_thresholds_by_site <- function(df,
                                     enclosure_col = "ring_ditch_enclosure",
                                     within_value  = "within enclosure",
                                     dist_col      = "distance_rd",
                                     site_col      = "site") {
  
  stopifnot(all(c(site_col, enclosure_col, dist_col) %in% names(df)))
  
  df |>
    dplyr::mutate(
      !!site_col := as.character(.data[[site_col]])
    ) |>
    dplyr::filter(.data[[enclosure_col]] == within_value) |>
    dplyr::group_by(.data[[site_col]]) |>
    dplyr::summarise(
      spatial_threshold_m = max(.data[[dist_col]], na.rm = TRUE),
      .groups = "drop"
    )
}

# ----------------------------------------------------------------------
# 5 : Fonction pour calculer les coordonnées par site 
# ----------------------------------------------------------------------

build_coords_by_site <- function(df,
                                 site_col = "site",
                                 x_col = "X_m",
                                 y_col = "Y_m") {
  
  stopifnot(all(c(site_col, x_col, y_col) %in% names(df)))
  
  df <- df |>
    dplyr::mutate(
      !!site_col := as.character(.data[[site_col]]),
      !!x_col := as.numeric(.data[[x_col]]),
      !!y_col := as.numeric(.data[[y_col]])
    ) |>
    dplyr::filter(
      !is.na(.data[[site_col]]),
      !is.na(.data[[x_col]]),
      !is.na(.data[[y_col]])
    )
  
  split(df[, c(site_col, x_col, y_col)], df[[site_col]])
}

