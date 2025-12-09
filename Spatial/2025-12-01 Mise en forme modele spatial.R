# ======================================================================
# Auteur : Paul Cathelineau
# Date   : 01-12-2025
# Objet  : 
#
# ======================================================================

################################################################################
# Librairies et répertoire de travail
################################################################################
library(tidyverse)
library(readxl)
library(janitor)
library(lme4)
library(DHARMa)
library(influence.ME)
library(readr)
library(sf)
library(ggplot2)
library(plotly)
library(akima)
library(gstat)
library(sp)
library(maptiles)
library(raster)
library(rayshader)
library(terra)

# Chemins et dossiers
setwd("E:/R/04082025_MAIN_QII/Data/")
xls_file <- "2025-10-06 Biomechanics data.xlsx"
diag_out_dir <- file.path(getwd(), "spatial_lmer_diagnostics")
dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# Import et mise en forme des données
################################################################################

morpho <- read_excel(xls_file, sheet = 1) |> clean_names()
biomech <- read_excel(xls_file, sheet = 2) |> clean_names()

# Nettoyage des identifiants
morpho2 <- morpho |>
  mutate(base_id = gsub("-", "_", non_redundant_palm_id, fixed = TRUE))

biomech2 <- biomech |>
  mutate(
    maximal_deformation = maximal_deformation / 100,
    base_id = sub("_(\\d+)$", "", sample_id),
    replica = as.integer(sub(".*_(\\d+)$", "\\1", sample_id))
  )

# Fusion des données
df <- biomech2 |>
  left_join(morpho2, by = "base_id", suffix = c("_bio", "_morpho")) |>
  mutate(
    base_id = factor(base_id),
    species = factor(species),
    site = factor(site),
    elevation = elevation_when_available |> 
      str_replace_all(",", ".") |>          # remplacer virgules
      str_replace_all("[^0-9\\.]", "") |>   # enlever caractères parasites
      str_trim() |>                         # enlever espaces
      as.numeric()                          # convertir en numérique
  ) |>
  dplyr::select(sample_id, base_id, replica, elevation, everything())

################################################################################
# Ring ditch centers -----------------------------------------
################################################################################

site <- c("NOUR", "GALB", "MC87")
lon  <- c(-52.67146483224979,
          -53.2927172366636057,
          -52.0861839858756710)
lat  <- c(4.0791229275050860,
          3.5959740705730123,
          4.0571576493044033)

# Dataframe des centres
centers_df <- data.frame(site, lon, lat)

# sf en WGS84
centers_sf <- st_as_sf(
  centers_df,
  coords = c("lon", "lat"),
  crs = 4326
)

# Projection en mètres (UTM 22N)
centers_sf_m <- st_transform(centers_sf, 32622)

# Extraction des coordonnées projetées
centers_m <- st_coordinates(centers_sf_m)
rownames(centers_m) <- centers_df$site   # noms = sites

################################################################################
# Ajout de la distance au ring ditch dans df
################################################################################

# Conversion du tableau principal en sf
# (adapter les noms EXACTS des colonnes selon clean_names())
df_sf <- df |>
  st_as_sf(coords = c("longitude_x_e", "latitude_y_n"), crs = 4326) |>
  st_transform(32622)

coords_df <- st_coordinates(df_sf)

df <- df |>
  mutate(
    X_m = coords_df[, "X"],
    Y_m = coords_df[, "Y"],
    distance_rd = case_when(
      site == "NOUR" ~ sqrt((X_m - centers_m["NOUR","X"])^2 +
                              (Y_m - centers_m["NOUR","Y"])^2),
      site == "GALB" ~ sqrt((X_m - centers_m["GALB","X"])^2 +
                              (Y_m - centers_m["GALB","Y"])^2),
      site == "MC87" ~ sqrt((X_m - centers_m["MC87","X"])^2 +
                              (Y_m - centers_m["MC87","Y"])^2),
      TRUE ~ NA_real_
    )
  )

################################################################################
# Sous-tableaux par espèces
################################################################################

df_as   <- df |> filter(species == "sciophilum")
df_ap   <- df |> filter(species == "paramaca")
df_eo   <- df |> filter(species == "oleracea")
df_obac <- df |> filter(species == "bacaba")
df_obat <- df |> filter(species == "bataua")

my_list <- list(
  df_as = df_as,
  df_ap = df_ap,
  df_eo = df_eo,
  df_obac = df_obac,
  df_obat = df_obat
)

list_h <- list(
  df_as = df_as,
  df_eo = df_eo,
  df_obac = df_obac,
  df_obat = df_obat
)

a <- 0
for (name in names(my_list)) {
  a <- nrow(my_list[[name]]) + a
  cat(name, ":", nrow(my_list[[name]]), "\n")
}
cat("total :", a)

# Test ring ditch center --------------------------------------------------
# Filtre les sites 
df_mc87 <- df |>
  dplyr::filter(site == "MC87")
df_nour <- df |>
  dplyr::filter(site == "NOUR")
df_galb <- df |>
  dplyr::filter(site == "GALB")

sites <- c("MC87", "NOUR", "GALB")

# Projection 2d trois sites avec rd ---------------------------------------

par(mfrow=c(1,3))  # 3 plots côte-à-côte

for (s in c("MC87","NOUR","GALB")) {
  idx <- df$site == s
  
  plot(df$X_m[idx], df$Y_m[idx],
       main = paste(s, "– UTM projection"),
       xlab = "X (m)", ylab = "Y (m)",
       pch = 20, col = "grey40", cex = 4)
  
  points(centers_m[s,"X"], centers_m[s,"Y"],
         pch = 4, col = "red", lwd = 3, cex = 4)
}

# Vue 3d avec élévation --------------------------------------------------

species_pal <- c(
  "bataua"     = "#FFD84D", 
  "bacaba"     = "#3CB371", 
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)

df$species <- as.character(df$species)

for (s in c("MC87","NOUR","GALB")) {
  
  idx <- df$site == s
  data_s <- df[idx, ]
  
  p <- plot_ly(type="scatter3d", mode="markers")
  
  for (sp in names(species_pal)) {
    subset_s <- data_s[data_s$species == sp, ]
    if (nrow(subset_s) > 0) {
      p <- p %>% add_trace(
        data = subset_s,
        x = ~X_m, y = ~Y_m, z = ~elevation,
        marker = list(size = 8, color = species_pal[sp]),
        name = sp
      )
    }
  }
  
  p <- p %>% layout(title=paste("Vue 3D -", s))
  print(p)
}

# Distance rd projection 2d pour les trois sites --------------------------

par(mfrow=c(1,3))

for (s in c("MC87", "NOUR", "GALB")) {
  idx <- df$site == s
  plot(
    df$distance_rd[idx],
    main = paste("Distance –", s),
    xlab = "Individu",
    ylab = "Distance au centre (m)",
    pch = 20,
    col = "darkblue"
  )
}

# Topographie+distance_rd pour les trois sites --------------------------

for (s in sites) {
  data_s <- df[df$site==s, ]
  
  p <- plot_ly(
    data_s,
    x = ~X_m,
    y = ~Y_m,
    z = ~elevation,
    type = "scatter3d",
    mode = "markers",
    color = ~distance_rd,
    colorscale = "Viridis",
    marker = list(size = 8)
  ) %>% 
    layout(title = paste("Site", s, "- Élévation & distance au centre"))
  
  print(p)
}


# Surface topographique + species -----------------------------------------

species_pal <- c(
  "bataua"     = "#FFD84D", 
  "bacaba"     = "#3CB371", 
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)

# Convertir en caractère
df$species <- as.character(df$species)

# Créer la colonne couleur
df$color_species <- species_pal[df$species]

for (s in sites) {
  
  df_s <- df |> filter(site == s, !is.na(elevation))
  
  if (nrow(df_s) < 5) {
    message("Pas assez de points pour interpoler pour le site : ", s)
    next
  }
  
  interp_res <- try(
    with(df_s, interp(
      x = X_m,
      y = Y_m,
      z = elevation,
      duplicate = "strip"
    )),
    silent = TRUE
  )
  
  if (inherits(interp_res, "try-error")) {
    message("Interpolation échouée pour le site : ", s)
    next
  }
  
  p <- plot_ly(
    x = interp_res$x,
    y = interp_res$y,
    z = interp_res$z,
    type = "surface",
    colorscale = "Viridis",
    opacity = 0.7
  ) %>% 
    add_markers(
      data = df_s,
      x = ~X_m,
      y = ~Y_m,
      z = ~elevation,
      marker = list(
        size = 4,
        color = df_s$color_species    # <-- couleur exacte pour chaque point
      ),
      text = ~species,
      hoverinfo = "text"
    ) %>% 
    layout(
      title = paste("Surface topographique + points –", s),
      scene = list(
        xaxis=list(title="X (m)"),
        yaxis=list(title="Y (m)"),
        zaxis=list(title="Altitude (m)")
      )
    )
  
  print(p)
}

# Kriging -----------------------------------------------------------------
