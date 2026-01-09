# ----------------------------------------------------------------------------
# Auteur : Paul Cathelineau
# Date : 09-12-2025
# Objectifs : ANALYSE SPATIALE BIOMÉCANIQUE
#   PARTIE 1 ― 
#   PARTIE 2 ― 
#   PARTIE 3 ― 
#   PARTIE 4 ― 
#   PARTIE 5 ― 
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# PARTIE 1 — DONNÉES + LMM interspécifiques
# ----------------------------------------------------------------------------

library(here)
library(tidyverse)
library(readxl)
library(janitor)
library(sf)
library(terra)
library(elevatr)
library(ggplot2)
library(plotly)
library(akima)
library(MASS)
library(gstat)
library(sp)
library(automap)
library(sf)
library(spdep)

source(here("R", "spatial", "prep_data_spatial.R"))
source(here("R", "spatial", "data_visualisation_spatial.R"))
source(here("R", "spatial", "spatial_model.R"))
source(here("R", "spatial", "spatial_figures.R"))

# Chemins et dossiers
xls_file     <- here("Data", "2025-10-06 Biomechanics data.xlsx")

diag_out_dir <- here("Data", "spatial_lmer_diagnostics")
export_dir   <- here("Out", "spatial_lmer")

dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(export_dir,   recursive = TRUE, showWarnings = FALSE)

# Import et mise en forme des données
df <- prepare_data(xls_file, scale_deformation = FALSE)

# filtrer NOUR_2023 car trop loin
df <- df[df[["base_id"]] != "NOUR_2023", ]

lon <- c(-52.086183986, -52.671464832, -53.292717237)
lat <- c(4.057157649, 4.079122928,   3.595974071)

site <- c("MC87", "NOUR", "GALB")

mc <- mc_centers(
  df   = df,
  site = site,
  lon  = lon,
  lat  = lat
)

print(mc)

df <- add_xy_and_distance_to_centers(
  df = df,
  centers_m = mc
)

summary(df$distance_rd)

df |>
  dplyr::select(site, X_m, Y_m, distance_rd) |>
  head()


# Main code ---------------------------------------------------------------
species_pal <- c(
  "bataua"     = "#FFD84D", 
  "bacaba"     = "#3CB371", 
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)

df$species <- as.character(df$species)
df$color_species <- species_pal[df$species]

# plot_topography_3d(
#   df = df,
#   centers_m = mc,
#   sites = site
# )

global_z_min <- min(df$elevation, na.rm = TRUE)
global_z_max <- max(df$elevation, na.rm = TRUE)

# for (s in site) {
#   p <- plot_topography_site(
#     df = df,
#     site_name = s,
#     centers_m = mc,
#     species_pal = species_pal,
#     global_z_min = global_z_min,
#     global_z_max = global_z_max
#   )
#   
#   print(p)
# }

responses <- c(
  "ultimate_tensile_strength",
  "maximal_deformation",
  "young_modulus",
  "specific_modulus",
  "density"
)

# Matrice de connectivité

# Seuils par site (depuis within enclosure)
thresholds_by_site <- build_thresholds_by_site(df)

# Voisinage par site (list de nb)
neighbors_by_site <- build_neighbors_by_site(
  df = df,
  thresholds_by_site = thresholds_by_site
)

# Matrice de connectivité spatiale
connect_by_site <- lapply(neighbors_by_site, function(nb) {
  nb2listw(nb, style = "W", zero.policy = TRUE)
})

# Matrice pondérée par site
weights_dist_by_site <- split(df, df$site) |>
  lapply(function(d) {
    
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    
    nb <- neighbors_by_site[[ unique(d$site) ]]
    
    dists <- nbdists(nb, coords)
    inv_d <- lapply(dists, function(x) 1 / x)
    
    nb2listw(nb, glist = inv_d, style = "W", zero.policy = TRUE)
  })


# k plus proches voisins 
knn_by_site <- split(df, df$site) |>
  lapply(function(d) {
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    knn2nb(knearneigh(coords, k = 4))
  })

weights_knn_by_site <- lapply(knn_by_site, function(nb) {
  nb2listw(nb, style = "W", zero.policy = TRUE)
})

