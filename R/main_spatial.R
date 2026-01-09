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
library(sjPlot)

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

for (s in site) {
  p <- plot_topography_site(
    df = df,
    site_name = s,
    centers_m = mc,
    species_pal = species_pal,
    global_z_min = global_z_min,
    global_z_max = global_z_max
  )

  print(p)
}

responses <- c(
  "ultimate_tensile_strength",
  "maximal_deformation",
  "young_modulus",
  "density"
)

thresholds_by_site   <- build_thresholds_by_site(df)
coords_by_site       <- build_coords_by_site(df)
dist_by_site         <- build_distance_matrices(coords_by_site)
connectivity_by_site <- build_connectivity_matrices(dist_by_site, thresholds_by_site)

# Matrice de connectivité 
W_connectivity_by_site <- build_weights_binary(connectivity_by_site)

# Matrice basée sur la distance sans seuil (proximité globale)
W_inv_dist_by_site  <- build_weights_inverse_distance(dist_by_site, power = 1, use_threshold = FALSE)
W_inv_dist2_by_site <- build_weights_inverse_distance(dist_by_site, power = 2, use_threshold = FALSE)

# Matrice basée sur la distance avec seuil MC
W_inv_dist_thr_by_site  <- build_weights_inverse_distance(dist_by_site, thresholds_by_site, power = 1, use_threshold = TRUE)
W_inv_dist2_thr_by_site <- build_weights_inverse_distance(dist_by_site, thresholds_by_site, power = 2, use_threshold = TRUE)

# Matrice de distance centrée réduite 
W_inv_dist_min_by_site <- build_weights_minimal_connected(coords_by_site, power = 1)

W_inv_dist2_min_by_site <- build_weights_minimal_connected(coords_by_site, power = 2)

# Matrices de pondérations spatiales selon le critères des plus proches voisins
W_k2_by_site <- build_weights_knn(coords_by_site, k = 2)
W_k3_by_site <- build_weights_knn(coords_by_site, k = 3)
W_k4_by_site <- build_weights_knn(coords_by_site, k = 4)
W_k5_by_site <- build_weights_knn(coords_by_site, k = 5)


# Analyse des modèles spatiaux --------------------------------------------

grid <- expand.grid(
  site = unique(df$site),
  response = responses,
  stringsAsFactors = FALSE
)

n_tot <- nrow(grid)
pb <- txtProgressBar(min = 0, max = n_tot, style = 3)
i <- 0

results_moran <- split(grid, seq_len(n_tot)) |>
  lapply(function(r) {
    
    # Mise à jour barre de progression
    i <<- i + 1
    setTxtProgressBar(pb, i)
    
    x <- df |>
      filter(site == r$site) |>
      pull(.data[[r$response]])
    
    # Sécurité
    x <- x[!is.na(x)]
    if (length(x) < 5) return(NULL)
    
    mats <- lapply(list(
      W_connectivity_by_site,
      W_inv_dist_by_site,
      W_inv_dist2_by_site,
      W_inv_dist_thr_by_site,
      W_inv_dist2_thr_by_site
    ), `[[`, r$site)
    
    names(mats) <- c(
      "connectivity",
      "inv_dist",
      "inv_dist2",
      "inv_dist_thr",
      "inv_dist2_thr"
    )
    
    out <- run_moran_tests(x, mats)
    out$site <- r$site
    out$response <- r$response
    out
  }) |>
  bind_rows()

close(pb)



write.csv(
  results_moran,
  here("Out", "spatial_moran_results.csv"),
  row.names = FALSE
)

p_moran <- plot_moran_summary(
  moran_df = results_moran,
  p_col = "P_mc",
  alpha = 0.05
)


print(p_moran)

ggsave(
  here("Out", "fig_moran_summary.png"),
  p_moran,
  width = 12,
  height = 8,
  dpi = 300
)

# Table Moran par catégorie ----------------------------------------------

tab_moran <- table_moran_by_category(
  moran_df = results_moran,
  p_col = "P_mc",
  alpha = 0.05
)

tab_moran

plots_moran <- list()

for (s in unique(results_moran$site)) {
  for (v in unique(results_moran$response)) {
    
    p <- plot_moran_lollipop(
      moran_df = results_moran,
      site = s,
      response = v
    )
    
    if (!is.null(p)) {
      key <- paste(s, v, sep = "_")
      plots_moran[[key]] <- p
      
      ggsave(
        filename = here("Out", paste0("moran_", key, ".png")),
        plot = p,
        width = 10,
        height = 8,
        dpi = 300
      )
    }
  }
}


# # Diagnostics rapides
# count_isolated_by_site(neighbors_by_site)
# 
# plot(neighbors_by_site$MC87,
#      as.matrix(df[df$site == "MC87", c("X_m", "Y_m")]))
# 
# plot(neighbors_by_site$NOUR,
#      as.matrix(df[df$site == "NOUR", c("X_m", "Y_m")]))
# 
# plot(neighbors_by_site$GALB,
#      as.matrix(df[df$site == "GALB", c("X_m", "Y_m")]))
# 
# site_name <- "MC87"
# 
# thr <- thresholds_by_site |>
#   filter(site == site_name) |>
#   pull(spatial_threshold_m)
# 
# center <- mc |>
#   filter(site == site_name)
# 
# df_site <- df |> filter(site == site_name)
# 
# ggplot(df_site, aes(X_m, Y_m)) +
#   geom_point(aes(color = species), size = 2) +
#   geom_point(
#     data = center,
#     aes(X_m, Y_m),
#     shape = 4, size = 4, stroke = 1.5
#   ) +
#   annotate(
#     "path",
#     x = center$X_m + thr * cos(seq(0, 2*pi, length.out = 200)),
#     y = center$Y_m + thr * sin(seq(0, 2*pi, length.out = 200)),
#     linetype = "dashed"
#   ) +
#   coord_equal() +
#   labs(
#     title = paste("Seuil spatial – site", site_name),
#     subtitle = paste("Threshold =", round(thr), "m")
#   ) +
#   theme_minimal()
