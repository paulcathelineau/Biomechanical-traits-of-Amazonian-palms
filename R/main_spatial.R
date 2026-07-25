# ============================================================================
# SPATIAL BIOMECHANICAL ANALYSIS — main script
# ----------------------------------------------------------------------------
# Author  : Paul Cathelineau
# Date    : 09-12-2025
# ----------------------------------------------------------------------------
# AIM
#   Test whether the variation of palm biomechanical traits (tensile strength,
#   strain, modulus, density) is spatially structured within ring-ditch
#   enclosure sites, and disentangle spatial autocorrelation from confounding
#   species and ontogenetic effects.
#   Approach: build and compare candidate spatial weight matrices (SWM), test
#   global spatial autocorrelation (Moran's I) and local clustering (Getis-Ord
#   Gi / Gi*), then fit spatial LMMs and spatial GLS models to quantify the
#   distance-to-centre effect while controlling for species and ontogeny,
#   validating each model with a Moran test on its residuals.
#
# TRAITS ANALYSED
#   ultimate tensile strength (UTS), maximum strain, Young's modulus (Ey),
#   density, specific modulus.
#
# REQUIRED SOURCE FILES  (sourced below, in R/spatial/)
#   prep_data_spatial.R   import, clean, ontogeny proxy, UTM, distances
#   spatial_model.R       SWM builders, Moran, Getis-Ord, LMM, GLS
#   spatial_figures.R     maps, connectivity, tables and result figures
#
# REQUIRED INPUT DATA
#   Data/2026-02-10 Biomechanics data.xlsx        (morpho + biomech sheets)
#   Data/2026-04-09 RD centers_enclosures.xlsx    (ring-ditch enclosure lines)
#
# REQUIRED PACKAGES
#   here, tidyverse, readxl, janitor, sf, terra, elevatr, ggplot2, spdep,
#   gstat, sp, automap, MASS, sjPlot, patchwork, stringr, igraph, scales,
#   ggpattern, ggnewscale
#
# OUTPUTS
#   Out/spatial_lmer/                  maps, tables (CSV/PNG), connectivity,
#                                      LMM/GLS figures
#   Data/spatial_lmer_diagnostics/
#
# WORKFLOW
#   PART 1  Data + coordinates + candidate weight matrices
#   PART 2  Valid combinations + SWM construction (dispatcher)
#   PART 3  Moran's I (global) + SWM/MEM selection
#   PART 4  Getis-Ord (Gi + Gi*)
#   PART 5  LMM + Moran on residuals + residual maps + species-vs-distance
#   PART 6  Spatial GLS by species x site
# ============================================================================

# ============================================================================
# PART 1 — DATA + COORDINATES + WEIGHT MATRICES
# ============================================================================

library(here)
library(tidyverse)
library(readxl)
library(janitor)
library(sf)
library(terra)
library(elevatr)
library(ggplot2)
library(MASS)
library(gstat)
library(sp)
library(automap)
library(spdep)
library(sjPlot)
library(patchwork)
library(stringr)
library(igraph)
library(scales)
library(ggpattern)

source(here("R", "spatial", "prep_data_spatial.R"))
source(here("R", "spatial", "spatial_model.R"))
source(here("R", "spatial", "spatial_figures.R"))

# ----------------------------------------------------------------------------
# Paths and output folders — declared and created in a single block
# ----------------------------------------------------------------------------

xls_file <- here("Data", "2026-02-10 Biomechanics data.xlsx")
xls_rd   <- here("Data", "2026-04-09 RD centers_enclosures.xlsx")

paths <- list(
  diag_out             = here("Data", "spatial_lmer_diagnostics"),
  export               = here("Out", "spatial_lmer"),
  gi_only              = here("Out", "spatial_lmer", "getis_ord_gi_only"),
  gistar_only          = here("Out", "spatial_lmer", "getis_ord_gistar_only"),
  getis                = here("Out", "spatial_lmer", "getis_ord"),
  moran_png            = here("Out", "spatial_lmer", "moran_tables_png"),
  mem_selection        = here("Out", "spatial_lmer", "mem_selection"),
  swm_connectivity     = here("Out", "spatial_lmer", "swm_connectivity"),
  residual_maps        = here("Out", "spatial_lmer", "residual_maps"),
  slopes_by_species    = here("Out", "spatial_lmer", "slopes_by_species"),
  gls_spatial          = here("Out", "spatial_lmer", "gls_spatial"),
  bubble_maps          = here("Out", "spatial_lmer", "bubble_maps"),
  r2_decomposition     = here("Out", "spatial_lmer", "r2_decomposition")
)

invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))

# ----------------------------------------------------------------------------
# Import
# ----------------------------------------------------------------------------

df <- prepare_data(
  xls_file,
  scale_deformation    = FALSE,
  aggregate_replicates = TRUE
)

df <- df %>%
  mutate(
    species = as.character(species),
    species = if_else(species == "sp. X (rodriguesii?)", "sp.X", species)
  )

df <- df[df[["base_id"]] != "NOUR_2023", ]
df <- add_ont(df)

# ----------------------------------------------------------------------------
# Ring ditch center coordinates
# ----------------------------------------------------------------------------

lon  <- c(-52.086183986, -52.671464832, -53.292717237)
lat  <- c(  4.057157649,   4.079122928,   3.595974071)
site <- c("MC87", "NOUR", "GALB")

mc <- mc_centers(df = df, site = site, lon = lon, lat = lat)
print(mc)

# ----------------------------------------------------------------------------
# Ring ditch enclosure + topography
# ----------------------------------------------------------------------------

site_polys <- list(
  MC87 = sf::st_as_sf(sf::st_sfc(sf::st_polygon(list(rbind(
    c(-52.0887, 4.0609), c(-52.0884, 4.0552),
    c(-52.0776, 4.0549), c(-52.0789, 4.0606),
    c(-52.0887, 4.0609))))), crs = 4326),
  NOUR = sf::st_as_sf(sf::st_sfc(sf::st_polygon(list(rbind(
    c(-52.6752, 4.0876), c(-52.6744, 4.0712),
    c(-52.6658, 4.0712), c(-52.6648, 4.0878),
    c(-52.6752, 4.0876))))), crs = 4326),
  GALB = sf::st_as_sf(sf::st_sfc(sf::st_polygon(list(rbind(
    c(-53.2946, 3.6001), c(-53.2943, 3.5928),
    c(-53.2872, 3.5931), c(-53.2867, 3.5999),
    c(-53.2946, 3.6001))))), crs = 4326)
)

cat("\n--- Downloading DEM + RD enclosure lines ---\n")
topo_by_site <- build_all_topo_layers(
  site_polys     = site_polys,
  xls_rd         = xls_rd,
  z              = 14,
  interval_minor = 5,
  interval_major = 20,
  col_minor      = "grey65",
  col_major      = "grey30",
  lwd_minor      = 0.20,
  lwd_major      = 0.40,
  crs_out        = 32622
)
cat("[OK] Topo + RD layers ready.\n")

df <- add_xy_coordinates(df)
df <- add_distance_to_centers(df = df, centers_m = mc)

cat("Summary of distance to center (m):\n")
print(summary(df$distance_rd))

# ----------------------------------------------------------------------------
# Wetland
# ----------------------------------------------------------------------------

cat("\n--- Building wetland (E. oleracea) ---\n")

wetland_zones <- build_wetland_zones(
  df       = df,
  buffer_m = 30,
  crs_out  = 32622,
  min_pts  = 3
)

df$ring_ditch_enclosure <- ifelse(
  is.na(df$ring_ditch_enclosure), "within enclosure", df$ring_ditch_enclosure
)

rayon_mc_by_site <- build_thresholds_by_site(
  df,
  enclosure_col = "ring_ditch_enclosure",
  within_value  = "within enclosure",
  dist_col      = "distance_rd",
  site_col      = "site"
)
print(rayon_mc_by_site)

biological_thresholds <- rayon_mc_by_site

# ----------------------------------------------------------------------------
# Species pal
# ----------------------------------------------------------------------------

species_pal <- c(
  "bataua"     = "#FFD84D",
  "bacaba"     = "#3CB371",
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)

df$species       <- as.character(df$species)
df$color_species <- species_pal[df$species]

# ----------------------------------------------------------------------------
# Response variables
# ----------------------------------------------------------------------------

responses <- c(
  "ultimate_tensile_strength",
  "maximum_strain",
  "young_modulus",
  "density",
  "specific_modulus"
)

# ----------------------------------------------------------------------------
# BLOCK A — FILTER OLERACEA / SP.X / PARAMACA GALB
# ----------------------------------------------------------------------------

exclude_oleracea <- TRUE
exclude_sp.X     <- TRUE
exclude_paramaca <- TRUE

if (exclude_oleracea) {
  df <- df |> dplyr::filter(species != "oleracea")
  cat("[i]  E. oleracea excluded. Rows:", nrow(df), "\n")
}
if (exclude_sp.X) {
  df <- df |> dplyr::filter(species != "sp.X")
  cat("[i]  sp.X excluded. Rows:", nrow(df), "\n")
}
if (exclude_paramaca) {
  df <- df |> dplyr::filter(!(species == "paramaca" & site == "GALB"))
  cat("[i]  paramaca GALB excluded (lowland only). Rows:", nrow(df), "\n")
}

# ============================================================================
# PART 2 — VALID COMBINATIONS + MATRIX CONSTRUCTION (dispatcher)
# ============================================================================

cat("Available points by species and site:\n")
check_df <- df %>%
  group_by(species, site) %>%
  summarise(
    n_points = n(),
    n_uts    = sum(!is.na(ultimate_tensile_strength)),
    n_emax   = sum(!is.na(maximum_strain)),
    n_ym     = sum(!is.na(young_modulus)),
    n_den    = sum(!is.na(density)),
    .groups  = "drop"
  ) %>%
  arrange(species, site)
print(check_df)

valid_combinations <- check_df %>%
  filter(n_points >= 5, species != "sp.X") %>%
  mutate(key = paste(species, site, sep = "_"))

if (nrow(valid_combinations) == 0)
  stop("No species × site combination with enough points for Moran's I")

cat("Valid combinations (≥5 points):\n")
print(valid_combinations$key)

species_list <- unique(valid_combinations$species)
site_list    <- unique(valid_combinations$site)

# ----------------------------------------------------------------------------
# Coordinates and distance matrices by species × site
# ----------------------------------------------------------------------------

coords_by_species_site <- list()
dist_by_species_site   <- list()

for (sp in species_list) {
  df_sp <- df[df$species == sp, ]
  for (st in site_list) {
    df_ss <- df_sp[df_sp$site == st, ]
    if (nrow(df_ss) < 2) next
    key          <- paste(sp, st, sep = "_")
    coords_split <- build_coords_by_site(df_ss)
    coords_df    <- coords_split[[as.character(st)]]
    if (is.null(coords_df) || nrow(coords_df) < 2) next
    coords_by_species_site[[key]] <- coords_df
    dist_by_species_site[[key]]   <- build_distance_matrices(list(coords_df))[[1]]
  }
}

cat("Coordinates by species × site:\n")
print(sapply(coords_by_species_site, nrow))

valid_keys <- names(coords_by_species_site)[
  sapply(coords_by_species_site, nrow) >= 5
]
cat("Valid keys for Moran's I:\n")
print(valid_keys)

# ----------------------------------------------------------------------------
# Single dispatcher for the 7 candidate matrices
#
# NB: dist_by_species_site is indexed by "species_site" (e.g. "bataua_MC87"),
# not by site alone. The "bio" and "expdecay_bio" types need the biological
# threshold specific to the SITE (not to the species_site key): the real
# site name is therefore resolved via .parse_key() before filtering
# biological_thresholds.
# ----------------------------------------------------------------------------

build_swm <- function(type, dist_by_site, coords_by_site,
                      thresholds_by_site = NULL, power = 1) {
  
  # Types independent of any per-site threshold — direct dispatch
  if (type %in% c("inv_dist1", "inv_dist2", "min_conn1", "min_conn2", "expdecay_auto")) {
    return(switch(type,
                  inv_dist1     = build_weights_inverse_distance(dist_by_site, power = 1, use_threshold = FALSE),
                  inv_dist2     = build_weights_inverse_distance(dist_by_site, power = 2, use_threshold = FALSE),
                  min_conn1     = build_weights_minimal_connected(coords_by_site, power = 1),
                  min_conn2     = build_weights_minimal_connected(coords_by_site, power = 2),
                  expdecay_auto = build_weights_exp_decay(dist_by_site)
    ))
  }
  
  # bio / expdecay_bio: resolving the actual site key by key
  out <- lapply(names(dist_by_site), function(key) {
    D         <- dist_by_site[[key]]
    site_name <- .parse_key(key)$site
    thr       <- thresholds_by_site$spatial_threshold_m[thresholds_by_site$site == site_name]
    
    if (length(thr) != 1 || is.na(thr)) {
      warning("Biological threshold not found for site: ", site_name, " (key: ", key, ")")
      return(NULL)
    }
    
    if (type == "bio") {
      build_weights_inverse_distance(
        dist_by_site       = setNames(list(D), site_name),
        thresholds_by_site = data.frame(site = site_name, spatial_threshold_m = thr),
        site_col           = "site",
        power              = 1,
        use_threshold      = TRUE
      )[[1]]
    } else {  # expdecay_bio
      build_weights_exp_decay(
        dist_by_site = setNames(list(D), site_name),
        tau_by_site  = data.frame(site = site_name, tau_m = thr),
        site_col     = "site"
      )[[1]]
    }
  })
  names(out) <- names(dist_by_site)
  out
}

swm_types <- c("inv_dist1", "inv_dist2", "min_conn1", "min_conn2",
               "bio", "expdecay_bio", "expdecay_auto")

swm_candidates <- setNames(
  lapply(swm_types, build_swm,
         dist_by_site        = dist_by_species_site,
         coords_by_site      = coords_by_species_site,
         thresholds_by_site  = biological_thresholds),
  swm_types
)

# Single filtering on valid keys — used for Moran (global)
swm_candidates_valid <- lapply(swm_candidates, `[`, valid_keys)

# ============================================================================
# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  GLOBAL MATRIX CONFIGURATION — EDIT HERE ONLY                            ║
# ╠══════════════════════════════════════════════════════════════════════════╣
# ║  MATRIX_NAME: name of the active matrix, used for Moran/Getis           ║
# ║               and in exported file names.                                ║
# ║  Possible values: "inv_dist1", "inv_dist2", "min_conn1", "min_conn2",    ║
# ║                    "bio", "expdecay_bio", "expdecay_auto"                ║
# ╚══════════════════════════════════════════════════════════════════════════╝

MATRIX_NAME <- "min_conn1"
SWM         <- swm_candidates[[MATRIX_NAME]]   # main matrix (Moran, Gi)
SWM_STAR    <- swm_candidates[[MATRIX_NAME]]   # base for Gi★ (include.self applied internally)

cat("\n[i]  Active matrix:", MATRIX_NAME, "\n\n")

results_moran_species_site <- list(
  coords = coords_by_species_site[valid_keys],
  dist   = dist_by_species_site[valid_keys],
  W      = swm_candidates_valid
)

cat("[OK] Matrices ready. Active matrix:", MATRIX_NAME, "\n")

# ============================================================================
# PART 3 — MORAN'S I (GLOBAL)
# ============================================================================

# ----------------------------------------------------------------------------
# Moran tests on all matrices, for all combinations
# ----------------------------------------------------------------------------

results_moran <- list()
pb <- txtProgressBar(min = 0, max = length(valid_keys) * length(responses), style = 3)
k  <- 0

for (key in valid_keys) {
  
  parsed <- .parse_key(key)
  sp     <- parsed$species
  st     <- parsed$site
  
  df_ss <- df %>% filter(species == sp, site == st)
  if (nrow(df_ss) < 5) next
  
  for (resp in responses) {
    
    df_resp <- df_ss %>%
      dplyr::select(X_m, Y_m, all_of(resp)) %>%
      drop_na()
    
    if (nrow(df_resp) < 5) next
    
    x      <- df_resp[[resp]]
    W_list <- lapply(results_moran_species_site$W, function(Wset) Wset[[key]])
    W_list <- W_list[!sapply(W_list, is.null)]
    
    if (length(W_list) > 0) {
      mor          <- run_moran_tests(x, W_list)
      mor$species  <- sp
      mor$site     <- st
      mor$response <- resp
      results_moran[[length(results_moran) + 1]] <- mor
    }
    
    k <- k + 1
    setTxtProgressBar(pb, k)
  }
}

close(pb)
cat("\n[OK] Moran's I done.\n")

moran_df <- bind_rows(results_moran)

# ----------------------------------------------------------------------------
# Moran table exports
# ----------------------------------------------------------------------------

tab_moran <- table_moran_by_category(moran_df, p_col = "P_mc", alpha = 0.05)
write.csv(tab_moran$data,
          here(paths$export, "table_moran_complete.csv"), row.names = FALSE)

tab_moran_signif <- table_moran_by_category(
  moran_df, p_col = "P_mc", alpha = 0.05, signif_only = TRUE
)
write.csv(tab_moran_signif$data,
          here(paths$export, "table_moran_significatif.csv"), row.names = FALSE)

tab_moran_active <- table_moran_by_category(
  moran_df, p_col = "P_mc", alpha = 0.05, signif_only = TRUE
)
tab_moran_active$data <- tab_moran_active$data %>%
  dplyr::filter(Matrix == MATRIX_NAME)
write.csv(
  tab_moran_active$data,
  here(paths$export, paste0("table_moran_", MATRIX_NAME, "_significatif.csv")),
  row.names = FALSE
)

cat("[OK] Moran tables exported.\n")

export_moran_tables_png(
  moran_df   = moran_df,
  export_dir = paths$moran_png,
  p_col      = "P_mc",
  alpha      = 0.05,
  dpi        = 600,
  digits     = 3
)

cat("[OK] Moran PNG tables exported to", paths$moran_png, "\n")

# ----------------------------------------------------------------------------
# SWM/MEM selection (Bauman 2018) — uses ALL candidate matrices
# (not filtered on valid_keys: run_swm_selection_bauman filters internally
# via its own valid_keys parameter)
# ----------------------------------------------------------------------------

swm_selection <- run_swm_selection_bauman(
  df             = df,
  valid_keys     = valid_keys,
  responses      = responses,
  swm_candidates = swm_candidates,
  alpha          = 0.05,
  nsim           = 999
)

swm_mem_summary <- summarize_swm_mem_selection(swm_selection)

write.csv(
  swm_mem_summary,
  here(paths$export, "swm_mem_selection_summary.csv"),
  row.names = FALSE
)

mem_figs <- plot_mem_selection_summary(
  swm_mem_summary,
  export_dir = paths$mem_selection,
  dpi        = 300
)
print(mem_figs$combined)

# ----------------------------------------------------------------------------
# SUMMARY — optimal matrix (vote on significant combinations)
# ----------------------------------------------------------------------------

vote_global <- swm_mem_summary |>
  dplyr::filter(overall_significant) |>
  dplyr::count(best_swm, sort = TRUE) |>
  dplyr::mutate(pct = round(100 * n / sum(n), 1))

cat("=== Global vote (significant combinations only) ===\n")
print(vote_global)

vote_by_key <- swm_mem_summary |>
  dplyr::filter(overall_significant) |>
  dplyr::group_by(species, site) |>
  dplyr::count(best_swm, sort = TRUE) |>
  dplyr::slice_max(n, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::arrange(species, site)

cat("\n=== Dominant matrix by species × site ===\n")
print(vote_by_key)

r2_by_swm <- swm_mem_summary |>
  dplyr::filter(overall_significant) |>
  dplyr::group_by(best_swm) |>
  dplyr::summarise(
    n       = n(),
    r2_mean = round(mean(best_r2_adj), 3),
    r2_med  = round(median(best_r2_adj), 3),
    r2_max  = round(max(best_r2_adj), 3),
    .groups = "drop"
  ) |>
  dplyr::arrange(dplyr::desc(r2_mean))

cat("\n=== Mean adjusted R² by matrix ===\n")
print(r2_by_swm)

best_overall <- if (nrow(vote_global) > 0) vote_global$best_swm[1] else NA_character_
cat("\n→ Matrix recommended by vote:", best_overall, "\n")
cat("  To use it: MATRIX_NAME <-", shQuote(best_overall),
    "then rerun from the GLOBAL MATRIX CONFIGURATION.\n")

# ----------------------------------------------------------------------------
# Comparative visualization of connectivity (all matrices)
# ----------------------------------------------------------------------------

connectivity_results <- plot_all_swm_connectivity(
  df             = df,
  valid_keys     = valid_keys,
  swm_candidates = swm_candidates,
  species_pal    = species_pal,
  mc_centers     = mc,
  topo_by_site   = topo_by_site,
  wetland_zones  = wetland_zones,
  export_dir     = paths$swm_connectivity,
  dpi            = 600
)
print(connectivity_results$summary)

# ============================================================================
# PART 4 — GETIS-ORD (uses SWM / SWM_STAR — active matrix chosen above)
# ============================================================================

getis_df <- run_getis_ord(
  df                = df,
  valid_keys        = valid_keys,
  responses         = responses,
  listw_by_key      = SWM,        # Gi  — without self-neighbour
  listw_star_by_key = SWM_STAR,   # Gi★ — include.self applied internally
  nsim              = 999,
  zero.policy       = TRUE
)

cat("[OK] Getis-Ord computed:", nrow(getis_df), "rows\n")
write.csv(getis_df,
          here(paths$getis, paste0("getis_ord_local_", MATRIX_NAME, ".csv")),
          row.names = FALSE)

plot_all_getis_maps_gi_only(
  getis_df      = getis_df,
  valid_keys    = valid_keys,
  responses     = responses,
  mc_centers    = mc,
  species_pal   = species_pal,
  export_dir    = paths$gi_only,
  topo_by_site  = topo_by_site,
  wetland_zones = wetland_zones
)
cat("[OK] Z(Gi) maps exported to", paths$gi_only, "\n")

plot_all_getis_maps_gistar_only(
  getis_df      = getis_df,
  valid_keys    = valid_keys,
  responses     = responses,
  mc_centers    = mc,
  species_pal   = species_pal,
  export_dir    = paths$gistar_only,
  topo_by_site  = topo_by_site,
  wetland_zones = wetland_zones
)
cat("[OK] Z(Gi\u2605) maps exported to", paths$gistar_only, "\n")

# ----------------------------------------------------------------------------
# CLEAN CSV EXPORT — Getis-Ord (active matrix, Gi★ + Gi for comparison)
# ASCII-safe labels (RESPONSE_LABELS_ASCII, defined in spatial_figures.R)
# ----------------------------------------------------------------------------

getis_export <- getis_df %>%
  dplyr::filter(response %in% responses) %>%
  dplyr::mutate(
    matrix_used  = MATRIX_NAME,
    resp_label   = dplyr::recode(response, !!!RESPONSE_LABELS_ASCII),
    Gistar_signif = dplyr::case_when(
      Gistar_P < 0.001 ~ "***",
      Gistar_P < 0.01  ~ "**",
      Gistar_P < 0.05  ~ "*",
      TRUE             ~ "ns"
    )
  ) %>%
  dplyr::select(
    matrix_used, species, site, response, resp_label,
    obs_id, X_m, Y_m,
    value,
    Gistar_Z, Gistar_P, Gistar_class, Gistar_signif,
    Gi_Z, Gi_P, Gi_class
  ) %>%
  dplyr::arrange(species, site, response, obs_id)

write.csv(
  getis_export,
  here(paths$getis, paste0("getis_ord_GISTAR_", MATRIX_NAME, "_clean.csv")),
  row.names = FALSE
)

getis_summary_tab <- getis_export %>%
  dplyr::group_by(species, site, response, resp_label) %>%
  dplyr::summarise(
    n_total      = dplyr::n(),
    n_hotspot    = sum(grepl("Hotspot", Gistar_class), na.rm = TRUE),
    n_coldspot   = sum(grepl("Coldspot", Gistar_class), na.rm = TRUE),
    n_ns         = sum(Gistar_class == "N.s", na.rm = TRUE),
    pct_hotspot  = round(n_hotspot  / n_total * 100, 1),
    pct_coldspot = round(n_coldspot / n_total * 100, 1),
    mean_Zstar   = round(mean(Gistar_Z, na.rm = TRUE), 3),
    max_Zstar    = round(max(Gistar_Z,  na.rm = TRUE), 3),
    min_Zstar    = round(min(Gistar_Z,  na.rm = TRUE), 3),
    .groups      = "drop"
  ) %>%
  dplyr::arrange(species, site, response)

write.csv(
  getis_summary_tab,
  here(paths$getis, paste0("getis_ord_GISTAR_", MATRIX_NAME, "_summary.csv")),
  row.names = FALSE
)

cat("[OK] Clean Getis-Ord CSVs exported to", paths$getis, "\n")


# ============================================================================
# PART 5 — LMM
# ============================================================================

lmm_results <- run_lmm_by_site(
  df             = df,
  responses      = responses,
  sites          = site_list,
  enclosure_col  = "ring_ditch_enclosure",
  within_value   = "within enclosure",
  ont_col        = "ont",
  use_ontogeny   = TRUE,
  use_distance   = TRUE,
  ontogeny_fixed = TRUE,
  scale_vars     = TRUE
)

# ----------------------------------------------------------------------------
# PART 5B — MORAN ON LMM RESIDUALS
# ----------------------------------------------------------------------------

cat("\n--- Moran test on LMM residuals ---\n")

residual_moran <- list()

for (st in site_list) {
  for (resp in responses) {
    key <- paste(st, resp, sep = "_")
    
    mod <- lmm_results[[key]]$model
    if (is.null(mod)) next
    
    df_mod <- df %>%
      dplyr::filter(site == st, !is.na(.data[[resp]])) %>%
      dplyr::select(X_m, Y_m, species, all_of(resp))
    
    if (nrow(df_mod) < 5) next
    
    resid <- residuals(mod)
    
    if (length(resid) != nrow(df_mod)) {
      if (!is.null(names(resid))) {
        df_mod <- df_mod[names(resid), ]
      } else {
        warning("Dimension mismatch for ", key, " — skipping")
        next
      }
    }
    
    coords_resid <- as.matrix(df_mod[, c("X_m", "Y_m")])
    
    W_resid <- tryCatch(
      build_weights_mst(list(coords = coords_resid), power = 1)[[1]],
      error = function(e) NULL
    )
    
    if (!is.null(W_resid) && sum(spdep::card(W_resid$neighbours)) > 0) {
      moran_resid <- tryCatch(
        spdep::moran.test(resid, W_resid, randomisation = TRUE, zero.policy = TRUE),
        error = function(e) NULL
      )
      
      if (!is.null(moran_resid)) {
        residual_moran[[length(residual_moran) + 1]] <- data.frame(
          site        = st,
          response    = resp,
          n_points    = nrow(df_mod),
          Moran_I     = as.numeric(moran_resid$estimate["Moran I statistic"]),
          P_value     = moran_resid$p.value,
          SAC_present = moran_resid$p.value < 0.05
        )
        
        cat(sprintf("  %s | %s : I = %.3f, p = %.4f %s\n",
                    st, resp,
                    as.numeric(moran_resid$estimate["Moran I statistic"]),
                    moran_resid$p.value,
                    ifelse(moran_resid$p.value < 0.05, "[!] residual SAC", "[OK] no residual SAC")))
      }
    }
  }
}

if (length(residual_moran) > 0) {
  residual_moran_df <- bind_rows(residual_moran)
  write.csv(residual_moran_df,
            here(paths$export, "moran_residuals_lmm.csv"),
            row.names = FALSE)
  cat("\n[OK] Moran on residuals saved\n")
} else {
  cat("[!] No Moran test on residuals performed\n")
}

# ----------------------------------------------------------------------------
# PART 5C — RESIDUAL MAPS (anisotropy detection)
# ----------------------------------------------------------------------------

cat("\n--- LMM residual maps ---\n")

plot_residual_maps(
  df                 = df,
  lmm_results        = lmm_results,
  responses          = responses,
  sites              = site_list,
  species_pal        = species_pal,
  mc_centers         = mc,
  topo_by_site       = topo_by_site,
  wetland_zones      = wetland_zones,
  residual_moran_df  = if (exists("residual_moran_df")) residual_moran_df else NULL,
  export_dir         = paths$residual_maps,
  dpi                = 600
)
cat("[OK] Residual maps exported to", paths$residual_maps, "\n")

# ----------------------------------------------------------------------------
# PART 5D — SPECIES vs DISTANCE DISENTANGLING
# ----------------------------------------------------------------------------

cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("ANALYSIS: DISENTANGLING SPECIES EFFECT vs DISTANCE EFFECT\n")
cat(paste(rep("=", 80), collapse = ""), "\n")

disentangling_results <- run_species_distance_disentangling(
  df        = df,
  responses = responses,
  sites     = site_list,
  ont_col   = "ont"
)

disentangling_summary <- summary_species_distance(disentangling_results)

write.csv(disentangling_summary,
          here(paths$export, "species_distance_disentangling_summary.csv"),
          row.names = FALSE)

cat("\n[OK] Species vs distance disentangling summary:\n")
print(disentangling_summary)

plot_slopes_by_species(disentangling_results, export_dir = paths$slopes_by_species)

cat("\n[OK] Slope plots by species exported to", paths$slopes_by_species, "\n")

# ============================================================================
# PART 6 — SPATIAL GLS BY SPECIES × SITE
# ============================================================================

cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("PART 6 — SPATIAL GLS BY SPECIES × SITE\n")
cat(paste(rep("=", 80), collapse = ""), "\n\n")

gls_results <- run_gls_spatial(
  df                = df,
  responses         = responses,
  sites             = site_list,
  ont_col           = "ont",
  nsim              = 999,
  alpha             = 0.05,
  min_n             = 10,
  collinearity_thr  = 0.4
)

cat("\n[OK] Spatial GLS done:", length(gls_results), "combinations analysed\n")

gls_summary <- summary_gls_spatial(gls_results, alpha = 0.05)

write.csv(gls_summary,
          here(paths$gls_spatial, "gls_spatial_summary.csv"),
          row.names = FALSE)

cat("\nGLS results (p_perm Holm-corrected by variable):\n")
print(
  gls_summary |>
    dplyr::select(site, species, response, n, cor_structure,
                  beta_distance, se_distance, p_param, p_perm,
                  p_perm_holm, stars_holm, moran_p_resid, sac_residuelle) |>
    as.data.frame()
)

plot_gls_spatial(
  gls_results = gls_results,
  gls_summary = gls_summary,
  df          = df,
  species_pal = species_pal,
  export_dir  = paths$gls_spatial,
  alpha       = 0.05
)

cat("[OK] GLS plots exported to", paths$gls_spatial, "\n")

# ----------------------------------------------------------------------------
# Bubble maps ontogeny × trait (size ∝ ont), one per species
# ----------------------------------------------------------------------------

for (sp in unique(df$species)) {
  df_sp <- df |> dplyr::filter(species == sp)
  if (nrow(df_sp) == 0) next
  
  export_dir_sp <- file.path(paths$bubble_maps, sp)
  dir.create(export_dir_sp, recursive = TRUE, showWarnings = FALSE)
  
  cat("  → Bubble map species:", sp, "(", nrow(df_sp), "individuals)\n")
  
  plot_ont_mechanical_maps(
    df            = df_sp,
    responses     = responses,
    species_pal   = species_pal,
    mc_centers    = mc,
    topo_by_site  = topo_by_site,
    wetland_zones = wetland_zones,
    facet_site    = TRUE,
    size_var      = "ont",
    pt_size_range = c(2, 8),
    export_dir    = export_dir_sp,
    dpi           = 600
  )
}

# ----------------------------------------------------------------------------
# R² decomposition (distance vs ontogeny)
# ----------------------------------------------------------------------------

plot_r2_decomposition(
  disentangling_results = disentangling_results,
  species_pal            = species_pal,
  export_dir             = paths$r2_decomposition,
  dpi                    = 300
)

cat("\n[OK] Full pipeline complete.\n")