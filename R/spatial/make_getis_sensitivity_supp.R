# ============================================================================
# make_getis_sensitivity_supp.R  —  STANDALONE SUPPLEMENTARY GENERATOR
# ----------------------------------------------------------------------------
# Regenerates the SUPPLEMENTARY material for the Getis-Ord analysis in one run,
# WITHOUT running main_spatial.R and WITHOUT the DEM download (maps only). It
# reuses the enclosure radius r = sqrt(A/pi) as the a-priori local scale and
# compares the Getis-Ord Gi* clustering across the bounded, paper-coherent
# candidate matrices (Ord & Getis 1995: local statistics require n >> m).
#
# OUTPUTS (written to Out/spatial_lmer/):
#   getis_bounded_comparison.csv          Gi* hot/cold/perm counts per matrix
#   SPATIAL_GETIS_SENSITIVITY_SUPP.docx   Table S1 (neighbourhood audit) + S2
#   getis_FWER_topo_binary_{points,summary}.csv   (if EXPORT_FWER = TRUE)
#
# USAGE:  open R.Rproj in RStudio, then  source("R/spatial/make_getis_sensitivity_supp.R")
#         (here() resolves the project root; no setwd needed).
#
# Candidate set (all bounded / distance-based / enclosure-scaled):
#   topo_binary  binary band at r        (Getis & Ord 1992, original statistic)
#   topo         inverse-distance band at r   (Ord & Getis 1995, Example 4.4)
#   min_conn1    minimum-connected graph, 1/d  (connectivity-guaranteed)
#   min_conn2    minimum-connected graph, 1/d2
# Complete-graph matrices (inv_dist*, expdecay_*) and gb-MEM graphs are excluded:
# they have m ~ n and drive Gi* toward the global Moran statistic.
# ============================================================================

suppressPackageStartupMessages({
  library(here); library(tidyverse); library(readxl); library(janitor)
  library(sf); library(spdep); library(stringr); library(igraph)
  library(flextable); library(officer)
})

source(here("R", "spatial", "prep_data_spatial.R"))
source(here("R", "spatial", "spatial_model.R"))
source(here("R", "spatial", "spatial_figures.R"))
source(here("R", "spatial", "test_getis_sensitivity.R"))
set.seed(123)

EXPORT_FWER <- TRUE     # also (re)generate the FWER (Sidak) supplementary CSVs

xls_file <- here("Data", "2026-02-10 Biomechanics data.xlsx")
xls_rd   <- here("Data", "2026-04-09 RD centers_enclosures.xlsx")
out_dir  <- here("Out", "spatial_lmer")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- data (minimal: no DEM / topo layers / wetland) ------------------------
df <- prepare_data(xls_file, scale_deformation = FALSE, aggregate_replicates = TRUE)
df <- df %>% mutate(species = as.character(species),
                    species = if_else(species == "sp. X (rodriguesii?)", "sp.X", species))
df <- df[df[["base_id"]] != "NOUR_2023", ]
df <- add_ont(df)
mc <- mc_centers(df = df, site = c("MC87", "NOUR", "GALB"),
                 lon = c(-52.086183986, -52.671464832, -53.292717237),
                 lat = c(  4.057157649,   4.079122928,   3.595974071))
df <- add_xy_coordinates(df)
df <- add_distance_to_centers(df = df, centers_m = mc)
df$ring_ditch_enclosure <- ifelse(is.na(df$ring_ditch_enclosure),
                                  "within enclosure", df$ring_ditch_enclosure)
df <- df %>% filter(species != "oleracea", species != "sp.X",
                    !(species == "paramaca" & site == "GALB"))

responses <- c("ultimate_tensile_strength", "maximum_strain",
               "young_modulus", "density", "specific_modulus")
topo_thresholds <- compute_enclosure_radius(xls_rd)

# ---- coords / distance matrices by species x site --------------------------
cdf <- df %>% group_by(species, site) %>% summarise(n = n(), .groups = "drop") %>%
  filter(n >= 5, species != "sp.X")
coords_by_species_site <- list(); dist_by_species_site <- list()
for (sp in unique(cdf$species)) for (st in unique(cdf$site)) {
  d2 <- df[df$species == sp & df$site == st, ]; if (nrow(d2) < 2) next
  key <- paste(sp, st, sep = "_")
  cs <- build_coords_by_site(d2); cd <- cs[[as.character(st)]]
  if (is.null(cd) || nrow(cd) < 2) next
  coords_by_species_site[[key]] <- cd
  dist_by_species_site[[key]]   <- build_distance_matrices(list(cd))[[1]]
}
valid_keys <- names(coords_by_species_site)[sapply(coords_by_species_site, nrow) >= 5]

# ---- bounded build_swm dispatcher (mirror of main, + binary band) ----------
build_swm <- function(type, dist_by_site, coords_by_site, thresholds_by_site = NULL) {
  if (type %in% c("min_conn1", "min_conn2"))
    return(switch(type,
      min_conn1 = build_weights_minimal_connected(coords_by_site, power = 1),
      min_conn2 = build_weights_minimal_connected(coords_by_site, power = 2)))
  power <- if (type == "topo_binary") 0 else 1   # power 0 = binary band (G&O 1992)
  out <- lapply(names(dist_by_site), function(key) {
    D <- dist_by_site[[key]]; s <- .parse_key(key)$site
    thr <- thresholds_by_site$spatial_threshold_m[thresholds_by_site$site == s]
    if (length(thr) != 1 || is.na(thr)) return(NULL)
    build_weights_inverse_distance(
      setNames(list(D), s),
      thresholds_by_site = data.frame(site = s, spatial_threshold_m = thr),
      site_col = "site", power = power, use_threshold = TRUE)[[1]]
  })
  names(out) <- names(dist_by_site); out
}

matrices <- c("topo_binary", "topo", "min_conn1", "min_conn2")

# ---- neighbourhood diagnostics (criteria audit: n >> m, isolates) ----------
neigh_df <- dplyr::bind_rows(lapply(matrices, function(mx) {
  swm <- build_swm(mx, dist_by_species_site, coords_by_species_site,
                   topo_thresholds)[valid_keys]
  d <- swm_neighbourhood_diag(swm, valid_keys); d$matrix <- mx; d
}))

# ---- Gi* comparison over the bounded set -----------------------------------
cmp <- run_getis_matrix_comparison(
  df, valid_keys, responses,
  dist_by_site = dist_by_species_site, coords_by_site = coords_by_species_site,
  thresholds_by_site = topo_thresholds, matrices = matrices, nsim = 999)
write.csv(cmp, file.path(out_dir, "getis_bounded_comparison.csv"), row.names = FALSE)

# ---- Supplementary Word tables (S1 audit + S2 robustness) ------------------
export_getis_sensitivity_word(cmp, neigh_df, export_dir = out_dir, matrices = matrices)

# ---- optional: FWER (Sidak) supplementary CSVs for the active matrix -------
if (EXPORT_FWER) {
  swm_tb <- build_swm("topo_binary", dist_by_species_site,
                      coords_by_species_site, topo_thresholds)
  getis_tb <- run_getis_ord(df, valid_keys, responses, swm_tb, swm_tb, nsim = 999)
  export_getis_fwer_supp(getis_tb, export_dir = out_dir,
                         alpha = 0.05, matrix_lab = "topo_binary")
}

cat("\n[DONE] Supplementary Getis material written to", out_dir, "\n")
