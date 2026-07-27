# ============================================================================
# test_getis_sensitivity.R  —  EXPERIMENTAL / TEST (not sourced by main_spatial.R)
# ----------------------------------------------------------------------------
# Sensitivity analysis of the Getis-Ord Gi* hotspot detection to the SWM
# distance threshold, for the "perturbation zone around the ring-ditch (MC)"
# hypothesis.
#
# RATIONALE
#   The active Getis-Ord matrix is `topo` (inverse-distance weights, hard cutoff
#   at the enclosure radius). The radius is the natural scale of the hypothesised
#   feature, but its exact value is uncertain, so we do NOT trust a single
#   threshold: we rebuild `topo` for a range of thresholds d = m x r (m in
#   {0.5, 0.75, 1, 1.5, 2}) and check that the hotspot signal is STABLE.
#
#   r = equivalent-area radius of the enclosure, sqrt(area / pi), from the RD
#   enclosure POLYGON — computed by compute_enclosure_radius() (defined in
#   prep_data_spatial.R, sourced by main_spatial.R).
#
# OUTPUT (per species x site x response x multiplier)
#   d_thresh_m       threshold used (m x r)
#   nb_min / nb_med  neighbour-count distribution at that threshold
#   n_iso            points with ZERO neighbours (band too small for the site)
#   n_sig/hot/cold   Gi* significant points (permutation p < 0.05)
#   n_within_sig     within-enclosure points flagged significant
#   prop_within_sig  fraction of the enclosure flagged  <- the key stability metric
#   max_absZ         strongest local |Z|
#
# REQUIRES main_spatial.R to have been RUN first (uses build_swm, run_getis_ord,
# .parse_key, and the objects dist_by_species_site / coords_by_species_site /
# df / valid_keys / responses) + readxl, sf, dplyr, ggplot2.
# ============================================================================

# compute_enclosure_radius() is defined in prep_data_spatial.R (sourced by
# main_spatial.R). It returns data.frame(site, r_eqarea_m, spatial_threshold_m);
# run_getis_sensitivity() below uses the r_eqarea_m column as the base radius r.

# ----------------------------------------------------------------------------
# Sensitivity of Gi* to the topo threshold d = multiplier x r.
# ----------------------------------------------------------------------------
run_getis_sensitivity <- function(df, valid_keys, responses,
                                  dist_by_site, coords_by_site, radii,
                                  multipliers   = c(0.5, 0.75, 1, 1.5, 2),
                                  enclosure_col = "ring_ditch_enclosure",
                                  within_value  = "within enclosure",
                                  nsim          = 999) {

  # within-enclosure flag, keyed by (species, site, X_m, Y_m)
  encl <- df |>
    dplyr::transmute(species, site, X_m, Y_m,
                     within = .data[[enclosure_col]] == within_value)
  encl$within[is.na(encl$within)] <- FALSE

  out <- list()

  for (m in multipliers) {

    thr_df <- data.frame(site = radii$site,
                         spatial_threshold_m = m * radii$r_eqarea_m)

    topo_m <- build_swm("topo", dist_by_site, coords_by_site,
                        thresholds_by_site = thr_df)[valid_keys]

    gi <- run_getis_ord(df, valid_keys, responses,
                        listw_by_key      = topo_m,
                        listw_star_by_key = topo_m,
                        nsim = nsim)
    if (nrow(gi) == 0) { cat(sprintf("[!] mult %.2f: no Gi* output\n", m)); next }

    # neighbour-count / isolate diagnostics (per key, response-independent)
    nb_tbl <- dplyr::bind_rows(lapply(valid_keys, function(key) {
      D <- dist_by_site[[key]]
      p <- .parse_key(key); st <- p$site
      thr <- m * radii$r_eqarea_m[radii$site == st]
      if (is.null(D) || length(thr) != 1 || is.na(thr)) return(NULL)
      cnt <- rowSums(D <= thr & D != 0)
      data.frame(species = p$species, site = st,
                 nb_min = min(cnt), nb_med = stats::median(cnt),
                 n_iso  = sum(cnt == 0))
    }))

    agg <- gi |>
      dplyr::left_join(encl, by = c("species", "site", "X_m", "Y_m")) |>
      dplyr::group_by(species, site, response) |>
      dplyr::summarise(
        n            = dplyr::n(),
        n_within     = sum(within, na.rm = TRUE),
        n_sig        = sum(Gistar_P < 0.05, na.rm = TRUE),
        n_hot        = sum(Gistar_P < 0.05 & Gistar_Z > 0, na.rm = TRUE),
        n_cold       = sum(Gistar_P < 0.05 & Gistar_Z < 0, na.rm = TRUE),
        n_within_sig = sum(within & Gistar_P < 0.05, na.rm = TRUE),
        max_absZ     = round(max(abs(Gistar_Z), na.rm = TRUE), 2),
        .groups = "drop") |>
      dplyr::mutate(
        prop_within_sig = ifelse(n_within > 0,
                                 round(n_within_sig / n_within, 3), NA_real_),
        mult       = m,
        d_thresh_m = round(m * radii$r_eqarea_m[match(site, radii$site)], 1)) |>
      dplyr::left_join(nb_tbl, by = c("species", "site"))

    out[[length(out) + 1]] <- agg
    cat(sprintf("[OK] sensitivity mult = %.2f  (%d rows)\n", m, nrow(agg)))
  }

  res <- dplyr::bind_rows(out)
  dplyr::select(res, species, site, response, mult, d_thresh_m,
                n, n_within, nb_min, nb_med, n_iso,
                n_sig, n_hot, n_cold, n_within_sig, prop_within_sig, max_absZ)
}

# ----------------------------------------------------------------------------
# Figure: stability of the within-enclosure detection across thresholds.
# ----------------------------------------------------------------------------
plot_getis_sensitivity <- function(sens, export_dir = NULL, dpi = 300) {
  stopifnot(requireNamespace("ggplot2", quietly = TRUE))
  sens$grp <- paste(sens$species, sens$site, sep = " @ ")

  p <- ggplot2::ggplot(sens,
         ggplot2::aes(mult, prop_within_sig, colour = grp, group = grp)) +
    ggplot2::geom_line(na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(size = n_iso), na.rm = TRUE, alpha = 0.7) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    ggplot2::facet_wrap(~ response) +
    ggplot2::scale_size_continuous(name = "n isolates", range = c(1, 5)) +
    ggplot2::labs(
      title    = "Getis-Ord Gi* sensitivity to the enclosure-radius threshold",
      subtitle = "Dashed line = d = r (equivalent-area radius). Stable curves = robust hotspot.",
      x = "threshold multiplier  d / r", y = "fraction of enclosure flagged (Gi* p < 0.05)",
      colour = "species @ site") +
    ggplot2::theme_bw()

  if (!is.null(export_dir)) {
    if (!dir.exists(export_dir)) dir.create(export_dir, recursive = TRUE)
    ggplot2::ggsave(file.path(export_dir, "getis_sensitivity.png"),
                    p, width = 11, height = 7, dpi = dpi)
  }
  p
}
