# spatial_figures.R ---------------------------------------------------------------
#
# -----------------------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(sjPlot)
library(spdep)
library(ggpattern)
library(ggnewscale)

# ============================================================================
# CONSTANTE GLOBALE — labels des variables réponses
# ============================================================================

RESPONSE_LABELS <- c(
  "ultimate_tensile_strength" = "UTS",
  "maximum_strain"       = "εmax ",
  "young_modulus"             = "Ey",
  "density"                   = "ρ",
  "specific_modulus"          = "E'" 
)

RESPONSE_LABELS_LONG <- c(
  "ultimate_tensile_strength" = "Ultimate Tensile Strength (UTS, MPa)",
  "maximum_strain"       = "maximum strain (εmax , %)",
  "young_modulus"             = "Young's modulus (Ey, MPa)",
  "density"                   = "Density (ρ, kg·m⁻³)",
  "specific_modulus"          = "Specific modulus (E', MPa·m³·kg⁻¹)")

# Version ASCII-safe (sans caractères Unicode : ε, ρ, ', ×) — utilisée pour
# les exports CSV, où certains outils (Excel notamment) gèrent mal l'UTF-8.
RESPONSE_LABELS_ASCII <- c(
  "ultimate_tensile_strength" = "UTS",
  "maximum_strain"            = "emax",
  "young_modulus"             = "Ey",
  "density"                   = "density",
  "specific_modulus"          = "Espec"
)

# ============================================================================
# HELPERS INTERNES
# ============================================================================
# ============================================================================
# .add_wetland_layer — glyphe légende via override.aes propre
# ============================================================================
.add_wetland_layer <- function(zone_sf, use_sf = FALSE, order = 5) {
  
  wetland_color   <- "#5BA4D4"
  pattern_density <- 0.1
  pattern_spacing <- 0.01
  
  # Couche réelle avec pattern — jamais dans la légende
  if (use_sf) {
    geom_layer <- ggpattern::geom_sf_pattern(
      data            = zone_sf,
      pattern         = "stripe",
      pattern_colour  = wetland_color,
      pattern_fill    = wetland_color,
      pattern_density = pattern_density,
      pattern_spacing = pattern_spacing,
      pattern_angle   = 45,
      fill            = scales::alpha(wetland_color, 0.15),
      colour          = NA,
      inherit.aes     = FALSE,
      show.legend     = FALSE
    )
  } else {
    coords  <- sf::st_coordinates(zone_sf)
    zone_df <- data.frame(
      X_m   = coords[, "X"],
      Y_m   = coords[, "Y"],
      group = coords[, "L2"]
    )
    geom_layer <- ggpattern::geom_polygon_pattern(
      data            = zone_df,
      mapping         = ggplot2::aes(x = X_m, y = Y_m, group = group),
      pattern         = "stripe",
      pattern_colour  = wetland_color,
      pattern_fill    = wetland_color,
      pattern_density = pattern_density,
      pattern_spacing = pattern_spacing,
      pattern_angle   = 45,
      fill            = scales::alpha(wetland_color, 0.15),
      colour          = NA,
      inherit.aes     = FALSE,
      show.legend     = FALSE
    )
  }
  
  dummy_layer <- ggplot2::geom_point(
    data    = data.frame(
      X_m  = NA_real_,
      Y_m  = NA_real_,
      .wl  = "Wetland"
    ),
    mapping = ggplot2::aes(
      x        = X_m,
      y        = Y_m,
      fill     = .wl        # ← fill pour geom_point shape=22
    ),
    shape       = 22,
    size        = 0,        # invisible sur la carte
    colour      = NA,
    na.rm       = TRUE,
    inherit.aes = FALSE,
    show.legend = TRUE
  )
  
  # scale sur fill (plus linetype)
  fill_scale <- ggplot2::scale_fill_manual(
    name   = NULL,
    values = c("Wetland" = scales::alpha(wetland_color, 0.20)),
    guide  = ggplot2::guide_legend(
      order        = order,
      override.aes = list(
        fill      = scales::alpha(wetland_color, 0.20),
        colour    = wetland_color,
        linewidth = 1.0,
        linetype  = "solid",
        size      = 4,
        shape     = 22
      )
    )
  )
  
  # ← retourner fill_scale (cohérent avec les appelants qui font wl$fill_scale)
  list(geom = geom_layer, dummy = dummy_layer, fill_scale = fill_scale)
} 

# ----------------------------------------------------------------------------
# .add_rd_enclosure_layers
# FIX : utilise geom_path (mode coord_fixed) pour cohérence avec les cartes
#       brutes, et un scale_colour_manual avec la bonne clé nommée.
# ----------------------------------------------------------------------------
.add_rd_enclosure_layers <- function(rd_line_sf, crs_out = 32622, order = 2,
                                     use_sf = FALSE) {
  if (is.null(rd_line_sf)) {
    return(list(geom = NULL, colour_scale = NULL, linetype_scale = NULL))
  }
  
  rd_utm <- sf::st_transform(rd_line_sf, crs = crs_out)
  
  if (use_sf) {
    # Pour les cartes coord_sf (Getis-Ord, etc.)
    geom_layer <- ggplot2::geom_sf(
      data    = rd_utm,
      mapping = ggplot2::aes(colour   = "Ring ditch enclosure",
                             linetype = "Ring ditch enclosure"),
      linewidth   = 0.8,
      fill        = NA,
      inherit.aes = FALSE,
      show.legend = TRUE
    )
  } else {
    # Pour les cartes coord_fixed (raw maps)
    rd_coords <- sf::st_coordinates(rd_utm)
    rd_df     <- data.frame(
      X_m = rd_coords[, "X"],
      Y_m = rd_coords[, "Y"],
      seg = rd_coords[, "L1"]
    )
    geom_layer <- ggplot2::geom_path(
      data    = rd_df,
      mapping = ggplot2::aes(x = X_m, y = Y_m, group = seg,
                             colour   = "Ring ditch enclosure",
                             linetype = "Ring ditch enclosure"),
      linewidth   = 0.8,
      inherit.aes = FALSE,
      show.legend = TRUE,
      key_glyph   = "path"
    )
  }
  
  # FIX : la clé du vecteur values DOIT correspondre à la valeur dans aes()
  colour_scale <- ggplot2::scale_colour_manual(
    name   = NULL,
    values = c("Ring ditch enclosure" = "red"),
    guide  = ggplot2::guide_legend(
      order        = order,
      override.aes = list(
        linetype  = "dashed",
        linewidth = 0.8,
        shape     = NA_real_,
        fill      = NA_character_
      )
    )
  )
  
  linetype_scale <- ggplot2::scale_linetype_manual(
    name   = NULL,
    values = c("Ring ditch enclosure" = "dashed"),
    guide  = "none"
  )
  
  list(geom = geom_layer,
       colour_scale   = colour_scale,
       linetype_scale = linetype_scale)
}

# ============================================================================
# .add_rd_center_layers — FIX couleur dans aes() pour légende propre
# ============================================================================
.add_rd_center_layers <- function(mc_centers, site_key, order = 4) {
  centers_df <- dplyr::filter(mc_centers, site == site_key)
  if (nrow(centers_df) == 0) return(list(geom = NULL, scale = NULL))
  
  # colour ET shape dans aes() — seul moyen de contrôler les deux dans la légende
  geom_layer <- ggplot2::geom_point(
    data    = centers_df,
    mapping = ggplot2::aes(
      x      = X_m,
      y      = Y_m,
      shape  = "Ring ditch center",
      colour = "Ring ditch center"    # ← dans aes() pour légende
    ),
    size        = 3,
    stroke      = 2,
    inherit.aes = FALSE,
    show.legend = TRUE
  )
  
  # scale_shape_manual pour le center — colour via override.aes
  shape_scale <- ggplot2::scale_shape_manual(
    name   = NULL,
    values = c("Ring ditch center" = 4),
    guide  = ggplot2::guide_legend(
      order        = order,
      override.aes = list(
        colour    = "red",
        fill      = NA,
        size      = 4,
        stroke    = 2,
        linetype  = 0,
        linewidth = 0
      )
    )
  )
  
  # scale_colour_manual dédiée — à ajouter après new_scale("colour")
  colour_scale <- ggplot2::scale_colour_manual(
    name   = NULL,
    values = c("Ring ditch center" = "red"),
    guide  = "none"   # shape_scale porte déjà la légende
  )
  
  list(geom = geom_layer, shape_scale = shape_scale, colour_scale = colour_scale)
}

# ============================================================================
# .add_scale_bar_sf
# Scale bar sobre (style ticks) pour cartes en coord_sf (WGS84 / UTM)
# ============================================================================
.add_scale_bar_sf <- function(bbox_sf,
                              length_km    = 0.2,
                              crs_map      = 32622,
                              pad_x_frac   = 0.05,
                              pad_y_frac   = 0.05,
                              tick_h_frac  = 0.015,
                              text_size    = 2.8,
                              line_lwd     = 0.8,
                              colour       = "black") {
  
  # bbox en UTM pour travailler en mètres
  bb <- sf::st_bbox(bbox_sf)
  
  dx <- as.numeric(bb["xmax"] - bb["xmin"])
  dy <- as.numeric(bb["ymax"] - bb["ymin"])
  
  length_m <- length_km * 1000
  tick_h   <- tick_h_frac * dy
  
  x_end   <- bb["xmax"] - pad_x_frac * dx
  x_start <- x_end - length_m
  y_base  <- bb["ymin"] + pad_y_frac * dy
  
  ticks <- c(x_start,
             x_start + length_m / 2,
             x_end)
  
  labels_txt <- c("0",
                  paste0(length_km / 2 * 1000, " m"),
                  paste0(length_km * 1000,     " m"))
  
  # Ligne principale
  bar_line <- ggplot2::geom_segment(
    data = data.frame(x = x_start, xend = x_end,
                      y = y_base,  yend = y_base),
    ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
    colour      = colour,
    linewidth   = line_lwd,
    inherit.aes = FALSE
  )
  
  # Ticks verticaux
  tick_segs <- do.call(rbind, lapply(ticks, function(xt) {
    data.frame(x = xt, xend = xt,
               y = y_base - tick_h,
               yend = y_base + tick_h)
  }))
  
  tick_lines <- ggplot2::geom_segment(
    data = tick_segs,
    ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
    colour      = colour,
    linewidth   = line_lwd,
    inherit.aes = FALSE
  )
  
  # Labels
  label_df <- data.frame(
    x     = ticks,
    y     = y_base - tick_h * 3.5,
    label = labels_txt
  )
  
  tick_labels <- ggplot2::geom_text(
    data    = label_df,
    ggplot2::aes(x = x, y = y, label = label),
    size        = text_size,
    colour      = colour,
    hjust       = 0.5,
    vjust       = 1,
    inherit.aes = FALSE
  )
  
  list(bar_line, tick_lines, tick_labels)
}
# ----------------------------------------------------------------------------
# 1. Tableau Moran I par catégorie de matrice
# ----------------------------------------------------------------------------
table_moran_by_category <- function(moran_df,
                                    p_col        = "P_mc",
                                    alpha        = 0.05,
                                    digits       = 3,
                                    signif_only  = FALSE,
                                    filter_matrix = NULL) {
  
  stopifnot(is.data.frame(moran_df))
  stopifnot(all(c("Matrix", "Moran_I", "site", "response", "species", p_col) %in% names(moran_df)))
  
  response_labels <- c(
    "ultimate_tensile_strength" = "UTS",
    "maximum_strain"       = "εmax ",
    "young_modulus"             = "Ey",
    "density"                   = "ρ",
    "specific_modulus"          = "E'"
  )
  
  df_tab <- moran_df |>
    dplyr::mutate(
      Category = .matrix_category(Matrix),
      response = dplyr::recode(response, !!!response_labels),
      Signif   = ifelse(.data[[p_col]] < alpha, "✓", "")
    ) |>
    dplyr::select(species, site, response, Category, Matrix,
                  Moran_I, P_norm, P_rand, P_mc, Signif) |>
    dplyr::arrange(species, Category, response, site, Matrix)
  
  if (!is.null(filter_matrix)) {
    df_tab <- df_tab |> dplyr::filter(Matrix %in% filter_matrix)
  }
  
  if (signif_only) {
    df_tab <- df_tab |> dplyr::filter(Signif == "✓")
  }
  
  sj_table <- sjPlot::tab_df(
    df_tab,
    title = paste0(
      "Autocorrélation spatiale (I de Moran)",
      if (!is.null(filter_matrix)) paste0(" — matrice ", paste(filter_matrix, collapse = ", ")) else " — par catégorie",
      if (signif_only) " — résultats significatifs uniquement" else ""
    ),
    digits         = digits,
    show.rownames  = FALSE,
    alternate.rows = TRUE,
    collapse.cells = TRUE
  )
  
  return(list(data = df_tab, table = sj_table))
}


build_topo_layers <- function(zone_poly,
                              rd_line_sf     = NULL,
                              z              = 14,
                              interval_minor = 10,
                              interval_major = 25,
                              col_minor      = "grey65",
                              col_major      = "grey30",
                              lwd_minor      = 0.20,
                              lwd_major      = 0.30,
                              crs_out        = 32622) {
  
  if (!requireNamespace("ggpattern", quietly = TRUE))
    stop("ggpattern requis : install.packages('ggpattern')")
  if (!requireNamespace("elevatr", quietly = TRUE)) stop("elevatr requis")
  if (!requireNamespace("terra",   quietly = TRUE)) stop("terra requis")
  if (!requireNamespace("sf",      quietly = TRUE)) stop("sf requis")
  
  bb        <- sf::st_bbox(sf::st_transform(zone_poly, 4326))
  zone_rect <- sf::st_sf(geometry = sf::st_as_sfc(bb), crs = 4326)
  
  mnt_raw  <- elevatr::get_elev_raster(zone_rect, z = z, src = "aws")
  mnt      <- terra::rast(mnt_raw)
  
  if (is.na(terra::crs(mnt)) ||
      !grepl("4326", terra::crs(mnt, describe = TRUE)$code))
    mnt <- terra::project(mnt, "EPSG:4326")
  
  mnt_crop <- terra::crop(mnt, terra::ext(bb["xmin"], bb["xmax"],
                                          bb["ymin"], bb["ymax"]))
  
  if (all(is.na(terra::values(mnt_crop)))) {
    warning("Raster MNT vide")
    return(list(layers = list(), layers_path = list(),
                contours_sf = NULL, contours_df = NULL, rd_line_sf = NULL))
  }
  
  elev_min <- terra::global(mnt_crop, "min", na.rm = TRUE)[1, 1]
  elev_max <- terra::global(mnt_crop, "max", na.rm = TRUE)[1, 1]
  val_min  <- floor(elev_min   / interval_minor) * interval_minor
  val_max  <- ceiling(elev_max / interval_minor) * interval_minor
  niveaux  <- seq(val_min, val_max, by = interval_minor)
  niveaux  <- sort(unique(round(niveaux, 0)))
  
  if (length(niveaux) < 2) {
    warning("Trop peu de niveaux — site plat ?")
    return(list(layers = list(), layers_path = list(),
                contours_sf = NULL, contours_df = NULL, rd_line_sf = NULL))
  }
  
  r_mat  <- terra::as.matrix(mnt_crop, wide = TRUE)
  ext_r  <- terra::ext(mnt_crop)
  x_seq  <- seq(ext_r[1], ext_r[2], length.out = ncol(r_mat))
  y_seq  <- seq(ext_r[4], ext_r[3], length.out = nrow(r_mat))
  y_asc  <- rev(y_seq)
  r_asc  <- r_mat[nrow(r_mat):1, ]
  
  clines <- grDevices::contourLines(
    x = x_seq, y = y_asc, z = t(r_asc), levels = niveaux
  )
  
  if (length(clines) == 0) {
    warning("Aucune courbe de niveau générée")
    return(list(layers = list(), layers_path = list(),
                contours_sf = NULL, contours_df = NULL, rd_line_sf = NULL))
  }
  
  contours_list <- lapply(seq_along(clines), function(i) {
    cl <- clines[[i]]
    data.frame(lon = cl$x, lat = cl$y, elevation = cl$level, line_id = i)
  })
  contours_wgs            <- do.call(rbind, contours_list)
  contours_wgs$elev_round <- round(contours_wgs$elevation, 0)
  contours_wgs$is_major   <- (contours_wgs$elev_round %% interval_major) == 0
  
  pts_sf     <- sf::st_as_sf(contours_wgs, coords = c("lon", "lat"), crs = 4326)
  pts_utm    <- sf::st_transform(pts_sf, crs = crs_out)
  coords_utm <- sf::st_coordinates(pts_utm)
  
  contours_df       <- contours_wgs
  contours_df$X_m   <- coords_utm[, "X"]
  contours_df$Y_m   <- coords_utm[, "Y"]
  
  contours_sf_list <- lapply(unique(contours_df$line_id), function(lid) {
    sub <- contours_df[contours_df$line_id == lid, ]
    if (nrow(sub) < 2) return(NULL)
    sf::st_sf(
      line_id   = lid,
      elevation = sub$elevation[1],
      is_major  = sub$is_major[1],
      geometry  = sf::st_sfc(sf::st_linestring(cbind(sub$X_m, sub$Y_m)), crs = crs_out)
    )
  })
  contours_sf_list <- Filter(Negate(is.null), contours_sf_list)
  contours_sf      <- do.call(rbind, contours_sf_list)
  
  label_df <- contours_df |>
    dplyr::filter(is_major) |>
    dplyr::group_by(line_id, elevation) |>
    dplyr::slice(ceiling(dplyr::n() / 2)) |>
    dplyr::ungroup()
  
  # ── layers_path : topo seule (SANS Ring Ditch — géré séparément)
  layers_path <- list(
    ggplot2::geom_path(
      data    = dplyr::filter(contours_df, !is_major),
      mapping = ggplot2::aes(x = X_m, y = Y_m, group = line_id),
      colour = col_minor, linewidth = lwd_minor, alpha = 0.55, inherit.aes = FALSE
    ),
    ggplot2::geom_path(
      data    = dplyr::filter(contours_df, is_major),
      mapping = ggplot2::aes(x = X_m, y = Y_m, group = line_id),
      colour = col_major, linewidth = lwd_major, alpha = 0.75, inherit.aes = FALSE
    )
  )
  if (nrow(label_df) > 0)
    layers_path <- c(layers_path, list(
      ggplot2::geom_text(
        data    = label_df,
        mapping = ggplot2::aes(x = X_m, y = Y_m, label = round(elevation, 0)),
        size = 2.2, colour = col_major, fontface = "bold",
        check_overlap = TRUE, inherit.aes = FALSE
      )
    ))
  
  # ── layers (sf) : topo seule (SANS Ring Ditch — géré séparément)
  layers_sf <- list(
    ggplot2::geom_sf(
      data      = dplyr::filter(contours_sf, !is_major),
      colour    = col_minor, linewidth = lwd_minor, alpha = 0.55, inherit.aes = FALSE
    ),
    ggplot2::geom_sf(
      data      = dplyr::filter(contours_sf, is_major),
      colour    = col_major, linewidth = lwd_major, alpha = 0.75, inherit.aes = FALSE
    )
  )
  if (nrow(label_df) > 0)
    layers_sf <- c(layers_sf, list(
      ggplot2::geom_text(
        data    = label_df,
        mapping = ggplot2::aes(x = X_m, y = Y_m, label = round(elevation, 0)),
        size = 2.2, colour = col_major, fontface = "bold",
        check_overlap = TRUE, inherit.aes = FALSE
      )
    ))
  
  # rd_line_sf stocké séparément — les fonctions de carte l'ajoutent via
  # .add_rd_enclosure_layers() avec le bon mode (use_sf ou non)
  return(list(
    layers      = layers_sf,
    layers_path = layers_path,
    contours_sf = contours_sf,
    contours_df = contours_df,
    rd_line_sf  = rd_line_sf     # stocké, jamais intégré dans layers/layers_path
  ))
}

# FIX build_all_topo_layers : transmet explicitement tous les paramètres
# au lieu de `...` (qui était silencieusement ignoré)
build_all_topo_layers <- function(site_polys,
                                  xls_rd         = NULL,
                                  rd_sites       = NULL,
                                  z              = 14,
                                  interval_minor = 10,
                                  interval_major = 25,
                                  col_minor      = "grey65",
                                  col_major      = "grey30",
                                  lwd_minor      = 0.20,
                                  lwd_major      = 0.40,
                                  crs_out        = 32622) {
  
  topo_list <- vector("list", length(site_polys))
  names(topo_list) <- names(site_polys)
  
  for (site_name in names(site_polys)) {
    cat("  Téléchargement MNT :", site_name, "... ")
    
    rd_line <- NULL
    if (!is.null(xls_rd) && file.exists(xls_rd)) {
      site_filter <- if (!is.null(rd_sites)) rd_sites[site_name] else site_name
      if (!is.na(site_filter)) {
        rd_raw <- tryCatch(
          readxl::read_excel(xls_rd) |>
            dplyr::filter(Site == site_filter, Type == "RD enclosure polygon") |>
            dplyr::select(
              x = `Longitude X (E) degré décimal WGS84`,
              y = `Latitude Y (N) degré décimal WGS84`
            ),
          error = function(e) NULL
        )
        if (!is.null(rd_raw) && nrow(rd_raw) >= 2) {
          rd_line <- rd_raw |>
            sf::st_as_sf(coords = c("x", "y"), crs = 4326) |>
            dplyr::summarise(do_union = FALSE) |>
            sf::st_cast("LINESTRING")
        }
      }
    }
    
    topo_list[[site_name]] <- tryCatch(
      build_topo_layers(
        zone_poly      = site_polys[[site_name]],
        rd_line_sf     = rd_line,
        z              = z,
        interval_minor = interval_minor,
        interval_major = interval_major,
        col_minor      = col_minor,
        col_major      = col_major,
        lwd_minor      = lwd_minor,
        lwd_major      = lwd_major,
        crs_out        = crs_out
      ),
      error = function(e) {
        warning("Échec MNT pour ", site_name, " : ", conditionMessage(e))
        list(layers = list(), layers_path = list(),
             contours_sf = NULL, contours_df = NULL, rd_line_sf = NULL)
      }
    )
    cat("✅\n")
  }
  return(topo_list)
}

plot_topo_only <- function(topo_by_site,
                           mc_centers    = NULL,
                           wetland_zones = NULL,      # ← NOUVEAU
                           export_dir    = NULL,
                           dpi           = 300) {
  
  if (is.null(topo_by_site) || length(topo_by_site) == 0) {
    warning("Aucune donnée topo fournie")
    return(invisible(NULL))
  }
  
  plots_out <- list()
  
  for (site_name in names(topo_by_site)) {
    
    topo_data   <- topo_by_site[[site_name]]
    contours_df <- topo_data$contours_df
    contours_sf <- topo_data$contours_sf
    
    if (is.null(topo_data$layers_path) || length(topo_data$layers_path) == 0) {
      cat("⚠️ Pas de couches topo pour :", site_name, "\n"); next
    }
    if (is.null(contours_df) || nrow(contours_df) == 0) {
      cat("⚠️ Pas de données de contour pour :", site_name, "\n"); next
    }
    
    has_wetland <- !is.null(wetland_zones) && !is.null(wetland_zones[[site_name]])
    has_rd      <- !is.null(topo_data$rd_line_sf)
    has_center  <- !is.null(mc_centers) &&
      nrow(dplyr::filter(mc_centers, site == site_name)) > 0
    
    # -------------------------------------------------------------------------
    # p_path — version coord_fixed (geom_path)
    # -------------------------------------------------------------------------
    p_path <- ggplot2::ggplot() +
      ggplot2::geom_path(
        data    = dplyr::filter(contours_df, !is_major),
        mapping = ggplot2::aes(x = X_m, y = Y_m, group = line_id),
        colour = "grey65", linewidth = 0.25, alpha = 0.55
      ) +
      ggplot2::geom_path(
        data    = dplyr::filter(contours_df, is_major),
        mapping = ggplot2::aes(x = X_m, y = Y_m, group = line_id),
        colour = "grey30", linewidth = 0.60, alpha = 0.75
      ) +
      ggplot2::geom_text(
        data = contours_df |>
          dplyr::filter(is_major) |>
          dplyr::group_by(line_id, elevation) |>
          dplyr::slice(ceiling(dplyr::n() / 2)) |>
          dplyr::ungroup(),
        mapping = ggplot2::aes(x = X_m, y = Y_m, label = round(elevation, 0)),
        size = 2.5, colour = "grey30", fontface = "bold", check_overlap = TRUE
      )
    
    # Wetland (use_sf = FALSE pour coord_fixed)
    if (has_wetland) {
      wl     <- .add_wetland_layer(wetland_zones[[site_name]], use_sf = FALSE, order = 5)
      p_path <- p_path + wl$geom + wl$dummy + wl$fill_scale
    }
    
    # Ring Ditch Enclosure (use_sf = FALSE pour coord_fixed)
    if (has_rd) {
      if (has_wetland) p_path <- p_path + ggnewscale::new_scale("colour")
      rd     <- .add_rd_enclosure_layers(topo_data$rd_line_sf, use_sf = FALSE, order = 2)
      p_path <- p_path + rd$geom + rd$colour_scale + rd$linetype_scale
    }
    
    # Centre MC
    if (has_center) {
      cs <- dplyr::filter(mc_centers, site == site_name)
      if (has_rd) p_path <- p_path + ggnewscale::new_scale("colour")
      p_path <- p_path +
        ggplot2::geom_point(
          data    = cs,
          mapping = ggplot2::aes(x = X_m, y = Y_m,
                                 shape  = "Ring ditch center",
                                 colour = "Ring ditch center"),
          size = 6, stroke = 2.5, inherit.aes = FALSE, show.legend = TRUE
        ) +
        ggplot2::scale_shape_manual(
          name   = NULL,
          values = c("Ring ditch center" = 4),
          guide  = ggplot2::guide_legend(
            order        = 4,
            override.aes = list(colour = "red", size = 4, stroke = 2,
                                linetype = 0, linewidth = 0)
          )
        ) +
        ggplot2::scale_colour_manual(
          name   = NULL,
          values = c("Ring ditch center" = "red"),
          guide  = "none"
        ) +
        ggplot2::geom_text(
          data    = cs,
          mapping = ggplot2::aes(x = X_m, y = Y_m, label = site),
          vjust = -1.5, size = 4, fontface = "bold", colour = "darkred",
          inherit.aes = FALSE
        )
    }
    
    p_path <- p_path +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title    = paste0("Site : ", site_name, " — Courbes de niveau (10 m / 50 m)"),
        subtitle = paste0(
          "Altitude : [",
          round(min(contours_df$elevation, na.rm = TRUE), 0), " - ",
          round(max(contours_df$elevation, na.rm = TRUE), 0),
          " m] | Courbes maîtresses (50 m) en gras | ✚ = centre MC",
          if (has_rd)      " | --- = Ring Ditch Enclosure" else "",
          if (has_wetland) " | \\\\\\  = Wetland"           else ""
        ),
        x = "X (m, UTM 22N)", y = "Y (m, UTM 22N)"
      ) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
        plot.title       = ggplot2::element_text(face = "bold", size = 14, hjust = 0.5),
        plot.subtitle    = ggplot2::element_text(size = 10, colour = "grey40", hjust = 0.5),
        legend.position  = "right",
        legend.key       = ggplot2::element_rect(fill = "white", colour = NA)
      )
    
    # -------------------------------------------------------------------------
    # p_sf — version coord_sf (geom_sf)
    # -------------------------------------------------------------------------
    if (!is.null(contours_sf) && nrow(contours_sf) > 0) {
      
      p_sf <- ggplot2::ggplot() +
        ggplot2::geom_sf(
          data   = dplyr::filter(contours_sf, !is_major),
          colour = "grey65", linewidth = 0.25, alpha = 0.55
        ) +
        ggplot2::geom_sf(
          data   = dplyr::filter(contours_sf, is_major),
          colour = "grey30", linewidth = 0.60, alpha = 0.75
        ) +
        ggplot2::geom_sf_label(
          data    = dplyr::filter(contours_sf, is_major),
          ggplot2::aes(label = round(elevation, 0)),
          size = 2.5, colour = "grey30",
          fill = scales::alpha("white", 0.7), label.size = 0, check_overlap = TRUE
        )
      
      # Wetland (use_sf = TRUE pour coord_sf)
      if (has_wetland) {
        wl   <- .add_wetland_layer(wetland_zones[[site_name]], use_sf = TRUE, order = 5)
        p_sf <- p_sf + wl$geom + wl$dummy + wl$fill_scale
      }
      
      # Ring Ditch Enclosure (use_sf = TRUE pour coord_sf)
      if (has_rd) {
        if (has_wetland) p_sf <- p_sf + ggnewscale::new_scale("colour")
        rd   <- .add_rd_enclosure_layers(topo_data$rd_line_sf, use_sf = TRUE, order = 2)
        p_sf <- p_sf + rd$geom + rd$colour_scale + rd$linetype_scale
      }
      
      # Centre MC
      if (has_center) {
        cs    <- dplyr::filter(mc_centers, site == site_name)
        cs_sf <- sf::st_as_sf(cs, coords = c("X_m", "Y_m"), crs = 32622)
        if (has_rd) p_sf <- p_sf + ggnewscale::new_scale("colour")
        p_sf  <- p_sf +
          ggplot2::geom_sf(
            data    = cs_sf,
            mapping = ggplot2::aes(shape  = "Ring ditch center",
                                   colour = "Ring ditch center"),
            size = 6, stroke = 2.5, inherit.aes = FALSE, show.legend = TRUE
          ) +
          ggplot2::scale_shape_manual(
            name   = NULL,
            values = c("Ring ditch center" = 4),
            guide  = ggplot2::guide_legend(
              order        = 4,
              override.aes = list(colour = "red", size = 4, stroke = 2,
                                  linetype = 0, linewidth = 0)
            )
          ) +
          ggplot2::scale_colour_manual(
            name   = NULL,
            values = c("Ring ditch center" = "red"),
            guide  = "none"
          ) +
          ggplot2::geom_sf_label(
            data    = cs_sf,
            ggplot2::aes(label = site),
            nudge_y = 30, size = 4, fontface = "bold", colour = "darkred",
            fill = scales::alpha("white", 0.7), label.size = 0
          )
      }
      
      p_sf <- p_sf +
        ggplot2::coord_sf(crs = 32622) +
        ggplot2::labs(
          title    = paste0("Site : ", site_name, " — Courbes de niveau (10 m / 50 m) [sf]"),
          subtitle = paste0(
            "Altitude : [",
            round(min(contours_sf$elevation, na.rm = TRUE), 0), " - ",
            round(max(contours_sf$elevation, na.rm = TRUE), 0), " m]",
            if (has_rd)      " | --- = Ring Ditch Enclosure" else "",
            if (has_wetland) " | \\\\\\  = Wetland"           else ""
          ),
          x = "X (m, UTM 22N)", y = "Y (m, UTM 22N)"
        ) +
        ggplot2::theme_bw(base_size = 12) +
        ggplot2::theme(
          panel.grid.minor = ggplot2::element_blank(),
          plot.title       = ggplot2::element_text(face = "bold", size = 14, hjust = 0.5),
          plot.subtitle    = ggplot2::element_text(size = 10, colour = "grey40", hjust = 0.5),
          legend.position  = "right",
          legend.key       = ggplot2::element_rect(fill = "white", colour = NA)
        )
      
      plots_out[[paste0(site_name, "_sf")]] <- p_sf
      if (!is.null(export_dir)) {
        if (!dir.exists(export_dir))
          dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
        ggplot2::ggsave(
          file.path(export_dir, paste0("topo_only_", site_name, "_sf.png")),
          plot = p_sf, width = 8, height = 8, dpi = dpi
        )
      }
      print(p_sf)
    }
    
    plots_out[[paste0(site_name, "_path")]] <- p_path
    if (!is.null(export_dir)) {
      ggplot2::ggsave(
        file.path(export_dir, paste0("topo_only_", site_name, "_path.png")),
        plot = p_path, width = 8, height = 8, dpi = dpi
      )
    }
    print(p_path)
    cat("✅ Topo site", site_name, "-", nrow(contours_df), "segments\n")
  }
  
  invisible(plots_out)
}

# ----------------------------------------------------------------------------
# build_wetland_zones (inchangé)
# ----------------------------------------------------------------------------

build_wetland_zones <- function(df, buffer_m = 30, crs_out = 32622, min_pts = 3) {
  if (!requireNamespace("sf", quietly = TRUE)) stop("sf requis")
  
  df_ol <- df |> dplyr::filter(species == "oleracea", !is.na(X_m), !is.na(Y_m))
  
  if (nrow(df_ol) == 0) {
    warning("Aucun individu oleracea trouvé dans df — wetland_zones sera vide.")
    return(list())
  }
  
  sites <- unique(df_ol$site)
  zones <- vector("list", length(sites))
  names(zones) <- sites
  
  for (st in sites) {
    pts <- df_ol |> dplyr::filter(site == st)
    if (nrow(pts) < min_pts) {
      cat("⚠️  Site", st, ":", nrow(pts), "oleracea < min_pts (", min_pts, ") — zone ignorée\n")
      zones[[st]] <- NULL
      next
    }
    pts_sf <- sf::st_as_sf(pts, coords = c("X_m", "Y_m"), crs = crs_out)
    hull   <- pts_sf |> dplyr::summarise(do_union = FALSE) |> sf::st_convex_hull()
    zone   <- sf::st_buffer(hull, dist = buffer_m)
    zones[[st]] <- zone
    cat("✅ Zone humide", st, ":", nrow(pts), "oleracea | buffer", buffer_m, "m\n")
  }
  
  return(zones)
}

# ============================================================================
# CARTES BRUTES
# ============================================================================
plot_raw_mechanical_maps <- function(df,
                                     responses,
                                     species_pal,
                                     mc_centers          = NULL,
                                     topo_by_site        = NULL,
                                     wetland_zones       = NULL,
                                     facet_site          = TRUE,
                                     pt_size             = 5,
                                     show_species_border = FALSE,
                                     export_dir          = NULL,
                                     dpi                 = 600) {
  
  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("patchwork requis")
  
  plots_out <- list()
  
  for (resp in responses) {
    if (!resp %in% names(df)) { warning("Variable absente : ", resp); next }
    
    resp_label <- RESPONSE_LABELS_LONG[resp]
    
    df_resp <- df |>
      dplyr::filter(!is.na(.data[[resp]]), !is.na(X_m), !is.na(Y_m)) |>
      dplyr::mutate(val = .data[[resp]], species = as.character(species))
    
    if (nrow(df_resp) == 0) next
    
    val_range  <- range(df_resp$val, na.rm = TRUE)
    midpoint   <- median(df_resp$val, na.rm = TRUE)
    half_range <- max(abs(val_range - midpoint))
    scale_low  <- midpoint - half_range
    scale_high <- midpoint + half_range
    
    sites_present <- sort(unique(df_resp$site))
    
    # ── panneau par site ──────────────────────────────────────────────────
    .raw_map_site_panel <- function(df_site, st) {           # ① plus d'add_legend
      
      has_wetland <- !is.null(wetland_zones) && !is.null(wetland_zones[[st]])
      has_rd      <- !is.null(topo_by_site)  &&
        !is.null(topo_by_site[[st]])          &&
        !is.null(topo_by_site[[st]]$rd_line_sf)
      has_center  <- !is.null(mc_centers) &&
        nrow(dplyr::filter(mc_centers, site == st)) > 0
      
      p <- ggplot2::ggplot()
      
      # Topo
      if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
        for (lyr in topo_by_site[[st]]$layers_path) p <- p + lyr
      
      # Dans .base_panel() et équivalents :
      if (has_wetland) {
        wl <- .add_wetland_layer(wetland_zones[[st]], use_sf = FALSE, order = 5)
        p  <- p + wl$geom + wl$dummy + wl$fill_scale   # fill_scale = colour_scale
      }
      
      if (has_rd) {
        p  <- p + ggnewscale::new_scale("colour")       # ← isole colour wetland vs RD
        rd <- .add_rd_enclosure_layers(topo_by_site[[st]]$rd_line_sf, use_sf = FALSE, order = 2)
        p  <- p + rd$geom + rd$colour_scale + rd$linetype_scale
      }
      
      # ← Nouvelle fill scale pour les points de données
      p <- p + ggnewscale::new_scale("fill")
      
      # Points
      if (show_species_border) {
        p <- p + ggplot2::geom_point(
          data    = df_site,
          mapping = ggplot2::aes(x = X_m, y = Y_m, fill = val, colour = species),
          shape = 21, size = pt_size, stroke = 0.9, alpha = 0.92,
          inherit.aes = FALSE, key_glyph ="point"
        )
      } else {
        p <- p + ggplot2::geom_point(
          data    = df_site,
          mapping = ggplot2::aes(x = X_m, y = Y_m, fill = val),
          shape = 21, colour = "black",
          size = pt_size, stroke = 0.1, alpha = 0.6, inherit.aes = FALSE, key_glyph = "point"
        )
      }
      
      # Scale fill gradient
      p <- p + ggplot2::scale_fill_gradientn(
        colours = c("#2C7BB6", "#ABD9E9", "#FFFFBF", "#FDAE61", "#D7191C"),
        values  = scales::rescale(
          c(scale_low, midpoint - half_range * 0.4, midpoint,
            midpoint + half_range * 0.4, scale_high),
          from = c(scale_low, scale_high)
        ),
        limits  = c(scale_low, scale_high),
        oob     = scales::squish,
        name    = resp_label,
        guide   = ggplot2::guide_colorbar(
          order          = 1,
          barheight      = ggplot2::unit(6, "cm"),
          barwidth       = ggplot2::unit(0.8, "cm"),
          title.position = "top",
          title.hjust    = 0.5
        )
      )
      
      # Centre MC — après new_scale("colour") pour isoler du RD enclosure
      if (has_center) {
        p    <- p + ggnewscale::new_scale("colour")
        mc_l <- .add_rd_center_layers(mc_centers, st, order = 3)
        p    <- p + mc_l$geom + mc_l$shape_scale + mc_l$colour_scale
      }
      
      p <- p +
        ggplot2::coord_fixed() +
        ggplot2::labs(title = st, x = "X (m, UTM 22N)", y = "Y (m, UTM 22N)") +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(
          panel.grid.minor = ggplot2::element_blank(),
          plot.title       = ggplot2::element_text(face = "bold", size = 12, hjust = 0.5),
          legend.position  = "right",
          legend.key.size  = ggplot2::unit(0.8, "cm"),
          legend.box       = "vertical",
          legend.spacing.y = ggplot2::unit(0.2, "cm"),
          legend.key       = ggplot2::element_rect(fill = "white", colour = NA)
        )
      
      return(p)
    }
    # ── fin .raw_map_site_panel ───────────────────────────────────────────
    
    panel_list <- list()
    
    for (st in sites_present) {
      df_site <- df_resp |> dplyr::filter(site == st)
      if (nrow(df_site) == 0) next
      panel_list[[st]] <- .raw_map_site_panel(df_site, st)  # ② plus d'add_legend
    }
    
    if (length(panel_list) == 0) next
    
    fig <- patchwork::wrap_plots(panel_list, nrow = 1) +
      patchwork::plot_layout(guides = "collect",
                             widths = rep(1, length(panel_list))) +
      patchwork::plot_annotation(
        title    = resp_label,
        subtitle = paste0(
          "Raw mechanical data map \u2014 Blue (Low) \u2192 Red (High)",
          if (show_species_border) " | Border = species" else ""
        ),
        theme = ggplot2::theme(
          plot.title    = ggplot2::element_text(face = "bold", size = 14,
                                                hjust = 0.5),
          plot.subtitle = ggplot2::element_text(size = 9, colour = "grey40",
                                                hjust = 0.5)
        )
      )
    
    plots_out[[resp]] <- fig
    
    if (!is.null(export_dir)) {
      if (!dir.exists(export_dir)) dir.create(export_dir, recursive = TRUE)
      ggplot2::ggsave(
        file.path(export_dir, paste0("raw_map_", resp, ".png")),
        plot = fig, width = max(10, length(panel_list) * 5.5), height = 8,
        units = "in", dpi = dpi, bg = "white"
      )
      cat("\u2705 Carte brute sauvegard\u00e9e : raw_map_", resp, ".png\n", sep = "")
    }
    
    print(fig)
  }
  
  invisible(plots_out)
}

# ============================================================================
# GETIS-ORD Z(Gi)
# ============================================================================
# Display labels for the 7 Getis-Ord classes, shared by the Gi and Gi* maps.
# Keys MUST match the class levels produced by run_getis_ord() / gi_pal.
.GI_CLASS_LABELS <- c(
  "Hotspot (p = 0.001)"  = "Hot spot (p < 0.001)",
  "Hotspot (p = 0.01)"   = "Hot spot (p < 0.01)",
  "Hotspot (p = 0.05)"   = "Hot spot (p < 0.05)",
  "N.s"                  = "Not significant",
  "Coldspot (p = 0.05)"  = "Cold spot (p < 0.05)",
  "Coldspot (p = 0.01)"  = "Cold spot (p < 0.01)",
  "Coldspot (p = 0.001)" = "Cold spot (p < 0.001)"
)

plot_getis_map_gi_only <- function(getis_df,
                                   species_key,
                                   site_key,
                                   response_var,
                                   species_pal,
                                   mc_centers    = NULL,
                                   topo_layers   = NULL,
                                   wetland_zones = NULL,
                                   rd_line_sf    = NULL,
                                   alpha         = 0.05,
                                   export_path   = NULL) {
  
  df_plot <- getis_df |>
    dplyr::filter(species == species_key, site == site_key,
                  response == response_var)
  
  if (nrow(df_plot) == 0) return(NULL)
  
  gi_pal <- c(
    "Hotspot (p = 0.001)"  = "#67001F",
    "Hotspot (p = 0.01)"   = "#D6604D",
    "Hotspot (p = 0.05)"   = "#F4A582",
    "N.s"                  = "grey85",
    "Coldspot (p = 0.05)"  = "#92C5DE",
    "Coldspot (p = 0.01)"  = "#2166AC",
    "Coldspot (p = 0.001)" = "#053061"
  )
  
  val_range <- range(df_plot$value, na.rm = TRUE)
  df_plot   <- df_plot |>
    dplyr::mutate(
      pt_size = 2 + 6 * (value - val_range[1]) /
        (diff(val_range) + 1e-9),
      Gi_class = factor(Gi_class, levels = names(gi_pal))
    )
  
  has_wetland <- !is.null(wetland_zones) && !is.null(wetland_zones[[site_key]])
  has_rd      <- !is.null(rd_line_sf)
  has_center  <- !is.null(mc_centers) &&
    nrow(dplyr::filter(mc_centers, site == site_key)) > 0
  
  p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = X_m, y = Y_m))
  
  if (!is.null(topo_layers) && length(topo_layers) > 0)
    for (lyr in topo_layers) p <- p + lyr
  
  if (has_wetland) {
    wl <- .add_wetland_layer(wetland_zones[[site_key]], use_sf = FALSE, order = 5)
    p  <- p + wl$geom + wl$dummy + wl$fill_scale
  }
  if (has_rd) {
    p  <- p + ggnewscale::new_scale("colour")
    rd <- .add_rd_enclosure_layers(rd_line_sf, use_sf = FALSE, order = 2)
    p  <- p + rd$geom + rd$colour_scale + rd$linetype_scale
  }
  
  p <- p + ggnewscale::new_scale("fill")
  
  p <- p +
    ggplot2::geom_point(
      ggplot2::aes(fill = Gi_class, size = pt_size),
      shape = 21, colour = "grey30", stroke = 0.5, alpha = 0.92
    ) +
    ggplot2::scale_fill_manual(
      values = gi_pal,
      limits = names(gi_pal),          # always show the full 7-class legend
      breaks = names(gi_pal),
      labels = .GI_CLASS_LABELS,
      drop   = FALSE, na.value = "grey85",
      name   = "Getis-Ord Gi",
      guide  = ggplot2::guide_legend(
        order        = 1,
        override.aes = list(size = 5.5, shape = 22, colour = "grey30", stroke = 0.4)
      )
    ) +
    ggplot2::scale_size_identity()
  
  if (has_center) {
    centers_df <- dplyr::filter(mc_centers, site == site_key)
    p <- p +
      ggplot2::geom_point(
        data        = centers_df,
        mapping     = ggplot2::aes(x = X_m, y = Y_m,
                                   shape = "Ring ditch center"),
        inherit.aes = FALSE,
        size = 3, stroke = 2, colour = "red", show.legend = TRUE
      ) +
      ggplot2::scale_shape_manual(
        name   = NULL,
        values = c("Ring ditch center" = 4),
        guide  = ggplot2::guide_legend(
          order        = 4,
          override.aes = list(colour = "red", size = 3, stroke = 2,
                              linetype = 0, linewidth = 0)
        )
      )
  }
  
  bbox_sf <- sf::st_bbox(
    sf::st_as_sf(df_plot, coords = c("X_m", "Y_m"), crs = 32622)
  )
  sb <- .add_scale_bar_sf(bbox_sf, length_km = 0.2, crs_map = 32622)
  for (lyr in sb) p <- p + lyr
  
  p <- p +
    ggplot2::coord_sf(crs = 32622) +
    ggplot2::labs(
      title = paste0(stringr::str_to_title(species_key), "  \u00b7  ",
                     site_key, "  \u2014  ", RESPONSE_LABELS[response_var]),
      x = "X (m, UTM 22N)", y = "Y (m, UTM 22N)") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position  = "right",
      legend.key.size  = ggplot2::unit(0.65, "cm"),
      legend.text      = ggplot2::element_text(size = 9.5),
      legend.title     = ggplot2::element_text(size = 10.5, face = "bold"),
      legend.spacing.y = ggplot2::unit(0.15, "cm"),
      plot.title       = ggplot2::element_text(face = "bold", size = 11,
                                               colour = species_pal[species_key])
    ) +
    ggplot2::guides(
      size     = "none",
      colour   = ggplot2::guide_legend(override.aes = list(key_glyph = "path")),
      shape    = ggplot2::guide_legend(override.aes = list(key_glyph = "point")),
      linetype = "none"
    )
  
  fig <- p
  
  if (!is.null(export_path)) {
    ggplot2::ggsave(export_path, plot = fig, width = 7.5, height = 7, dpi = 600)
    cat("\u2705 Getis-Ord Z(Gi) sauvegard\u00e9 :", export_path, "\n")
  }
  
  invisible(fig)
}

# ============================================================================
# plot_getis_map_gistar_only — miroir de plot_getis_map_gi_only, Gi★
# ============================================================================
plot_getis_map_gistar_only <- function(getis_df,
                                       species_key,
                                       site_key,
                                       response_var,
                                       species_pal,
                                       mc_centers    = NULL,
                                       topo_layers   = NULL,
                                       wetland_zones = NULL,
                                       rd_line_sf    = NULL,
                                       alpha         = 0.05,
                                       export_path   = NULL) {
  
  df_plot <- getis_df |>
    dplyr::filter(species == species_key,
                  site     == site_key,
                  response == response_var)
  
  if (nrow(df_plot) == 0) return(NULL)
  
  gi_pal <- c(
    "Hotspot (p = 0.001)"  = "#67001F",
    "Hotspot (p = 0.01)"   = "#D6604D",
    "Hotspot (p = 0.05)"   = "#F4A582",
    "N.s"                  = "grey85",
    "Coldspot (p = 0.05)"  = "#92C5DE",
    "Coldspot (p = 0.01)"  = "#2166AC",
    "Coldspot (p = 0.001)" = "#053061"
  )
  
  val_range <- range(df_plot$value, na.rm = TRUE)
  df_plot   <- df_plot |>
    dplyr::mutate(
      pt_size = 2 + 6 * (value - val_range[1]) /
        (diff(val_range) + 1e-9),
      Gistar_class = factor(Gistar_class, levels = names(gi_pal))
    )
  
  has_wetland <- !is.null(wetland_zones) && !is.null(wetland_zones[[site_key]])
  has_rd      <- !is.null(rd_line_sf)
  has_center  <- !is.null(mc_centers) &&
    nrow(dplyr::filter(mc_centers, site == site_key)) > 0
  
  p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = X_m, y = Y_m))
  
  if (!is.null(topo_layers) && length(topo_layers) > 0)
    for (lyr in topo_layers) p <- p + lyr
  
  if (has_wetland) {
    wl <- .add_wetland_layer(wetland_zones[[site_key]], use_sf = FALSE, order = 5)
    p  <- p + wl$geom + wl$dummy + wl$fill_scale
  }
  
  if (has_rd) {
    p  <- p + ggnewscale::new_scale("colour")
    rd <- .add_rd_enclosure_layers(rd_line_sf, use_sf = FALSE, order = 2)
    p  <- p + rd$geom + rd$colour_scale + rd$linetype_scale
  }
  
  p <- p + ggnewscale::new_scale("fill")
  
  p <- p +
    ggplot2::geom_point(
      ggplot2::aes(fill = Gistar_class, size = pt_size),
      shape = 21, colour = "grey30", stroke = 0.5, alpha = 0.92
    ) +
    ggplot2::scale_fill_manual(
      values   = gi_pal,
      limits   = names(gi_pal),        # always show the full 7-class legend
      breaks   = names(gi_pal),
      labels   = .GI_CLASS_LABELS,
      drop     = FALSE,
      na.value = "grey85",
      name     = "Getis-Ord Gi\u2605",
      guide    = ggplot2::guide_legend(
        order        = 1,
        override.aes = list(size = 5.5, shape = 22, colour = "grey30", stroke = 0.4)
      )
    ) +
    ggplot2::scale_size_identity()
  
  if (has_center) {
    centers_df <- dplyr::filter(mc_centers, site == site_key)
    p <- p +
      ggplot2::geom_point(
        data        = centers_df,
        mapping     = ggplot2::aes(x = X_m, y = Y_m,
                                   shape = "Ring ditch center"),
        inherit.aes = FALSE,
        size = 3, stroke = 2, colour = "red", show.legend = TRUE
      ) +
      ggplot2::scale_shape_manual(
        name   = NULL,
        values = c("Ring ditch center" = 4),
        guide  = ggplot2::guide_legend(
          order        = 4,
          override.aes = list(colour = "red", size = 3, stroke = 2,
                              linetype = 0, linewidth = 0)
        )
      )
  }
  
  bbox_sf <- sf::st_bbox(
    sf::st_as_sf(df_plot, coords = c("X_m", "Y_m"), crs = 32622)
  )
  sb <- .add_scale_bar_sf(bbox_sf, length_km = 0.2, crs_map = 32622)
  for (lyr in sb) p <- p + lyr
  
  p <- p +
    ggplot2::coord_sf(crs = 32622) +
    ggplot2::labs(
      title = paste0(
        stringr::str_to_title(species_key), "  \u00b7  ",
        site_key, "  \u2014  ", RESPONSE_LABELS[response_var]
      ),
      x = "X (m, UTM 22N)",
      y = "Y (m, UTM 22N)"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position  = "right",
      legend.key.size  = ggplot2::unit(0.65, "cm"),
      legend.text      = ggplot2::element_text(size = 9.5),
      legend.title     = ggplot2::element_text(size = 10.5, face = "bold"),
      legend.spacing.y = ggplot2::unit(0.15, "cm"),
      plot.title       = ggplot2::element_text(
        face = "bold", size = 11,
        colour = species_pal[species_key]
      )
    ) +
    ggplot2::guides(
      size     = "none",
      colour   = ggplot2::guide_legend(override.aes = list(key_glyph = "path")),
      shape    = ggplot2::guide_legend(override.aes = list(key_glyph = "point")),
      linetype = "none"
    )
  
  if (!is.null(export_path)) {
    ggplot2::ggsave(export_path, plot = p,
                    width = 7.5, height = 7, dpi = 600)
    cat("\u2705 Getis-Ord Z(Gi\u2605) sauvegard\u00e9 :", export_path, "\n")
  }
  
  invisible(p)
}


# ============================================================================
# plot_all_getis_maps_gi_only
# Wrapper itératif sur plot_getis_map_gi_only
# Signature identique à plot_all_getis_maps_gistar_only
# ============================================================================

plot_all_getis_maps_gi_only <- function(getis_df,
                                        valid_keys,
                                        responses,
                                        species_pal,
                                        mc_centers    = NULL,
                                        topo_by_site  = NULL,
                                        wetland_zones = NULL,
                                        alpha         = 0.05,
                                        export_dir    = NULL,
                                        dpi           = 600) {
  
  plots_out <- list()
  
  for (key in valid_keys) {
    
    parsed <- .parse_key(key)
    sp     <- parsed$species
    st     <- parsed$site
    
    # Layers topo (geom_path, cohérent avec coord_sf car on convertit en sf
    # via layers_path → ici on utilise layers sf pour coord_sf)
    topo_layers <- if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
      topo_by_site[[st]]$layers else NULL
    
    rd_line <- if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
      topo_by_site[[st]]$rd_line_sf else NULL
    
    for (resp in responses) {
      
      # Vérifier que les données Gi existent
      df_check <- dplyr::filter(
        getis_df,
        species  == sp,
        site     == st,
        response == resp,
        !is.na(Gi_Z)               # colonne spécifique Gi (sans auto-voisinage)
      )
      if (nrow(df_check) == 0) next
      
      plot_key <- paste(key, resp, sep = "_")
      exp_path <- if (!is.null(export_dir)) {
        if (!dir.exists(export_dir))
          dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
        file.path(export_dir,
                  paste0("getis_gi_", plot_key, ".png"))
      } else NULL
      
      fig <- plot_getis_map_gi_only(
        getis_df      = getis_df,
        species_key   = sp,
        site_key      = st,
        response_var  = resp,
        species_pal   = species_pal,
        mc_centers    = mc_centers,
        topo_layers   = topo_layers,
        wetland_zones = wetland_zones,
        rd_line_sf    = rd_line,
        alpha         = alpha,
        export_path   = exp_path
      )
      
      if (!is.null(fig)) {
        plots_out[[plot_key]] <- fig
        print(fig)
      }
    }
  }
  
  invisible(plots_out)
}


# ============================================================================
# plot_all_getis_maps_gistar_only
# Wrapper itératif sur plot_getis_map_gistar_only
# Signature identique à plot_all_getis_maps_gi_only
# ============================================================================

plot_all_getis_maps_gistar_only <- function(getis_df,
                                            valid_keys,
                                            responses,
                                            species_pal,
                                            mc_centers    = NULL,
                                            topo_by_site  = NULL,
                                            wetland_zones = NULL,
                                            alpha         = 0.05,
                                            export_dir    = NULL,
                                            dpi           = 600) {
  
  plots_out <- list()
  
  for (key in valid_keys) {
    
    parsed <- .parse_key(key)
    sp     <- parsed$species
    st     <- parsed$site
    
    # Layers topo (geom_path, cohérent avec coord_sf car on convertit en sf
    # via layers_path → ici on utilise layers sf pour coord_sf)
    topo_layers <- if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
      topo_by_site[[st]]$layers else NULL
    
    rd_line <- if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
      topo_by_site[[st]]$rd_line_sf else NULL
    
    for (resp in responses) {
      
      # Vérifier que les données Gi★ existent
      df_check <- dplyr::filter(
        getis_df,
        species  == sp,
        site     == st,
        response == resp,
        !is.na(Gistar_Z)           # colonne spécifique Gi★
      )
      if (nrow(df_check) == 0) next
      
      plot_key <- paste(key, resp, sep = "_")
      exp_path <- if (!is.null(export_dir)) {
        if (!dir.exists(export_dir))
          dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
        file.path(export_dir,
                  paste0("getis_gistar_", plot_key, ".png"))
      } else NULL
      
      fig <- plot_getis_map_gistar_only(
        getis_df      = getis_df,
        species_key   = sp,
        site_key      = st,
        response_var  = resp,
        species_pal   = species_pal,
        mc_centers    = mc_centers,
        topo_layers   = topo_layers,
        wetland_zones = wetland_zones,
        rd_line_sf    = rd_line,
        alpha         = alpha,
        export_path   = exp_path
      )
      
      if (!is.null(fig)) {
        plots_out[[plot_key]] <- fig
        print(fig)
      }
    }
  }
  
  invisible(plots_out)
}




export_moran_tables_png <- function(moran_df, export_dir, p_col = "P_mc",
                                    alpha = 0.05, dpi = 600, digits = 3) {
  
  if (!requireNamespace("sjPlot",    quietly = TRUE)) stop("sjPlot requis")
  if (!requireNamespace("webshot2",  quietly = TRUE)) stop("webshot2 requis")
  if (!requireNamespace("htmltools", quietly = TRUE)) stop("htmltools requis")
  
  if (!dir.exists(export_dir)) dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
  
  response_labels <- c(
    "ultimate_tensile_strength" = "UTS", "maximum_strain" = "εmax",
    "young_modulus" = "Ey",     "density"                   = "ρ",
    "specific_modulus"          = "E'" 
  )
  
  df_tab <- moran_df |>
    dplyr::mutate(
      Variable = dplyr::recode(response, !!!response_labels),
      Espèce   = species, Site = site, Matrice = Matrix,
      I_Moran  = round(Moran_I, digits),
      P_norm   = round(P_norm,  digits),
      P_rand   = round(P_rand,  digits),
      P_MC     = round(.data[[p_col]], digits),
      Signif   = ifelse(.data[[p_col]] < alpha, "✓", "")
    ) |>
    dplyr::select(Espèce, Site, Variable, Matrice,
                  I_Moran, P_norm, P_rand, P_MC, Signif) |>
    dplyr::arrange(Espèce, Site, Variable, Matrice)
  
  df_signif <- df_tab |> dplyr::filter(Signif == "✓")
  
  .save_table_png <- function(df, title_str, filename, dpi) {
    if (nrow(df) == 0) {
      warning("Tableau vide — pas d'export pour : ", filename)
      return(invisible(NULL))
    }
    
    html_obj  <- sjPlot::tab_df(df, title = title_str, digits = digits,
                                show.rownames = FALSE, alternate.rows = TRUE,
                                col.header = c("Espèce", "Site", "Variable", "Matrice",
                                               "I de Moran", "p (normal.)", "p (rand.)",
                                               "p (MC)", "Sig."))
    html_path <- tempfile(fileext = ".html")
    writeLines(html_obj$page.content, html_path)
    png_path  <- file.path(export_dir, filename)
    
    old_timeout <- getOption("chromote.timeout", default = 10)
    options(chromote.timeout = 60)
    on.exit(options(chromote.timeout = old_timeout), add = TRUE)
    
    tryCatch(
      webshot2::webshot(
        url     = html_path,
        file    = png_path,
        zoom    = dpi / 96,
        vwidth  = 1400,
        vheight = 900,
        delay   = 2
      ),
      error = function(e) {
        warning("webshot2 a échoué pour ", filename, " : ", conditionMessage(e),
                "\n  → vérifiez que Chrome/Chromium est installé et accessible.")
      }
    )
    
    unlink(html_path)
    if (file.exists(png_path))
      cat("✅ Tableau PNG exporté :", filename, "(", nrow(df), "lignes,", dpi, "dpi)\n")
    
    invisible(png_path)
  }
  
  .save_table_png(df_tab,    "I de Moran — tableau complet",         "moran_table_complet.png",    dpi)
  .save_table_png(df_signif, "I de Moran — résultats significatifs", "moran_table_significatif.png", dpi)
}
# ============================================================================
# plot_residual_maps — VERSION AMÉLIORÉE
# Panel par réponse, un sous-panneau par site (comme les autres cartes du
# pipeline) : topo, wetland, ring-ditch, centre MC, résidu en fill divergent
# (bleu/rouge), taille ∝ |résidu|, légende collectée, annotation Moran
# optionnelle (résultats de la Partie 6B) directement dans le sous-titre.
# ============================================================================

plot_residual_maps <- function(df,
                               lmm_results,
                               responses,
                               sites,
                               species_pal        = NULL,
                               mc_centers         = NULL,
                               topo_by_site       = NULL,
                               wetland_zones      = NULL,
                               residual_moran_df  = NULL,
                               export_dir,
                               dpi = 600) {
  
  if (!requireNamespace("patchwork", quietly = TRUE)) stop("patchwork requis")
  
  plots_out <- list()
  
  for (resp in responses) {
    
    panel_list <- list()
    
    resid_all <- c()
    for (st in sites) {
      mod <- lmm_results[[paste(st, resp, sep = "_")]]$model
      if (!is.null(mod)) resid_all <- c(resid_all, residuals(mod))
    }
    if (length(resid_all) == 0) next
    lim <- max(abs(resid_all), na.rm = TRUE)
    
    for (st in sites) {
      
      key <- paste(st, resp, sep = "_")
      mod <- lmm_results[[key]]$model
      if (is.null(mod)) next
      
      model_data <- model.frame(mod)
      used_rows  <- as.numeric(rownames(model_data))
      df_used    <- df[used_rows, ]
      
      if (nrow(df_used) != length(residuals(mod))) {
        warning("Mismatch pour ", key, " — skip")
        next
      }
      df_used$residual <- residuals(mod)
      
      if (!all(c("X_m", "Y_m") %in% names(df_used))) {
        warning("Coordonnées manquantes pour ", key, " — skip")
        next
      }
      
      has_wetland <- !is.null(wetland_zones) && !is.null(wetland_zones[[st]])
      has_rd      <- !is.null(topo_by_site) && !is.null(topo_by_site[[st]]) &&
        !is.null(topo_by_site[[st]]$rd_line_sf)
      has_center  <- !is.null(mc_centers) &&
        nrow(dplyr::filter(mc_centers, site == st)) > 0
      
      p <- ggplot2::ggplot()
      
      if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
        for (lyr in topo_by_site[[st]]$layers_path) p <- p + lyr
      
      if (has_wetland) {
        wl <- .add_wetland_layer(wetland_zones[[st]], use_sf = FALSE, order = 5)
        p  <- p + wl$geom + wl$dummy + wl$fill_scale
      }
      
      if (has_rd) {
        p  <- p + ggnewscale::new_scale("colour")
        rd <- .add_rd_enclosure_layers(topo_by_site[[st]]$rd_line_sf, use_sf = FALSE, order = 2)
        p  <- p + rd$geom + rd$colour_scale + rd$linetype_scale
      }
      
      p <- p + ggnewscale::new_scale("fill")
      
      p <- p +
        ggplot2::geom_point(
          data    = df_used,
          mapping = ggplot2::aes(x = X_m, y = Y_m, fill = residual,
                                 size = abs(residual)),
          shape = 21, colour = "grey20", stroke = 0.3, alpha = 0.88,
          inherit.aes = FALSE, key_glyph = "point"
        ) +
        ggplot2::scale_fill_gradient2(
          low = "#2166AC", mid = "white", high = "#B2182B",
          midpoint = 0, limits = c(-lim, lim),
          name  = "Résidu\n(standardisé)",
          guide = ggplot2::guide_colorbar(
            order = 1, barheight = ggplot2::unit(5, "cm"),
            barwidth = ggplot2::unit(0.7, "cm")
          )
        ) +
        ggplot2::scale_size_continuous(range = c(1.2, 6), guide = "none")
      
      if (has_center) {
        p    <- p + ggnewscale::new_scale("colour")
        mc_l <- .add_rd_center_layers(mc_centers, st, order = 3)
        p    <- p + mc_l$geom + mc_l$shape_scale + mc_l$colour_scale
      }
      
      moran_lab <- NULL
      if (!is.null(residual_moran_df)) {
        mr <- residual_moran_df |> dplyr::filter(site == st, response == resp)
        if (nrow(mr) > 0)
          moran_lab <- sprintf("Moran I = %.3f, p = %.4f%s",
                               mr$Moran_I[1], mr$P_value[1],
                               ifelse(mr$SAC_present[1], " \u26a0\ufe0f", ""))
      }
      
      p <- p +
        ggplot2::coord_fixed() +
        ggplot2::labs(
          title    = st,
          subtitle = paste0("n = ", nrow(df_used),
                            if (!is.null(moran_lab)) paste0("  |  ", moran_lab) else "")
        ) +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(
          panel.grid.minor = ggplot2::element_blank(),
          plot.title        = ggplot2::element_text(face = "bold", size = 12, hjust = 0.5),
          plot.subtitle     = ggplot2::element_text(size = 8.5, colour = "grey40", hjust = 0.5),
          legend.position   = "right"
        )
      
      panel_list[[st]] <- p
    }
    
    if (length(panel_list) == 0) next
    
    fig <- patchwork::wrap_plots(panel_list, nrow = 1) +
      patchwork::plot_layout(guides = "collect") +
      patchwork::plot_annotation(
        title    = RESPONSE_LABELS_LONG[resp],
        subtitle = "Résidus du LMM (trait ~ distance_rd + ont + (1|espèce)) \u2014 taille \u221d |résidu|",
        theme = ggplot2::theme(
          plot.title    = ggplot2::element_text(face = "bold", size = 14, hjust = 0.5),
          plot.subtitle = ggplot2::element_text(size = 9, colour = "grey40", hjust = 0.5)
        )
      )
    
    plots_out[[resp]] <- fig
    
    if (!is.null(export_dir)) {
      if (!dir.exists(export_dir)) dir.create(export_dir, recursive = TRUE)
      ggplot2::ggsave(
        file.path(export_dir, paste0("residual_map_", resp, ".png")),
        plot = fig, width = max(10, length(panel_list) * 5), height = 7,
        dpi = dpi, bg = "white"
      )
      cat("\u2705 residual_map_", resp, ".png exporté\n", sep = "")
    }
    
    print(fig)
  }
  
  invisible(plots_out)
}

# ----------------------------------------------------------------------------
# plot_lmm_effects (inchangé)
# ----------------------------------------------------------------------------

plot_lmm_effects <- function(lmm_results,
                             species_pal,
                             alpha      = 0.05,
                             export_dir = NULL,
                             dpi        = 300) {
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 requis")
  
  response_labels <- c(
    "ultimate_tensile_strength" = "UTS",
    "maximum_strain"       = "εmax",
    "young_modulus"             = "Ey",
    "density"                   = "ρ",
    "specific_modulus"          = "E'" 
  )
  
  coef_rows <- lapply(names(lmm_results), function(nm) {
    res      <- lmm_results[[nm]]
    coef     <- res$coef
    zone_row <- coef[grepl("^zone|^dist_sc", coef$term), ]
    if (nrow(zone_row) == 0) return(NULL)
    data.frame(
      species  = res$species,
      response = dplyr::recode(res$response, !!!response_labels),
      estimate = zone_row$estimate[1],
      se       = zone_row$std_error[1],
      p_value  = zone_row$p_value[1],
      icc      = res$icc,
      n        = res$n,
      term     = zone_row$term[1],
      stringsAsFactors = FALSE
    )
  })
  
  coef_df <- dplyr::bind_rows(coef_rows)
  if (nrow(coef_df) == 0) { warning("Aucun coefficient LMM extrait."); return(invisible(NULL)) }
  
  coef_df <- coef_df |>
    dplyr::mutate(
      ci_low  = estimate - 1.96 * se,
      ci_high = estimate + 1.96 * se,
      signif  = p_value < alpha,
      label_p = dplyr::case_when(
        p_value < 0.001 ~ "p < 0.001",
        p_value < 0.01  ~ paste0("p = ", round(p_value, 3)),
        TRUE            ~ paste0("p = ", round(p_value, 2))
      ),
      response = factor(response, levels = c("UTS", "εmax", "Ey", "Density"))
    )
  
  p <- ggplot2::ggplot(
    coef_df,
    ggplot2::aes(x = estimate, y = response, colour = species, shape = signif)
  ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "grey50", linewidth = 0.6) +
    ggplot2::geom_errorbarh(
      ggplot2::aes(xmin = ci_low, xmax = ci_high),
      height = 0.18, linewidth = 0.7, alpha = 0.8
    ) +
    ggplot2::geom_point(size = 3.5, stroke = 1) +
    ggplot2::geom_text(
      ggplot2::aes(x = ci_high + 0.02, label = label_p),
      hjust = 0, size = 2.6, colour = "grey30"
    ) +
    ggplot2::scale_colour_manual(values = species_pal, name = "Espèce") +
    ggplot2::scale_shape_manual(
      values = c("TRUE" = 16, "FALSE" = 1),
      labels = c("TRUE" = paste0("p < ", alpha), "FALSE" = paste0("p ≥ ", alpha)),
      name   = "Significativité"
    ) +
    ggplot2::facet_wrap(~ species, ncol = 1, scales = "free_x") +
    ggplot2::labs(
      title    = "Effet fixe zone (Within MC vs Outside MC)",
      subtitle = paste0(
        "LMM : trait ~ zone + (1 | site) | Variables standardisées",
        " | β > 0 → MC plus élevé"
      ),
      x = "Estimé β (± IC 95 %)",
      y = NULL
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      strip.background   = ggplot2::element_rect(fill = "grey92"),
      strip.text         = ggplot2::element_text(face = "bold"),
      legend.position    = "right",
      plot.title         = ggplot2::element_text(face = "bold", size = 13),
      plot.subtitle      = ggplot2::element_text(size = 9, colour = "grey40")
    )
  
  if (!is.null(export_dir)) {
    fpath <- file.path(export_dir, "lmm_forest_plot_zone.png")
    ggplot2::ggsave(fpath, plot = p,
                    width  = 9,
                    height = 3 * dplyr::n_distinct(coef_df$species),
                    dpi    = dpi, bg = "white")
    cat("✅ Forest plot LMM sauvegardé :", basename(fpath), "\n")
  }
  
  invisible(p)
}



# =============================================================================
# CORRECTION 2 — plot_gls_spatial : scatter plots avec données correctes
#
# Problème : nlme::getData(mod) retourne les données standardisées mais
#            les axes n'étaient pas labellisés comme tels.
#            De plus, getData() peut échouer si le modèle a été estimé
#            dans un environnement différent.
#
# Solution :
#   a) Reconstruire les données depuis df (source de vérité)
#      en filtrant sur site × species et en appliquant le même scale()
#   b) Labelliser explicitement les axes "standardisé (z-score)"
#   c) Ajouter une annotation rappelant que les valeurs sont centrées-réduites
# =============================================================================

# ----------------------------------------------------------------------------
# Remplacement du bloc "Scatter plots" dans plot_gls_spatial()
# Localisation : section "2. SCATTER PLOTS trait ~ distance_rd avec droite GLS"
# ----------------------------------------------------------------------------

.build_scatter_gls <- function(gls_results,
                               gls_summary,
                               df,               # ← NOUVEAU : df brut transmis
                               species_pal,
                               export_dir,
                               alpha,
                               resp_labels,
                               ont_col = "ont") {
  
  sites_present     <- unique(gls_summary$site)
  responses_present <- unique(gls_summary$response)
  
  for (st in sites_present) {
    for (resp in responses_present) {
      
      keys_sr <- names(gls_results)[
        sapply(names(gls_results), function(k) {
          r <- gls_results[[k]]
          !is.null(r$site) && !is.null(r$response) &&
            r$site == st && r$response == resp
        })
      ]
      if (length(keys_sr) == 0) next
      
      plot_list <- lapply(keys_sr, function(k) {
        
        r  <- gls_results[[k]]
        sp <- r$species
        
        # ── Reconstruction des données standardisées depuis df (source sûre)
        # Même opération que dans run_gls_spatial : centrage-réduction
        # intra-espèce × site sur les mêmes colonnes
        cols_needed <- c(resp, "distance_rd", ont_col, "X_m", "Y_m",
                         "site", "species")
        cols_ok     <- intersect(cols_needed, names(df))
        
        df_raw <- df |>
          dplyr::filter(site == st, species == sp) |>
          dplyr::select(dplyr::all_of(cols_ok)) |>
          tidyr::drop_na()
        
        if (nrow(df_raw) < r$n * 0.5) {
          # Fallback si reconstruction échoue : utiliser model.frame
          warning("Reconstruction df_raw partielle pour ", k,
                  " — fallback model.frame")
          df_raw <- tryCatch(
            as.data.frame(model.frame(r$model)),
            error = function(e) NULL
          )
          if (is.null(df_raw)) return(NULL)
          # Dans ce cas les données sont déjà standardisées
          already_scaled <- TRUE
        } else {
          already_scaled <- FALSE
        }
        
        # ── Standardisation (si données brutes récupérées depuis df) ──────
        if (!already_scaled) {
          df_raw[[resp]]          <- as.numeric(scale(df_raw[[resp]]))
          df_raw[["distance_rd"]] <- as.numeric(scale(df_raw[["distance_rd"]]))
          if (ont_col %in% names(df_raw))
            df_raw[[ont_col]] <- as.numeric(scale(df_raw[[ont_col]]))
        }
        
        # ── Grille de prédiction ────────────────────────────────────────────
        dist_seq <- seq(
          min(df_raw[["distance_rd"]], na.rm = TRUE),
          max(df_raw[["distance_rd"]], na.rm = TRUE),
          length.out = 80
        )
        
        # Valeur médiane de ont pour la prédiction à ont fixé
        ont_col_nm <- if (ont_col %in% names(df_raw)) ont_col else
          names(df_raw)[grepl("^ont", names(df_raw))][1]
        
        ont_median <- if (!is.na(ont_col_nm) && ont_col_nm %in% names(df_raw))
          median(df_raw[[ont_col_nm]], na.rm = TRUE) else 0
        
        newdat <- data.frame(distance_rd = dist_seq)
        if (!is.na(ont_col_nm)) newdat[[ont_col_nm]] <- ont_median
        
        pred <- tryCatch(
          predict(r$model, newdata = newdat),
          error = function(e) rep(NA_real_, nrow(newdat))
        )
        
        df_pred   <- data.frame(distance_rd = dist_seq, pred = pred)
        resp_lab  <- if (resp %in% names(resp_labels)) resp_labels[[resp]] else resp
        sp_col    <- if (sp %in% names(species_pal)) species_pal[[sp]] else "steelblue"
        
        # ── Infos de significativité pour le subtitle ─────────────────────
        p_use  <- if (!is.na(r$p_perm)) r$p_perm else r$p_param
        signif_label <- if (!is.na(p_use) && p_use < alpha) " ★" else " n.s."
        
        # ← CORRECTION : labels axes explicitement "standardisé (z-score)"
        p <- ggplot2::ggplot(
          df_raw,
          ggplot2::aes(x = distance_rd, y = .data[[resp]])
        ) +
          ggplot2::geom_point(
            colour = sp_col, alpha = 0.55, size = 1.8
          ) +
          ggplot2::geom_line(
            data    = df_pred,
            ggplot2::aes(x = distance_rd, y = pred),
            colour    = sp_col,
            linewidth = 1,
            inherit.aes = FALSE
          ) +
          # ← CORRECTION : annotation rappelant la standardisation
          ggplot2::annotate(
            "text",
            x = Inf, y = Inf,
            label    = "Données centrées-réduites\n(z-score intra-espèce)",
            hjust    = 1.05, vjust = 1.3,
            size     = 2.5,
            colour   = "grey50",
            fontface = "italic"
          ) +
          ggplot2::labs(
            title    = sp,
            subtitle = sprintf(
              "β=%.3f  SE=%.3f  p_perm=%.4f%s\nMoran résiduel: I=%.3f p=%.4f %s | cor=%s%s",
              r$beta_distance,
              r$se_distance,
              ifelse(is.na(r$p_perm), NA, r$p_perm),
              ifelse(!is.na(r$p_perm) && r$p_perm < alpha, " *", ""),
              ifelse(is.na(r$moran_I), NA, r$moran_I),
              ifelse(is.na(r$moran_p), NA, r$moran_p),
              r$moran_flag,
              r$cor_structure,
              # ← CORRECTION : avertissement R² si approximatif
              if (isFALSE(r$r2_decomp_reliable))
                paste0("\nR² approx. (cor≠none) | pseudo-R²=",
                       round(r$r2_gls_pseudo, 3))
              else ""
            ),
            # ← CORRECTION : axes labellisés "standardisé"
            x = "Distance au centre RD (standardisée, z-score)",
            y = paste0(resp_lab, " (standardisé, z-score)")
          ) +
          ggplot2::theme_minimal(base_size = 10) +
          ggplot2::theme(
            plot.title    = ggplot2::element_text(face = "bold", colour = sp_col),
            plot.subtitle = ggplot2::element_text(size = 7.5, colour = "grey40")
          )
        
        p
      })
      
      plot_list <- plot_list[!sapply(plot_list, is.null)]
      if (length(plot_list) == 0) next
      
      n_cols <- min(3, length(plot_list))
      p_grid <- patchwork::wrap_plots(plot_list, ncol = n_cols) +
        patchwork::plot_annotation(
          title    = paste0(st, " — ",
                            if (resp %in% names(resp_labels)) resp_labels[[resp]] else resp),
          # ← CORRECTION : subtitle rappelle la standardisation
          subtitle = paste0(
            "GLS spatial | trait ~ distance_rd + ont | ",
            "Toutes les variables sont des z-scores intra-espèce × site\n",
            "Droite = prédiction GLS à ont fixé à sa médiane"
          ),
          theme = ggplot2::theme(
            plot.title    = ggplot2::element_text(face = "bold", size = 13),
            plot.subtitle = ggplot2::element_text(size = 9, colour = "grey40")
          )
        )
      
      if (!is.null(export_dir)) {
        fname <- paste0("scatter_gls_", st, "_", resp, ".png")
        ggplot2::ggsave(
          file.path(export_dir, fname),
          plot   = p_grid,
          width  = n_cols * 4,
          height = ceiling(length(plot_list) / n_cols) * 4,
          dpi    = 300,
          bg     = "white"
        )
        cat("    →", fname, "\n")
      }
    }
  }
}

# ----------------------------------------------------------------------------
# plot_gls_spatial — VERSION CORRIGÉE
# Modifie uniquement la section scatter ; forest plot et diagnostic inchangés
# Ajoute le paramètre `df` pour la reconstruction des données
# ----------------------------------------------------------------------------

plot_gls_spatial <- function(gls_results,
                             gls_summary,
                             df,                 # ← NOUVEAU paramètre
                             species_pal = NULL,
                             export_dir  = NULL,
                             alpha       = 0.05,
                             ont_col     = "ont") {
  
  if (!requireNamespace("ggplot2",   quietly = TRUE)) stop("ggplot2 requis")
  if (!requireNamespace("patchwork", quietly = TRUE)) stop("patchwork requis")
  
  if (is.null(species_pal)) {
    sp_all      <- unique(gls_summary$species)
    species_pal <- setNames(scales::hue_pal()(length(sp_all)), sp_all)
  }
  
  resp_labels <- c(
    ultimate_tensile_strength = "UTS (MPa)",
    maximum_strain       = "εmax (%)",
    young_modulus             = "Ey (MPa)",
    density                   = "ρ (kg·m⁻³)",
    specific_modulus          = "E' (MPa·m³·kg⁻¹)"  # ← ajout
  )
  
  responses_present <- unique(gls_summary$response)
  
  # ── 1. FOREST PLOT (inchangé, mais ajout colonne warning_r2) ─────────────
  cat("  → Forest plots β_distance ...\n")
  
  df_forest <- gls_summary |>
    dplyr::mutate(
      label     = paste0(species, " @ ", site),
      resp_lab  = dplyr::recode(response, !!!resp_labels),
      ci_low    = beta_distance - 1.96 * se_distance,
      ci_high   = beta_distance + 1.96 * se_distance,
      signif    = p_perm_holm < alpha,
      cor_shape = dplyr::case_when(
        cor_structure == "none"  ~ 21,
        cor_structure == "Exp"   ~ 22,
        cor_structure == "Gaus"  ~ 23,
        cor_structure == "Spher" ~ 24,
        TRUE                     ~ 21
      )
    ) |>
    dplyr::arrange(response, site, beta_distance)
  
  for (resp in responses_present) {
    
    df_r <- df_forest |> dplyr::filter(response == resp)
    if (nrow(df_r) == 0) next
    
    df_r$label <- factor(df_r$label,
                         levels = df_r$label[order(df_r$beta_distance)])
    resp_lab <- if (resp %in% names(resp_labels)) resp_labels[[resp]] else resp
    
    p_forest <- ggplot2::ggplot(
      df_r, ggplot2::aes(x = beta_distance, y = label, colour = species)
    ) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                          colour = "grey50", linewidth = 0.5) +
      ggplot2::geom_errorbarh(
        ggplot2::aes(xmin = ci_low, xmax = ci_high),
        height = 0.35, linewidth = 0.55
      ) +
      ggplot2::geom_point(
        ggplot2::aes(fill = species, shape = cor_structure, size = signif),
        colour = "grey20"
      ) +
      ggplot2::geom_text(
        ggplot2::aes(x = ci_high + 0.02, label = stars_holm),
        hjust = 0, size = 3.5, colour = "grey15"
      ) +
      ggplot2::geom_text(
        data = df_r |> dplyr::filter(sac_residuelle),
        ggplot2::aes(x = ci_low - 0.02, label = "!"),
        hjust = 1, size = 3.5, colour = "firebrick", fontface = "bold"
      ) +
      # ← CORRECTION : annotation R² approximatif sur le forest plot
      ggplot2::geom_text(
        data = df_r |> dplyr::filter(!r2_decomp_reliable),
        ggplot2::aes(x = ci_low - 0.02, label = "~R²"),
        hjust = 1, size = 2.5, colour = "darkorange",
        vjust = -0.8
      ) +
      ggplot2::scale_shape_manual(
        name   = "Structure cor.",
        values = c(none = 21, Exp = 22, Gaus = 23, Spher = 24)
      ) +
      ggplot2::scale_size_manual(
        name   = "Signif. (Holm)",
        values = c("FALSE" = 2.5, "TRUE" = 4)
      ) +
      ggplot2::scale_colour_manual(values = species_pal, guide = "none") +
      ggplot2::scale_fill_manual(values = species_pal, name = "Espèce") +
      ggplot2::labs(
        title    = resp_lab,
        subtitle = paste0(
          "β_distance_rd (GLS, contrôlé pour ontogénie) | IC 95 % analytique\n",
          "★ = signif. après correction Holm  |  ! = SAC résiduelle  |  ~R² = décomposition approximative"
        ),
        x = "β distance au centre (z-score standardisé)",
        y = NULL
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        plot.title         = ggplot2::element_text(face = "bold"),
        plot.subtitle      = ggplot2::element_text(size = 8.5, colour = "grey40"),
        panel.grid.major.y = ggplot2::element_blank(),
        legend.position    = "right"
      )
    
    if (!is.null(export_dir)) {
      fname <- paste0("forest_beta_distance_", resp, ".png")
      ggplot2::ggsave(
        file.path(export_dir, fname),
        plot   = p_forest,
        width  = 8,
        height = max(3, 0.55 * nrow(df_r) + 2.5),
        dpi    = 300, bg = "white"
      )
      cat("    →", fname, "\n")
    }
  }
  
  # ── 2. SCATTER PLOTS — délégué à .build_scatter_gls (Correction 2) ───────
  cat("  → Scatter plots trait ~ distance_rd ...\n")
  
  .build_scatter_gls(
    gls_results = gls_results,
    gls_summary = gls_summary,
    df          = df,           # ← transmission du df brut
    species_pal = species_pal,
    export_dir  = export_dir,
    alpha       = alpha,
    resp_labels = resp_labels,
    ont_col     = ont_col
  )
  
  # ── 3. DIAGNOSTIC (inchangé) ──────────────────────────────────────────────
  cat("  → Graphique diagnostic ...\n")
  
  df_diag <- gls_summary |>
    dplyr::mutate(
      resp_lab = dplyr::recode(response, !!!resp_labels),
      label    = paste0(species, "\n@", site)
    )
  
  p_cor <- ggplot2::ggplot(
    df_diag,
    ggplot2::aes(x = label, y = resp_lab, fill = cor_structure)
  ) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.8) +
    ggplot2::geom_text(
      ggplot2::aes(label = cor_structure),
      size = 2.8, colour = "white", fontface = "bold"
    ) +
    ggplot2::scale_fill_manual(
      name   = "Structure\nde corrélation",
      values = c(none = "grey60", Exp = "#2166AC",
                 Gaus = "#4DAC26", Spher = "#D01C8B"),
      na.value = "grey85"
    ) +
    ggplot2::labs(title = "A — Structure de corrélation retenue (AIC)",
                  x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      axis.text.x     = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
      panel.grid      = ggplot2::element_blank(),
      legend.position = "right"
    )
  
  p_moran <- ggplot2::ggplot(
    df_diag,
    ggplot2::aes(x = label, y = resp_lab,
                 colour = sac_residuelle,
                 size   = abs(moran_I_resid))
  ) +
    ggplot2::geom_point(alpha = 0.85) +
    ggplot2::geom_text(
      ggplot2::aes(label = round(moran_I_resid, 2)),
      size = 2.5, colour = "grey15", vjust = -1.2
    ) +
    ggplot2::scale_colour_manual(
      name   = "SAC résiduelle",
      values = c("FALSE" = "steelblue", "TRUE" = "firebrick"),
      labels = c("Non", "Oui")
    ) +
    ggplot2::scale_size_continuous(name = "|I de Moran|", range = c(2, 9)) +
    ggplot2::labs(
      title    = "B — I de Moran sur résidus normalisés du GLS",
      subtitle = paste0("Rouge = SAC résiduelle significative (p < ", alpha, ")"),
      x = NULL, y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      axis.text.x     = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
      panel.grid      = ggplot2::element_blank(),
      legend.position = "right"
    )
  
  p_diag <- p_cor / p_moran +
    patchwork::plot_annotation(
      title = "Diagnostic des modèles GLS spatiaux",
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 13)
      )
    )
  
  if (!is.null(export_dir)) {
    ggplot2::ggsave(
      file.path(export_dir, "diagnostic_gls_cor_moran.png"),
      plot   = p_diag,
      width  = max(8, 0.9 * length(unique(df_diag$label)) + 3),
      height = 9, dpi = 300, bg = "white"
    )
    cat("    → diagnostic_gls_cor_moran.png\n")
  }
  
  invisible(list(forest = NULL, scatter = NULL, diagnostic = p_diag))
}


# ============================================================================
# plot_swm_connectivity — visualisation des connexions d'une matrice SWM
# par espèce × site
# ============================================================================

plot_swm_connectivity <- function(df,
                                  valid_keys,
                                  swm_list,
                                  swm_name      = "SWM",
                                  species_pal   = NULL,
                                  mc_centers    = NULL,
                                  topo_by_site  = NULL,
                                  wetland_zones = NULL,
                                  export_dir    = NULL,
                                  dpi           = 600) {
  
  plots_out <- list()
  
  for (key in valid_keys) {
    
    parsed <- .parse_key(key)
    sp     <- parsed$species
    st     <- parsed$site
    
    lw <- swm_list[[key]]
    if (is.null(lw)) { warning("Matrice manquante pour : ", key); next }
    
    df_ss <- df |>
      dplyr::filter(species == sp, site == st, !is.na(X_m), !is.na(Y_m))
    if (nrow(df_ss) < 2) next
    
    # ── Extraction des arêtes ─────────────────────────────────────────────
    nb  <- lw$neighbours
    wts <- lw$weights
    
    edges <- do.call(rbind, lapply(seq_along(nb), function(i) {
      voisins <- nb[[i]]
      if (length(voisins) == 0 || (length(voisins) == 1 && voisins == 0))
        return(NULL)
      data.frame(
        from   = i,
        to     = voisins,
        weight = wts[[i]],
        x_from = df_ss$X_m[i],
        y_from = df_ss$Y_m[i],
        x_to   = df_ss$X_m[voisins],
        y_to   = df_ss$Y_m[voisins]
      )
    }))
    
    if (is.null(edges) || nrow(edges) == 0) {
      warning("Aucune arête pour : ", key); next
    }
    
    edges <- edges |>
      dplyr::mutate(key_edge = paste(pmin(from, to), pmax(from, to), sep = "-")) |>
      dplyr::distinct(key_edge, .keep_all = TRUE)
    
    degree_df <- data.frame(
      node   = seq_len(nrow(df_ss)),
      X_m    = df_ss$X_m,
      Y_m    = df_ss$Y_m,
      degree = as.numeric(sapply(seq_len(nrow(df_ss)), function(i) {
        nb_i <- nb[[i]]
        if (length(nb_i) == 1 && nb_i == 0) 0L else length(nb_i)
      }))
    )
    
    sp_col <- if (!is.null(species_pal) && sp %in% names(species_pal))
      species_pal[[sp]] else "steelblue"
    
    has_wetland <- !is.null(wetland_zones) && !is.null(wetland_zones[[st]])
    has_rd      <- !is.null(topo_by_site)  &&
      !is.null(topo_by_site[[st]]$rd_line_sf)
    has_center  <- !is.null(mc_centers) &&
      nrow(dplyr::filter(mc_centers, site == st)) > 0
    has_topo    <- !is.null(topo_by_site)  &&
      length(topo_by_site[[st]]$layers_path) > 0
    
    # ── Construction — ordre strict des new_scale ─────────────────────────
    p <- ggplot2::ggplot()
    
    # 1. Topo (pas de scale fill/colour mappée)
    if (has_topo)
      for (lyr in topo_by_site[[st]]$layers_path) p <- p + lyr
    
    # 2. Wetland → scale fill DISCRÈTE
    if (has_wetland) {
      wl <- .add_wetland_layer(wetland_zones[[st]], use_sf = FALSE, order = 5)
      p  <- p + wl$geom + wl$dummy + wl$fill_scale
    }
    
    # 3. Ring Ditch → new_scale("colour") puis scale colour
    if (has_rd) {
      p  <- p + ggnewscale::new_scale("colour")
      rd <- .add_rd_enclosure_layers(topo_by_site[[st]]$rd_line_sf,
                                     use_sf = FALSE, order = 2)
      p  <- p + rd$geom + rd$colour_scale + rd$linetype_scale
    }
    
    # 4. Arêtes — colour FIXE (sp_col), linewidth mappée
    #    Pas de scale colour mappée → pas besoin de new_scale("colour") ici
    p <- p +
      ggplot2::geom_segment(
        data    = edges,
        mapping = ggplot2::aes(
          x = x_from, y = y_from,
          xend = x_to, yend = y_to,
          linewidth = weight
        ),
        colour  = sp_col,
        alpha   = 0.45,
        lineend = "round"
      ) +
      ggplot2::scale_linewidth_continuous(
        name  = "Poids (w_ij)",
        range = c(0.3, 2.5)
      )
    
    # 5. ✅ new_scale("fill") avant les nœuds — isole le fill wetland (discret)
    #    du fill degree (continu)
    p <- p + ggnewscale::new_scale("fill")
    
    # 6. Nœuds — fill CONTINU (degree)
    p <- p +
      ggplot2::geom_point(
        data    = degree_df,
        mapping = ggplot2::aes(x = X_m, y = Y_m, fill = degree),
        shape   = 21,
        size    = 2,
        colour  = "grey20",
        stroke  = 0.5,
        inherit.aes = FALSE
      ) +
      ggplot2::scale_fill_gradient(
        low   = "#FFFFCC",
        high  = sp_col,
        name  = "Degré\n(nb voisins)",
        guide = ggplot2::guide_colorbar(
          order     = 1,
          barheight = ggplot2::unit(4, "cm"),
          barwidth  = ggplot2::unit(0.6, "cm")
        )
      ) +
      ggplot2::geom_text(
        data    = degree_df,
        mapping = ggplot2::aes(x = X_m, y = Y_m, label = degree),
        size    = 2.5,
        colour  = "grey10",
        vjust   = -1.2,
        fontface = "bold",
        inherit.aes = FALSE
      )
    
    # 7. Centre MC — new_scale("colour") pour isoler du RD enclosure
    if (has_center) {
      p  <- p + ggnewscale::new_scale("colour")
      mc <- .add_rd_center_layers(mc_centers, st, order = 4)
      p  <- p + mc$geom + mc$shape_scale + mc$colour_scale
    }
    
    # ── Annotations + thème ───────────────────────────────────────────────
    n_nodes     <- nrow(degree_df)
    n_edges     <- nrow(edges)
    mean_degree <- round(mean(degree_df$degree), 1)
    isolated    <- sum(degree_df$degree == 0)
    
    annot <- paste0(
      "n = ", n_nodes,
      " | arêtes = ", n_edges,
      " | degré moyen = ", mean_degree,
      if (isolated > 0) paste0(" | ⚠ isolés = ", isolated) else ""
    )
    
    p <- p +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title    = paste0(
          stringr::str_to_title(sp), "  ·  ", st,
          "  —  Connectivité ", swm_name
        ),
        subtitle = annot,
        x = "X (m, UTM 22N)",
        y = "Y (m, UTM 22N)"
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        plot.title       = ggplot2::element_text(
          face = "bold", size = 12, colour = sp_col
        ),
        plot.subtitle    = ggplot2::element_text(size = 9, colour = "grey40"),
        legend.position  = "right",
        legend.key       = ggplot2::element_rect(fill = "white", colour = NA)
      )
    
    plots_out[[key]] <- p
    print(p)
    
    if (!is.null(export_dir)) {
      if (!dir.exists(export_dir))
        dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
      fname <- paste0("connectivity_", swm_name, "_", key, ".png")
      ggplot2::ggsave(
        file.path(export_dir, fname),
        plot = p, width = 8, height = 7, dpi = dpi, bg = "white"
      )
      cat("✅", fname, "\n")
    }
  }
  
  invisible(plots_out)
}
# ============================================================================
# plot_all_swm_connectivity — wrapper multi-matrices sur plot_swm_connectivity
# Parcourt toutes les matrices candidates (y compris décroissance exponentielle
# expdecay_bio / expdecay_auto) et produit une carte de connectivité par
# matrice × combinaison espèce/site, rangée dans un sous-dossier par matrice.
# Retourne aussi un tableau comparatif (n arêtes, degré moyen, % isolés) —
# utile pour justifier visuellement le choix de SWM en complément du vote
# statistique (swm_mem_summary).
# ============================================================================

plot_all_swm_connectivity <- function(df,
                                      valid_keys,
                                      swm_candidates,
                                      species_pal   = NULL,
                                      mc_centers    = NULL,
                                      topo_by_site  = NULL,
                                      wetland_zones = NULL,
                                      export_dir    = NULL,
                                      dpi           = 600) {
  
  all_plots    <- list()
  summary_rows <- list()
  
  for (swm_name in names(swm_candidates)) {
    
    cat("\n--- Connectivité :", swm_name, "---\n")
    
    export_sub <- if (!is.null(export_dir)) file.path(export_dir, swm_name) else NULL
    
    plots_swm <- plot_swm_connectivity(
      df            = df,
      valid_keys    = valid_keys,
      swm_list      = swm_candidates[[swm_name]],
      swm_name      = swm_name,
      species_pal   = species_pal,
      mc_centers    = mc_centers,
      topo_by_site  = topo_by_site,
      wetland_zones = wetland_zones,
      export_dir    = export_sub,
      dpi           = dpi
    )
    
    all_plots[[swm_name]] <- plots_swm
    
    for (key in names(plots_swm)) {
      lw <- swm_candidates[[swm_name]][[key]]
      if (is.null(lw)) next
      
      nb     <- lw$neighbours
      degree <- sapply(nb, function(x) if (length(x) == 1 && x == 0) 0L else length(x))
      parsed <- .parse_key(key)
      
      summary_rows[[paste(swm_name, key, sep = "__")]] <- data.frame(
        swm_name     = swm_name,
        species      = parsed$species,
        site         = parsed$site,
        n_nodes      = length(nb),
        n_edges      = sum(degree) / 2,
        mean_degree  = round(mean(degree), 2),
        pct_isolated = round(100 * sum(degree == 0) / length(nb), 1),
        stringsAsFactors = FALSE
      )
    }
  }
  
  connectivity_summary <- dplyr::bind_rows(summary_rows)
  
  if (!is.null(export_dir) && nrow(connectivity_summary) > 0) {
    write.csv(connectivity_summary,
              file.path(export_dir, "swm_connectivity_summary.csv"),
              row.names = FALSE)
    cat("\u2705 swm_connectivity_summary.csv exporté\n")
  }
  
  invisible(list(plots = all_plots, summary = connectivity_summary))
}

# Plot ontogeny and distance ----------------------------------------------

plot_ont_mechanical_maps <- function(df,
                                     responses,
                                     species_pal,
                                     mc_centers          = NULL,
                                     topo_by_site        = NULL,
                                     wetland_zones       = NULL,
                                     facet_site          = TRUE,
                                     pt_size             = 5,
                                     pt_size_range       = c(2, 14),   # ← NOUVEAU : range si size_var fourni
                                     size_var            = NULL,        # ← NOUVEAU : colonne ontogénique (ex: "ont")
                                     show_species_border = FALSE,
                                     export_dir          = NULL,
                                     dpi                 = 600) {
  
  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("patchwork requis")
  
  plots_out <- list()
  
  # Plage globale de size_var (calculée une fois sur tout df, pour cohérence entre sites)
  size_range_global <- if (!is.null(size_var) && size_var %in% names(df))
    range(df[[size_var]], na.rm = TRUE) else NULL
  
  for (resp in responses) {
    if (!resp %in% names(df)) { warning("Variable absente : ", resp); next }
    
    resp_label <- RESPONSE_LABELS_LONG[resp]
    
    df_resp <- df |>
      dplyr::filter(!is.na(.data[[resp]]), !is.na(X_m), !is.na(Y_m)) |>
      dplyr::mutate(val = .data[[resp]], species = as.character(species))
    
    if (nrow(df_resp) == 0) next
    
    # Si size_var fourni : calculer pt_size dans le dataframe
    if (!is.null(size_var) && size_var %in% names(df_resp)) {
      df_resp <- df_resp |>
        dplyr::mutate(
          pt_size_mapped = scales::rescale(
            .data[[size_var]],
            to   = pt_size_range,
            from = size_range_global
          )
        )
    } else {
      df_resp <- df_resp |>
        dplyr::mutate(pt_size_mapped = pt_size)
    }
    
    val_range  <- range(df_resp$val, na.rm = TRUE)
    midpoint   <- median(df_resp$val, na.rm = TRUE)
    half_range <- max(abs(val_range - midpoint))
    scale_low  <- midpoint - half_range
    scale_high <- midpoint + half_range
    
    sites_present <- sort(unique(df_resp$site))
    
    # ── panneau par site ──────────────────────────────────────────────────
    .raw_map_site_panel <- function(df_site, st) {
      
      has_wetland <- !is.null(wetland_zones) && !is.null(wetland_zones[[st]])
      has_rd      <- !is.null(topo_by_site)  &&
        !is.null(topo_by_site[[st]])          &&
        !is.null(topo_by_site[[st]]$rd_line_sf)
      has_center  <- !is.null(mc_centers) &&
        nrow(dplyr::filter(mc_centers, site == st)) > 0
      
      p <- ggplot2::ggplot()
      
      # Topo
      if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
        for (lyr in topo_by_site[[st]]$layers_path) p <- p + lyr
      
      # Wetland
      if (has_wetland) {
        wl <- .add_wetland_layer(wetland_zones[[st]], use_sf = FALSE, order = 5)
        p  <- p + wl$geom + wl$dummy + wl$fill_scale
      }
      
      # Ring Ditch
      if (has_rd) {
        p  <- p + ggnewscale::new_scale("colour")
        rd <- .add_rd_enclosure_layers(topo_by_site[[st]]$rd_line_sf,
                                       use_sf = FALSE, order = 2)
        p  <- p + rd$geom + rd$colour_scale + rd$linetype_scale
      }
      
      # Nouvelle fill scale pour les points
      p <- p + ggnewscale::new_scale("fill")
      
      # Points — size = pt_size_mapped (fixe ou ontogénique, déjà calculé)
      if (show_species_border) {
        p <- p + ggplot2::geom_point(
          data    = df_site,
          mapping = ggplot2::aes(x = X_m, y = Y_m,
                                 fill = val, colour = species,
                                 size = pt_size_mapped),
          shape = 21, stroke = 0.9, alpha = 0.92,
          inherit.aes = FALSE, key_glyph = "point"
        )
      } else {
        p <- p + ggplot2::geom_point(
          data    = df_site,
          mapping = ggplot2::aes(x = X_m, y = Y_m,
                                 fill = val,
                                 size = pt_size_mapped),
          shape = 21, colour = "black",
          stroke = 0.3, alpha = 0.85,
          inherit.aes = FALSE, key_glyph = "point"
        )
      }
      
      # Scale fill gradient (identique à l'original)
      p <- p + ggplot2::scale_fill_gradientn(
        colours = c("#2C7BB6", "#ABD9E9", "#FFFFBF", "#FDAE61", "#D7191C"),
        values  = scales::rescale(
          c(scale_low, midpoint - half_range * 0.4, midpoint,
            midpoint + half_range * 0.4, scale_high),
          from = c(scale_low, scale_high)
        ),
        limits  = c(scale_low, scale_high),
        oob     = scales::squish,
        name    = resp_label,
        guide   = ggplot2::guide_colorbar(
          order          = 1,
          barheight      = ggplot2::unit(6, "cm"),
          barwidth       = ggplot2::unit(0.8, "cm"),
          title.position = "top",
          title.hjust    = 0.5
        )
      )
      
      # Scale size — légende propre avec breaks ronds sur valeurs brutes de ont
      if (!is.null(size_var) && size_var %in% names(df_site)) {
        
        # Breaks ronds dans la plage globale — 3 valeurs
        raw_min   <- size_range_global[1]
        raw_max   <- size_range_global[2]
        raw_mid   <- mean(size_range_global)
        
        # Arrondi à l'entier le plus proche (ou à 5 si grande plage)
        magnitude <- 10 ^ floor(log10(raw_max - raw_min + 1e-9))
        step      <- max(1, round((raw_max - raw_min) / 2 / magnitude) * magnitude)
        b_low     <- round(raw_min / step) * step
        b_high    <- round(raw_max / step) * step
        b_mid     <- round(raw_mid / step) * step
        # S'assurer que les 3 breaks sont distincts et dans la plage
        ont_breaks <- unique(c(b_low, b_mid, b_high))
        ont_breaks <- ont_breaks[ont_breaks >= raw_min & ont_breaks <= raw_max]
        if (length(ont_breaks) < 2)
          ont_breaks <- round(c(raw_min, raw_mid, raw_max))
        ont_breaks <- as.integer(ont_breaks)
        
        p <- p + ggplot2::scale_size_continuous(
          name   = size_var,
          limits = c(raw_min, raw_max),
          range  = c(2, 8),
          breaks = ont_breaks,
          labels = as.character(ont_breaks),
          guide  = ggplot2::guide_legend(
            order        = 2,
            override.aes = list(
              fill      = "grey70",
              colour    = "grey20",
              shape     = 21,
              alpha     = 1,
              stroke    = 0.4,
              linetype  = 0,      # ← supprime les lignes parasites
              linewidth = 0
            )
          )
        )
        
      } else {
        p <- p + ggplot2::scale_size_identity()
      }
      
      # Centre MC
      if (has_center) {
        p    <- p + ggnewscale::new_scale("colour")
        mc_l <- .add_rd_center_layers(mc_centers, st, order = 3)
        p    <- p + mc_l$geom + mc_l$shape_scale + mc_l$colour_scale
      }
      
      p <- p +
        ggplot2::coord_fixed() +
        ggplot2::labs(title = st, x = "X (m, UTM 22N)", y = "Y (m, UTM 22N)") +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(
          panel.grid.minor = ggplot2::element_blank(),
          plot.title       = ggplot2::element_text(face = "bold", size = 12,
                                                   hjust = 0.5),
          legend.position  = "right",
          legend.key.size  = ggplot2::unit(0.8, "cm"),
          legend.box       = "vertical",
          legend.spacing.y = ggplot2::unit(0.2, "cm"),
          legend.key       = ggplot2::element_rect(fill = "white", colour = NA)
        )
      
      return(p)
    }
    # ── fin .raw_map_site_panel ───────────────────────────────────────────
    
    panel_list <- list()
    
    for (st in sites_present) {
      df_site <- df_resp |> dplyr::filter(site == st)
      if (nrow(df_site) == 0) next
      panel_list[[st]] <- .raw_map_site_panel(df_site, st)
    }
    
    if (length(panel_list) == 0) next
    
    fig <- patchwork::wrap_plots(panel_list, nrow = 1) +
      patchwork::plot_layout(guides = "collect",
                             widths = rep(1, length(panel_list))) +
      patchwork::plot_annotation(
        title    = resp_label,
        subtitle = paste0(
          "Raw mechanical data map \u2014 Blue (Low) \u2192 Red (High)",
          if (!is.null(size_var)) paste0(" | Taille \u221d ", size_var) else "",
          if (show_species_border) " | Border = species" else ""
        ),
        theme = ggplot2::theme(
          plot.title    = ggplot2::element_text(face = "bold", size = 14,
                                                hjust = 0.5),
          plot.subtitle = ggplot2::element_text(size = 9, colour = "grey40",
                                                hjust = 0.5)
        )
      )
    
    plots_out[[resp]] <- fig
    
    if (!is.null(export_dir)) {
      if (!dir.exists(export_dir)) dir.create(export_dir, recursive = TRUE)
      ggplot2::ggsave(
        file.path(export_dir, paste0("raw_map_", resp, ".png")),
        plot = fig,
        width  = max(10, length(panel_list) * 5.5),
        height = 8,
        units  = "in",
        dpi    = dpi,
        bg     = "white"
      )
      cat("\u2705 Carte brute sauvegard\u00e9e : raw_map_", resp, ".png\n", sep = "")
    }
    
    print(fig)
  }
  
  invisible(plots_out)
}

plot_r2_decomposition <- function(disentangling_results,
                                  species_pal = NULL,
                                  export_dir  = NULL,
                                  dpi         = 300) {
  
  # Extraire les parts de variance depuis les résultats
  rows <- lapply(names(disentangling_results), function(k) {
    r <- disentangling_results[[k]]
    data.frame(
      key            = k,
      site           = r$site,
      species        = r$species,
      response       = r$response,
      r2_dist_unique = max(0, r$r2_dist_unique, na.rm = TRUE),
      r2_ont_unique  = max(0, r$r2_ont_unique,  na.rm = TRUE),
      # Shared peut être négatif (suppression) — on le clip à 0 pour
      # l'empilement, et on le signale par une annotation
      r2_shared      = max(0, r$r2_shared,       na.rm = TRUE),
      r2_shared_raw  = r$r2_shared,
      r2_full        = r$r2_full,
      stringsAsFactors = FALSE
    )
  })
  
  df_r2 <- dplyr::bind_rows(rows) |>
    tidyr::pivot_longer(
      cols      = c(r2_dist_unique, r2_ont_unique, r2_shared),
      names_to  = "component",
      values_to = "r2"
    ) |>
    dplyr::mutate(
      component = factor(component,
                         levels = c("r2_dist_unique",
                                    "r2_shared",
                                    "r2_ont_unique"),
                         labels = c("Distance unique",
                                    "Partagée",
                                    "Ontogénie unique")),
      response  = dplyr::recode(response, !!!RESPONSE_LABELS),
      label     = paste0(species, "\n@", site)
    )
  
  comp_pal <- c(
    "Distance unique"  = "#534AB7",
    "Partagée"         = "#FFD84D",
    "Ontogénie unique" = "#3CB371"
  )
  
  # Un graphique par variable réponse
  plots_out <- list()
  
  for (resp_short in unique(df_r2$response)) {
    
    df_plot <- df_r2 |> dplyr::filter(response == resp_short)
    if (nrow(df_plot) == 0) next
    
    # Annoter les cas de suppression (r2_shared_raw < 0)
    df_annot <- df_plot |>
      dplyr::distinct(key, label, r2_full, r2_shared_raw) |>
      dplyr::filter(r2_shared_raw < -0.005) |>
      dplyr::mutate(label_neg = paste0("supp.\nr²=", round(r2_shared_raw, 3)))
    
    p <- ggplot2::ggplot(
      df_plot,
      ggplot2::aes(x = label, y = r2, fill = component)
    ) +
      ggplot2::geom_col(
        width    = 0.65,
        colour   = "white",
        linewidth = 0.3
      ) +
      # R²_full en point au dessus de la barre
      ggplot2::geom_point(
        data = df_plot |>
          dplyr::distinct(label, r2_full, key),
        ggplot2::aes(x = label, y = r2_full),
        inherit.aes = FALSE,
        shape  = 21,
        fill   = "white",
        colour = "grey30",
        size   = 2.5,
        stroke = 0.8
      ) +
      # Annotation suppression
      {if (nrow(df_annot) > 0)
        ggplot2::geom_text(
          data    = df_annot,
          ggplot2::aes(x = label, y = -0.005, label = label_neg),
          inherit.aes = FALSE,
          size    = 2.3,
          colour  = "firebrick",
          vjust   = 1,
          lineheight = 0.9
        )
      } +
      ggplot2::scale_fill_manual(
        values = comp_pal,
        name   = "Composante R²"
      ) +
      ggplot2::facet_wrap(~ species, scales = "free_x", nrow = 1) +
      ggplot2::labs(
        title    = paste0("Décomposition R² — ", resp_short),
        subtitle = paste0(
          "Violet = part unique de la distance spatiale  |  ",
          "Vert = part unique de l'ontogénie  |  ",
          "Jaune = variance partagée  |  ○ = R²_full"
        ),
        x = NULL,
        y = "R²"
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        plot.title         = ggplot2::element_text(face = "bold"),
        plot.subtitle      = ggplot2::element_text(size = 8.5,
                                                   colour = "grey40"),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.minor   = ggplot2::element_blank(),
        axis.text.x        = ggplot2::element_text(size = 8,
                                                   angle = 30, hjust = 1),
        strip.text         = ggplot2::element_text(face = "bold"),
        legend.position    = "bottom"
      )
    
    plots_out[[resp_short]] <- p
    
    if (!is.null(export_dir)) {
      dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
      fname <- paste0("r2_decomposition_", resp_short, ".png")
      ggplot2::ggsave(
        file.path(export_dir, fname),
        plot   = p,
        width  = max(7, length(unique(df_plot$label)) * 1.2 + 3),
        height = 5,
        dpi    = dpi,
        bg     = "white"
      )
      cat("✅ R² decomposition :", fname, "\n")
    }
    
    print(p)
  }
  
  invisible(plots_out)
}

# ============================================================================
# plot_spatial_gradient_gls
# Visualise predicted mechanical property values along a distance gradient
# from ring-ditch centre to surrounding forest, based on GLS beta coefficients.
# One line per mechanical property, coloured and styled to distinguish sig. results.
# ============================================================================

plot_spatial_gradient_gls <- function(gls_summary,
                                      species_filter = "sciophilum",
                                      site_filter    = "MC87",
                                      dist_range     = c(0, 1000),
                                      n_points       = 100,
                                      alpha          = 0.05,
                                      export_path    = NULL,
                                      dpi            = 600) {
  
  resp_labels <- c(
    "ultimate_tensile_strength" = "UTS",
    "maximum_strain"       = "Max. deformation",
    "young_modulus"             = "Young's modulus",
    "density"                   = "Density",
    "specific_modulus"          = "Specific modulus"  # ← ajout
  )
  
  prop_styles <- data.frame(
    response  = c("density", "young_modulus", "ultimate_tensile_strength",
                  "maximum_strain", "specific_modulus"),
    color     = c("#534AB7", "#1D9E75", "#D85A30", "#B4B2A9", "#E69F00"),
    linetype  = c("solid",   "dashed",  "dotted",  "dashed",  "dotdash"),
    linewidth = c(0.9,        0.9,       0.9,       0.6,       0.9),
    stringsAsFactors = FALSE
  )
  
  # Filtrer sur espèce × site
  df_mod <- gls_summary |>
    dplyr::filter(species == species_filter, site == site_filter) |>
    dplyr::mutate(
      resp_label = dplyr::recode(response, !!!resp_labels),
      signif     = p_perm < alpha,
      sig_label  = dplyr::case_when(
        p_perm < 0.001 ~ "p < 0.001",
        p_perm < 0.01  ~ paste0("p = ", round(p_perm, 3)),
        p_perm < 0.05  ~ paste0("p = ", round(p_perm, 3)),
        TRUE           ~ "n.s."
      ),
      label_full = dplyr::if_else(
        signif,
        paste0(resp_label, " (", sig_label, " ★)"),
        paste0(resp_label, " (", sig_label, ")")
      )
    ) |>
    dplyr::left_join(prop_styles, by = "response")
  
  if (nrow(df_mod) == 0) {
    warning("Aucun résultat GLS pour : ", species_filter, " @ ", site_filter)
    return(invisible(NULL))
  }
  
  # Grille de distance (standardisée de la même façon que dans run_gls_spatial)
  # dist_sd estimé à ~289 m (sd d'un transect 0–1000 m uniforme)
  dist_seq    <- seq(dist_range[1], dist_range[2], length.out = n_points)
  dist_mean   <- mean(dist_seq)
  dist_sd     <- sd(dist_seq)
  dist_z      <- (dist_seq - dist_mean) / dist_sd
  
  # Prédictions : valeur = beta_distance * dist_z (ontogénie fixée à sa médiane = 0)
  pred_list <- lapply(seq_len(nrow(df_mod)), function(i) {
    data.frame(
      distance_m  = dist_seq,
      predicted   = df_mod$beta_distance[i] * dist_z,
      response    = df_mod$response[i],
      resp_label  = df_mod$resp_label[i],
      label_full  = df_mod$label_full[i],
      signif      = df_mod$signif[i],
      color       = df_mod$color[i],
      linetype    = df_mod$linetype[i],
      linewidth   = df_mod$linewidth[i]
    )
  })
  
  df_pred <- dplyr::bind_rows(pred_list) |>
    dplyr::mutate(
      label_full = factor(label_full, levels = unique(label_full))
    )
  
  # Ordre pour la légende : significatifs en premier
  sig_labels  <- df_pred |> dplyr::filter(signif)  |> dplyr::pull(label_full) |> unique() |> as.character()
  ns_labels   <- df_pred |> dplyr::filter(!signif) |> dplyr::pull(label_full) |> unique() |> as.character()
  legend_order <- c(sig_labels, ns_labels)
  
  df_pred$label_full <- factor(df_pred$label_full, levels = legend_order)
  
  color_map    <- setNames(df_pred$color,     as.character(df_pred$label_full))
  linetype_map <- setNames(df_pred$linetype,  as.character(df_pred$label_full))
  linewidth_map<- setNames(df_pred$linewidth, as.character(df_pred$label_full))
  color_map    <- color_map[!duplicated(names(color_map))]
  linetype_map <- linetype_map[!duplicated(names(linetype_map))]
  linewidth_map<- linewidth_map[!duplicated(names(linewidth_map))]
  
  p <- ggplot2::ggplot(
    df_pred,
    ggplot2::aes(
      x         = distance_m,
      y         = predicted,
      colour    = label_full,
      linetype  = label_full,
      linewidth = label_full
    )
  ) +
    # Zone ring-ditch (fond léger)
    ggplot2::annotate(
      "rect",
      xmin = dist_range[1], xmax = 150,
      ymin = -Inf, ymax = Inf,
      fill = "#534AB7", alpha = 0.05
    ) +
    ggplot2::annotate(
      "text",
      x = 75, y = Inf,
      label = "Ring-ditch\nzone",
      vjust = 1.3, hjust = 0.5,
      size = 2.8, colour = "#534AB7",
      fontface = "italic"
    ) +
    # Ligne zéro
    ggplot2::geom_hline(
      yintercept = 0,
      linetype   = "dashed",
      colour     = "grey70",
      linewidth  = 0.4
    ) +
    # Courbes prédites
    ggplot2::geom_line() +
    # Annotation "Surrounding forest"
    ggplot2::annotate(
      "text",
      x = 950, y = Inf,
      label = "Surrounding\nforest",
      vjust = 1.3, hjust = 0.5,
      size = 2.8, colour = "grey50",
      fontface = "italic"
    ) +
    ggplot2::scale_colour_manual(
      values = color_map,
      name   = "Mechanical property",
      guide  = ggplot2::guide_legend(
        override.aes = list(linewidth = 1)
      )
    ) +
    ggplot2::scale_linetype_manual(
      values = linetype_map,
      name   = "Mechanical property"
    ) +
    ggplot2::scale_linewidth_manual(
      values = linewidth_map,
      name   = "Mechanical property"
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(0, 1000, by = 200),
      labels = paste0(seq(0, 1000, by = 200), " m"),
      expand = c(0.01, 0)
    ) +
    ggplot2::labs(
      title    = bquote(italic("Astrocaryum sciophilum") ~ "\u00b7" ~ .(site_filter)),
      subtitle = paste0(
        "Predicted mechanical values along the transect (GLS spatial model)\n",
        "trait \u223c distance + ontogeny \u2014 ontogeny fixed at median \u2014 all variables z-scored"
      ),
      x = "Distance from ring-ditch centre (m)",
      y = "Predicted value (z-score)"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5),
      plot.subtitle    = ggplot2::element_text(size = 9, colour = "grey40", hjust = 0.5),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
      legend.position  = "right",
      legend.title     = ggplot2::element_text(face = "bold", size = 10),
      legend.text      = ggplot2::element_text(size = 9),
      legend.key       = ggplot2::element_rect(fill = "white", colour = NA),
      axis.title       = ggplot2::element_text(face = "bold", size = 10)
    )
  
  if (!is.null(export_path)) {
    ggplot2::ggsave(
      export_path,
      plot   = p,
      width  = 8,
      height = 5.5,
      dpi    = dpi,
      bg     = "white"
    )
    cat("\u2705 Spatial gradient plot saved:", export_path, "\n")
  }
  
  invisible(p)
}

# ============================================================================
# plot_mem_selection_summary
# Panel A : nb de MEM retenus par combinaison (barres, triées, colorées par
#           matrice gagnante, contour rouge = significatif)
# Panel B : vote global — fréquence à laquelle chaque matrice est "best_swm"
#           parmi les combinaisons significatives, avec R²adj moyen associé
# ============================================================================

plot_mem_selection_summary <- function(swm_mem_summary,
                                       export_dir = NULL,
                                       dpi        = 300) {
  
  # ── Panel A : n_mem par combinaison ──────────────────────────────────
  df_a <- swm_mem_summary |>
    dplyr::filter(!is.na(n_mem_best)) |>
    dplyr::mutate(
      resp_lab = dplyr::recode(response, !!!RESPONSE_LABELS),
      label    = paste0(species, " @ ", site, " \u2014 ", resp_lab),
      label    = factor(label, levels = label[order(n_mem_best)])
    )
  
  p_a <- ggplot2::ggplot(
    df_a,
    ggplot2::aes(x = label, y = n_mem_best, fill = best_swm)
  ) +
    ggplot2::geom_col(
      ggplot2::aes(colour = overall_significant),
      linewidth = ifelse(df_a$overall_significant, 1, 0.2)
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("R\u00b2=%.2f", best_r2_adj)),
      hjust = -0.1, size = 2.6, colour = "grey30"
    ) +
    ggplot2::scale_colour_manual(
      values = c("TRUE" = "firebrick", "FALSE" = "grey70"),
      guide  = "none"
    ) +
    ggplot2::scale_fill_brewer(palette = "Set2", name = "SWM retenue") +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::labs(
      title    = "Nombre de MEM significatifs retenus par mod\u00e8le",
      subtitle = "Contour rouge = structure spatiale significative (\u0160id\u00e1k + forward.sel) | \u00e9tiquette = R\u00b2adj cumul\u00e9",
      x = NULL, y = "Nombre de MEM retenus (forward.sel)"
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 8, colour = "grey40"),
      panel.grid.major.y = ggplot2::element_blank()
    )
  
  # ── Panel B : vote global des matrices ───────────────────────────────
  vote_df <- swm_mem_summary |>
    dplyr::filter(overall_significant) |>
    dplyr::count(best_swm, name = "n") |>
    dplyr::mutate(pct = round(100 * n / sum(n), 1))
  
  r2_df <- swm_mem_summary |>
    dplyr::filter(overall_significant) |>
    dplyr::group_by(best_swm) |>
    dplyr::summarise(r2_mean = mean(best_r2_adj, na.rm = TRUE), .groups = "drop")
  
  vote_df <- vote_df |> dplyr::left_join(r2_df, by = "best_swm")
  
  p_b <- ggplot2::ggplot(vote_df, ggplot2::aes(x = reorder(best_swm, n), y = n, fill = best_swm)) +
    ggplot2::geom_col(show.legend = FALSE) +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(n, " (", pct, "%)\nR\u00b2adj moy=", round(r2_mean, 2))),
      hjust = -0.05, size = 2.8
    ) +
    ggplot2::scale_fill_brewer(palette = "Set2") +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::labs(
      title = "Matrice de pond\u00e9ration retenue \u2014 vote parmi les combinaisons significatives",
      x = NULL, y = "Nombre de combinaisons esp\u00e8ce \u00d7 site \u00d7 trait"
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 10),
      panel.grid.major.y = ggplot2::element_blank()
    )
  
  fig <- patchwork::wrap_plots(p_a, p_b, ncol = 1, heights = c(3, 1.4)) +
    patchwork::plot_annotation(
      title = "S\u00e9lection SWM / MEM (Bauman et al. 2018)",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13))
    )
  
  if (!is.null(export_dir)) {
    dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(
      file.path(export_dir, "mem_selection_summary.png"),
      plot = fig, width = 11, height = max(6, 0.35 * nrow(df_a) + 3),
      dpi = dpi, bg = "white"
    )
    cat("\u2705 mem_selection_summary.png export\u00e9\n")
  }
  
  invisible(list(panel_A = p_a, panel_B = p_b, combined = fig))
}