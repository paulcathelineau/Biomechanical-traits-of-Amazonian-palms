# ============================================================================
# spatial_figures.R
# ----------------------------------------------------------------------------
# ROLE   : All maps, tables and result figures for the spatial analysis.
#          Library sourced by main_spatial.R (PARTS 1, 3-6).
# PROVIDES (main entry points)
#   build_topo_layers() / build_all_topo_layers()   DEM contours + RD lines
#   build_wetland_zones()                            E. oleracea wetland polygons
#   plot_getis_map_gi_only() / plot_getis_map_gistar_only() + *_all_* wrappers
#   plot_gls_spatial()                               GLS scatter + coefficient maps
#   plot_swm_connectivity() / plot_all_swm_connectivity()   SWM graphs
#   plot_ont_mechanical_maps()                       ontogeny bubble maps
#   plot_r2_decomposition()                          distance-vs-ontogeny R2
#   plot_mem_selection_summary()                     SWM/MEM selection panels
# REQUIRES : dplyr, ggplot2, sjPlot, spdep, ggpattern, ggnewscale, sf, cowplot.
# ============================================================================

library(dplyr)
library(ggplot2)
library(sjPlot)
library(spdep)
library(ggpattern)
library(ggnewscale)

# ============================================================================
# GLOBAL CONSTANT — response-variable labels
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

# ASCII-safe version (no Unicode: ε, ρ, ', ×) — used for CSV exports, where
# some tools (Excel in particular) handle UTF-8 poorly.
RESPONSE_LABELS_ASCII <- c(
  "ultimate_tensile_strength" = "UTS",
  "maximum_strain"            = "emax",
  "young_modulus"             = "Ey",
  "density"                   = "density",
  "specific_modulus"          = "Espec"
)

# ============================================================================
# INTERNAL HELPERS
# ============================================================================
# ============================================================================
# .add_wetland_layer — clean legend glyph via override.aes
# ============================================================================
.add_wetland_layer <- function(zone_sf, use_sf = FALSE, order = 5) {
  
  wetland_color   <- "#5BA4D4"
  pattern_density <- 0.1
  pattern_spacing <- 0.01
  
  # Actual pattern layer — never in the legend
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
      fill     = .wl        # fill for geom_point shape=22
    ),
    shape       = 22,
    size        = 0,        # invisible on the map
    colour      = NA,
    na.rm       = TRUE,
    inherit.aes = FALSE,
    show.legend = TRUE
  )
  
  # scale on fill (no linetype)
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
  
  # return fill_scale (consistent with callers using wl$fill_scale)
  list(geom = geom_layer, dummy = dummy_layer, fill_scale = fill_scale)
} 

# ----------------------------------------------------------------------------
# .add_rd_enclosure_layers
# Uses geom_path (coord_fixed mode) for consistency with the raw maps, and a
# scale_colour_manual with the correct named key.
# ----------------------------------------------------------------------------
.add_rd_enclosure_layers <- function(rd_line_sf, crs_out = 32622, order = 2,
                                     use_sf = FALSE) {
  if (is.null(rd_line_sf)) {
    return(list(geom = NULL, colour_scale = NULL, linetype_scale = NULL))
  }
  
  rd_utm <- sf::st_transform(rd_line_sf, crs = crs_out)
  
  if (use_sf) {
    # For coord_sf maps (Getis-Ord, etc.)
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
    # For coord_fixed maps (raw maps)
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
  
  # The key of the values vector MUST match the value used in aes()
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
# .add_rd_center_layers — colour inside aes() for a clean legend
# ============================================================================
.add_rd_center_layers <- function(mc_centers, site_key, order = 4) {
  centers_df <- dplyr::filter(mc_centers, site == site_key)
  if (nrow(centers_df) == 0) return(list(geom = NULL, scale = NULL))
  
  # colour AND shape inside aes() — the only way to control both in the legend
  geom_layer <- ggplot2::geom_point(
    data    = centers_df,
    mapping = ggplot2::aes(
      x      = X_m,
      y      = Y_m,
      shape  = "Ring ditch center",
      colour = "Ring ditch center"    # inside aes() for the legend
    ),
    size        = 3,
    stroke      = 2,
    inherit.aes = FALSE,
    show.legend = TRUE
  )
  
  # scale_shape_manual for the centre — colour via override.aes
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
  
  # dedicated scale_colour_manual — to be added after new_scale("colour")
  colour_scale <- ggplot2::scale_colour_manual(
    name   = NULL,
    values = c("Ring ditch center" = "red"),
    guide  = "none"   # shape_scale already carries the legend
  )
  
  list(geom = geom_layer, shape_scale = shape_scale, colour_scale = colour_scale)
}

# ============================================================================
# .add_scale_bar_sf
# Plain scale bar (tick style) for coord_sf maps (WGS84 / UTM)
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
  
  # bbox in UTM to work in metres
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
  
  # Main line
  bar_line <- ggplot2::geom_segment(
    data = data.frame(x = x_start, xend = x_end,
                      y = y_base,  yend = y_base),
    ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
    colour      = colour,
    linewidth   = line_lwd,
    inherit.aes = FALSE
  )
  
  # Vertical ticks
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
    stop("ggpattern required: install.packages('ggpattern')")
  if (!requireNamespace("elevatr", quietly = TRUE)) stop("elevatr required")
  if (!requireNamespace("terra",   quietly = TRUE)) stop("terra required")
  if (!requireNamespace("sf",      quietly = TRUE)) stop("sf required")
  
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
    warning("Empty DEM raster")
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
    warning("Too few levels — flat site?")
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
    warning("No contour lines generated")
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
  
  # ── layers_path: topo only (WITHOUT Ring Ditch — handled separately)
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
  
  # ── layers (sf): topo only (WITHOUT Ring Ditch — handled separately)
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
  
  # rd_line_sf stored separately — the map functions add it via
  # .add_rd_enclosure_layers() with the right mode (use_sf or not)
  return(list(
    layers      = layers_sf,
    layers_path = layers_path,
    contours_sf = contours_sf,
    contours_df = contours_df,
    rd_line_sf  = rd_line_sf     # stored, never merged into layers/layers_path
  ))
}

# build_all_topo_layers: passes every parameter explicitly instead of `...`
# (which was silently ignored).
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
    cat("  Downloading DEM:", site_name, "... ")
    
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
        warning("DEM failed for ", site_name, ": ", conditionMessage(e))
        list(layers = list(), layers_path = list(),
             contours_sf = NULL, contours_df = NULL, rd_line_sf = NULL)
      }
    )
    cat("[OK]\n")
  }
  return(topo_list)
}

# ----------------------------------------------------------------------------
# build_wetland_zones — convex-hull buffers around E. oleracea per site
# ----------------------------------------------------------------------------

build_wetland_zones <- function(df, buffer_m = 30, crs_out = 32622, min_pts = 3) {
  if (!requireNamespace("sf", quietly = TRUE)) stop("sf required")
  
  df_ol <- df |> dplyr::filter(species == "oleracea", !is.na(X_m), !is.na(Y_m))
  
  if (nrow(df_ol) == 0) {
    warning("No oleracea individual found in df — wetland_zones will be empty.")
    return(list())
  }
  
  sites <- unique(df_ol$site)
  zones <- vector("list", length(sites))
  names(zones) <- sites
  
  for (st in sites) {
    pts <- df_ol |> dplyr::filter(site == st)
    if (nrow(pts) < min_pts) {
      cat("[!] Site", st, ":", nrow(pts), "oleracea < min_pts (", min_pts, ") — zone skipped\n")
      zones[[st]] <- NULL
      next
    }
    pts_sf <- sf::st_as_sf(pts, coords = c("X_m", "Y_m"), crs = crs_out)
    hull   <- pts_sf |> dplyr::summarise(do_union = FALSE) |> sf::st_convex_hull()
    zone   <- sf::st_buffer(hull, dist = buffer_m)
    zones[[st]] <- zone
    cat("[OK] Wetland zone", st, ":", nrow(pts), "oleracea | buffer", buffer_m, "m\n")
  }
  
  return(zones)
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
      # size encodes the trait value: map the DIAMETER to sqrt(value) so that
      # the perceived AREA (pi r^2) is proportional to the value, not value^2
      # (avoids visually exaggerating high values; requested by co-author).
      pt_size = 2 + 6 * sqrt((value - val_range[1]) /
        (diff(val_range) + 1e-9)),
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

  # Invisible layer carrying all 7 Gi classes: guarantees a complete legend
  # with the correct colour for EVERY class, even those absent from the data
  # (works around ggnewscale dropping unused fills from the key glyphs).
  gi_all <- data.frame(
    X_m      = NA_real_, Y_m = NA_real_,
    Gi_class = factor(names(gi_pal), levels = names(gi_pal)),
    pt_size  = 0
  )

  p <- p +
    ggplot2::geom_point(
      data = gi_all,
      ggplot2::aes(fill = Gi_class, size = pt_size),
      shape = 21, colour = "grey30", stroke = 0.5, na.rm = TRUE
    ) +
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
    cat("[OK] Getis-Ord Z(Gi) saved:", export_path, "\n")
  }

  invisible(fig)
}

# ============================================================================
# plot_getis_map_gistar_only — mirror of plot_getis_map_gi_only, Gi★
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
      # size encodes the trait value: map the DIAMETER to sqrt(value) so that
      # the perceived AREA (pi r^2) is proportional to the value, not value^2
      # (avoids visually exaggerating high values; requested by co-author).
      pt_size = 2 + 6 * sqrt((value - val_range[1]) /
        (diff(val_range) + 1e-9)),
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

  # Invisible layer carrying all 7 Gi\u2605 classes: guarantees a complete legend
  # with the correct colour for EVERY class, even those absent from the data
  # (works around ggnewscale dropping unused fills from the key glyphs).
  gistar_all <- data.frame(
    X_m          = NA_real_, Y_m = NA_real_,
    Gistar_class = factor(names(gi_pal), levels = names(gi_pal)),
    pt_size      = 0
  )

  p <- p +
    ggplot2::geom_point(
      data = gistar_all,
      ggplot2::aes(fill = Gistar_class, size = pt_size),
      shape = 21, colour = "grey30", stroke = 0.5, na.rm = TRUE
    ) +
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
    cat("[OK] Getis-Ord Z(Gi\u2605) saved:", export_path, "\n")
  }
  
  invisible(p)
}


# ============================================================================
# plot_all_getis_maps_gi_only
# Iterative wrapper over plot_getis_map_gi_only.
# Same signature as plot_all_getis_maps_gistar_only.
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
    
    # Topo layers (sf layers for coord_sf)
    topo_layers <- if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
      topo_by_site[[st]]$layers else NULL

    rd_line <- if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
      topo_by_site[[st]]$rd_line_sf else NULL

    for (resp in responses) {

      # Check that the Gi data exist
      df_check <- dplyr::filter(
        getis_df,
        species  == sp,
        site     == st,
        response == resp,
        !is.na(Gi_Z)               # Gi-specific column (no self-neighbour)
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
    
    # Topo layers (sf layers for coord_sf)
    topo_layers <- if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
      topo_by_site[[st]]$layers else NULL

    rd_line <- if (!is.null(topo_by_site) && !is.null(topo_by_site[[st]]))
      topo_by_site[[st]]$rd_line_sf else NULL

    for (resp in responses) {

      # Check that the Gi★ data exist
      df_check <- dplyr::filter(
        getis_df,
        species  == sp,
        site     == st,
        response == resp,
        !is.na(Gistar_Z)           # Gi★-specific column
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


# =============================================================================
# plot_gls_spatial: scatter plots with correct data
#
# Problem: nlme::getData(mod) returns the standardised data but
#            the axes were not labelled as such.
#            Moreover, getData() can fail if the model was fitted
#            in a different environment.
#
# Solution:
#   a) Rebuild the data from df (source of truth)
#      by filtering on site x species and applying the same scale()
#   b) Explicitly label the axes "standardised (z-score)"
#   c) Add an annotation noting the values are centred-scaled
# =============================================================================

# ----------------------------------------------------------------------------
# Replaces the "Scatter plots" block in plot_gls_spatial()
# Location: section "2. SCATTER PLOTS trait ~ distance_rd with GLS line"
# ----------------------------------------------------------------------------

.build_scatter_gls <- function(gls_results,
                               gls_summary,
                               df,               # raw df passed in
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
        
        # ── Rebuild the standardised data from df (safe source)
        # Same operation as in run_gls_spatial: centre-scale
        # within species x site on the same columns
        cols_needed <- c(resp, "distance_rd", ont_col, "X_m", "Y_m",
                         "site", "species")
        cols_ok     <- intersect(cols_needed, names(df))
        
        df_raw <- df |>
          dplyr::filter(site == st, species == sp) |>
          dplyr::select(dplyr::all_of(cols_ok)) |>
          tidyr::drop_na()
        
        if (nrow(df_raw) < r$n * 0.5) {
          # Fallback if rebuild fails: use model.frame
          warning("Partial df_raw rebuild for ", k,
                  " — model.frame fallback")
          df_raw <- tryCatch(
            as.data.frame(model.frame(r$model)),
            error = function(e) NULL
          )
          if (is.null(df_raw)) return(NULL)
          # In this case the data are already standardised
          already_scaled <- TRUE
        } else {
          already_scaled <- FALSE
        }
        
        # ── Standardise (if raw data were pulled from df) ─────────────────
        if (!already_scaled) {
          df_raw[[resp]]          <- as.numeric(scale(df_raw[[resp]]))
          df_raw[["distance_rd"]] <- as.numeric(scale(df_raw[["distance_rd"]]))
          if (ont_col %in% names(df_raw))
            df_raw[[ont_col]] <- as.numeric(scale(df_raw[[ont_col]]))
        }
        
        # ── Prediction grid ─────────────────────────────────────────────────
        dist_seq <- seq(
          min(df_raw[["distance_rd"]], na.rm = TRUE),
          max(df_raw[["distance_rd"]], na.rm = TRUE),
          length.out = 80
        )
        
        # Median ont value for prediction at fixed ont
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
        
        # ── Significance info for the subtitle ────────────────────────────
        p_use  <- if (!is.na(r$p_perm)) r$p_perm else r$p_param
        signif_label <- if (!is.na(p_use) && p_use < alpha) " ★" else " n.s."
        
        # Axis labels explicitly "standardised (z-score)"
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
          # Annotation noting the standardisation
          ggplot2::annotate(
            "text",
            x = Inf, y = Inf,
            label    = "Centred-scaled data\n(within-species z-score)",
            hjust    = 1.05, vjust = 1.3,
            size     = 2.5,
            colour   = "grey50",
            fontface = "italic"
          ) +
          ggplot2::labs(
            title    = sp,
            subtitle = sprintf(
              "β=%.3f  SE=%.3f  p_perm=%.4f%s\nResidual Moran: I=%.3f p=%.4f %s | cor=%s%s",
              r$beta_distance,
              r$se_distance,
              ifelse(is.na(r$p_perm), NA, r$p_perm),
              ifelse(!is.na(r$p_perm) && r$p_perm < alpha, " *", ""),
              ifelse(is.na(r$moran_I), NA, r$moran_I),
              ifelse(is.na(r$moran_p), NA, r$moran_p),
              r$moran_flag,
              r$cor_structure,
              # R² warning if approximate
              if (isFALSE(r$r2_decomp_reliable))
                paste0("\nR² approx. (cor!=none) | pseudo-R²=",
                       round(r$r2_gls_pseudo, 3))
              else ""
            ),
            # Axes labelled "standardised"
            x = "Distance to RD centre (standardised, z-score)",
            y = paste0(resp_lab, " (standardised, z-score)")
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
          # Subtitle notes the standardisation
          subtitle = paste0(
            "Spatial linear model (correlated residuals) | trait ~ distance_rd + ont | ",
            "All variables are within-species x site z-scores\n",
            "Line = model prediction at ont fixed to its median"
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
        cat("    ->", fname, "\n")
      }
    }
  }
}

# ----------------------------------------------------------------------------
# plot_gls_spatial
# Only the scatter section differs; forest plot and diagnostic unchanged
# Adds the `df` parameter for data reconstruction
# ----------------------------------------------------------------------------

plot_gls_spatial <- function(gls_results,
                             gls_summary,
                             df,                 # new parameter
                             species_pal = NULL,
                             export_dir  = NULL,
                             alpha       = 0.05,
                             ont_col     = "ont") {
  
  if (!requireNamespace("ggplot2",   quietly = TRUE)) stop("ggplot2 required")
  if (!requireNamespace("patchwork", quietly = TRUE)) stop("patchwork required")
  
  if (is.null(species_pal)) {
    sp_all      <- unique(gls_summary$species)
    species_pal <- setNames(scales::hue_pal()(length(sp_all)), sp_all)
  }
  
  resp_labels <- c(
    ultimate_tensile_strength = "UTS (MPa)",
    maximum_strain       = "εmax (%)",
    young_modulus             = "Ey (MPa)",
    density                   = "ρ (kg·m⁻³)",
    specific_modulus          = "E' (MPa·m³·kg⁻¹)"
  )
  
  responses_present <- unique(gls_summary$response)
  
  # ── 1. FOREST PLOT (adds a warning_r2 column) ────────────────────────────
  cat("  -> Forest plots β_distance ...\n")
  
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
      # Approximate-R² annotation on the forest plot
      ggplot2::geom_text(
        data = df_r |> dplyr::filter(!r2_decomp_reliable),
        ggplot2::aes(x = ci_low - 0.02, label = "~R²"),
        hjust = 1, size = 2.5, colour = "darkorange",
        vjust = -0.8
      ) +
      ggplot2::scale_shape_manual(
        name   = "Cor. structure",
        values = c(none = 21, Exp = 22, Gaus = 23, Spher = 24)
      ) +
      ggplot2::scale_size_manual(
        name   = "Signif. (Holm)",
        values = c("FALSE" = 2.5, "TRUE" = 4)
      ) +
      ggplot2::scale_colour_manual(values = species_pal, guide = "none") +
      ggplot2::scale_fill_manual(values = species_pal, name = "Species") +
      ggplot2::labs(
        title    = resp_lab,
        subtitle = paste0(
          "β_distance_rd (spatial linear model, controlled for ontogeny) | 95% analytical CI\n",
          "★ = signif. after Holm correction  |  ! = residual SAC  |  ~R² = approximate decomposition"
        ),
        x = "β distance to centre (standardised z-score)",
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
      cat("    ->", fname, "\n")
    }
  }
  
  # ── 2. SCATTER PLOTS — delegated to .build_scatter_gls ───────────────────
  cat("  -> Scatter plots trait ~ distance_rd ...\n")
  
  .build_scatter_gls(
    gls_results = gls_results,
    gls_summary = gls_summary,
    df          = df,           # pass the raw df
    species_pal = species_pal,
    export_dir  = export_dir,
    alpha       = alpha,
    resp_labels = resp_labels,
    ont_col     = ont_col
  )
  
  # ── 3. DIAGNOSTIC ─────────────────────────────────────────────────────────
  cat("  -> Diagnostic plot ...\n")
  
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
      name   = "Correlation\nstructure",
      values = c(none = "grey60", Exp = "#2166AC",
                 Gaus = "#4DAC26", Spher = "#D01C8B"),
      na.value = "grey85"
    ) +
    ggplot2::labs(title = "A — Selected correlation structure (AIC)",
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
      name   = "Residual SAC",
      values = c("FALSE" = "steelblue", "TRUE" = "firebrick"),
      labels = c("No", "Yes")
    ) +
    ggplot2::scale_size_continuous(name = "|Moran's I|", range = c(2, 9)) +
    ggplot2::labs(
      title    = "B — Moran's I on normalised model residuals",
      subtitle = paste0("Red = significant residual SAC (p < ", alpha, ")"),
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
      title = "Spatial linear model diagnostics",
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
    cat("    -> diagnostic_gls_cor_moran.png\n")
  }
  
  invisible(list(forest = NULL, scatter = NULL, diagnostic = p_diag))
}


# ============================================================================
# plot_swm_connectivity — visualises the connections of a SWM matrix
# per species x site
# ============================================================================

# ----------------------------------------------------------------------------
# .raw_edge_weight — raw (un-standardised) spatial weight as a function of edge
# distance, per SWM family. Used for the connectivity line width so that
# thickness reflects each matrix's DISTANCE DECAY (1/d, 1/d^2, exp(-d/tau)),
# not the row-standardised weight (which is confounded by the number of
# neighbours). For exponential families tau is recomputed from the coordinates
# exactly as the builder does; expdecay_topo uses the enclosure threshold `thr`.
# ----------------------------------------------------------------------------
.raw_edge_weight <- function(d, swm_name, coords, thr = NA_real_) {
  if (swm_name %in% c("inv_dist1", "min_conn1", "topo",
                      "delaunay", "gabriel", "relative")) return(1 / d)
  if (swm_name %in% c("inv_dist2", "min_conn2"))          return(1 / d^2)
  if (grepl("^expdecay", swm_name)) {
    knn1 <- spdep::knn2nb(spdep::knearneigh(coords, k = 1))
    nnd  <- unlist(spdep::nbdists(knn1, coords))
    tau  <- switch(swm_name,
                   expdecay_auto    = mean(nnd),
                   expdecay_topo    = thr,
                   NA_real_)
    if (!is.finite(tau) || tau <= 0) return(1 / d)   # safe fallback
    return(exp(-d / tau))
  }
  1 / d   # default
}

plot_swm_connectivity <- function(df,
                                  valid_keys,
                                  swm_list,
                                  swm_name           = "SWM",
                                  species_pal        = NULL,
                                  mc_centers         = NULL,
                                  topo_by_site       = NULL,
                                  wetland_zones      = NULL,
                                  thresholds_by_site = NULL,
                                  export_dir         = NULL,
                                  dpi                = 600) {
  
  plots_out <- list()
  
  for (key in valid_keys) {
    
    parsed <- .parse_key(key)
    sp     <- parsed$species
    st     <- parsed$site
    
    lw <- swm_list[[key]]
    if (is.null(lw)) { warning("Missing matrix for: ", key); next }
    
    df_ss <- df |>
      dplyr::filter(species == sp, site == st, !is.na(X_m), !is.na(Y_m))
    if (nrow(df_ss) < 2) next
    
    # ── Edge extraction ───────────────────────────────────────────────────
    nb  <- lw$neighbours
    wts <- lw$weights
    
    edges <- do.call(rbind, lapply(seq_along(nb), function(i) {
      neighbours_i <- nb[[i]]
      if (length(neighbours_i) == 0 || (length(neighbours_i) == 1 && neighbours_i == 0))
        return(NULL)
      data.frame(
        from   = i,
        to     = neighbours_i,
        weight = wts[[i]],
        x_from = df_ss$X_m[i],
        y_from = df_ss$Y_m[i],
        x_to   = df_ss$X_m[neighbours_i],
        y_to   = df_ss$Y_m[neighbours_i]
      )
    }))
    
    if (is.null(edges) || nrow(edges) == 0) {
      warning("No edge for: ", key); next
    }
    
    edges <- edges |>
      dplyr::mutate(key_edge = paste(pmin(from, to), pmax(from, to), sep = "-")) |>
      dplyr::distinct(key_edge, .keep_all = TRUE)

    # Raw distance-based weight for the line width (Option B): reflects the
    # matrix's distance decay, not the row-standardised weight w_ij.
    thr_site <- if (!is.null(thresholds_by_site))
      thresholds_by_site$spatial_threshold_m[thresholds_by_site$site == st] else NA_real_
    if (length(thr_site) != 1) thr_site <- NA_real_
    edges$d_edge <- sqrt((edges$x_to - edges$x_from)^2 + (edges$y_to - edges$y_from)^2)
    edges$raw_w  <- .raw_edge_weight(edges$d_edge, swm_name,
                                     as.matrix(df_ss[, c("X_m", "Y_m")]), thr_site)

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
    
    # ── Build — strict new_scale ordering ─────────────────────────────────
    p <- ggplot2::ggplot()
    
    # 1. Topo (no mapped fill/colour scale)
    if (has_topo)
      for (lyr in topo_by_site[[st]]$layers_path) p <- p + lyr
    
    # 2. Wetland → DISCRETE fill scale
    if (has_wetland) {
      wl <- .add_wetland_layer(wetland_zones[[st]], use_sf = FALSE, order = 5)
      p  <- p + wl$geom + wl$dummy + wl$fill_scale
    }
    
    # 3. Ring Ditch → new_scale("colour") then colour scale
    if (has_rd) {
      p  <- p + ggnewscale::new_scale("colour")
      rd <- .add_rd_enclosure_layers(topo_by_site[[st]]$rd_line_sf,
                                     use_sf = FALSE, order = 2)
      p  <- p + rd$geom + rd$colour_scale + rd$linetype_scale
    }
    
    # 4. Edges — FIXED colour (sp_col), mapped linewidth
    #    No mapped colour scale → no new_scale("colour") needed here
    p <- p +
      ggplot2::geom_segment(
        data    = edges,
        mapping = ggplot2::aes(
          x = x_from, y = y_from,
          xend = x_to, yend = y_to,
          linewidth = raw_w
        ),
        colour  = sp_col,
        alpha   = 0.45,
        lineend = "round"
      ) +
      ggplot2::scale_linewidth_continuous(
        name  = "Raw weight\n(distance decay)",
        range = c(0.3, 2.5)
      )
    
    # 5. new_scale("fill") before the nodes — isolates the wetland fill (discrete)
    #    from the degree fill (continuous)
    p <- p + ggnewscale::new_scale("fill")
    
    # 6. Nodes — CONTINUOUS fill (degree)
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
        name  = "Degree\n(n neighbours)",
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
    
    # 7. MC centre — new_scale("colour") to isolate from the RD enclosure
    if (has_center) {
      p  <- p + ggnewscale::new_scale("colour")
      mc <- .add_rd_center_layers(mc_centers, st, order = 4)
      p  <- p + mc$geom + mc$shape_scale + mc$colour_scale
    }
    
    # ── Annotations + theme ───────────────────────────────────────────────
    n_nodes     <- nrow(degree_df)
    n_edges     <- nrow(edges)
    mean_degree <- round(mean(degree_df$degree), 1)
    isolated    <- sum(degree_df$degree == 0)
    
    annot <- paste0(
      "n = ", n_nodes,
      " | edges = ", n_edges,
      " | mean degree = ", mean_degree,
      if (isolated > 0) paste0(" | [!] isolated = ", isolated) else ""
    )
    
    p <- p +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title    = paste0(
          stringr::str_to_title(sp), "  ·  ", st,
          "  —  Connectivity ", swm_name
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
      cat("[OK]", fname, "\n")
    }
  }
  
  invisible(plots_out)
}
# ============================================================================
# plot_all_swm_connectivity — multi-matrix wrapper over plot_swm_connectivity
# Iterates over all candidate matrices (including exponential decay
# expdecay_topo / expdecay_auto) and produces one connectivity map per
# matrix x species/site combination, stored in a per-matrix sub-folder.
# Also returns a comparison table (n edges, mean degree, % isolated) —
# useful to visually justify the SWM choice alongside the statistical
# vote (swm_mem_summary).
# ============================================================================

plot_all_swm_connectivity <- function(df,
                                      valid_keys,
                                      swm_candidates,
                                      species_pal        = NULL,
                                      mc_centers         = NULL,
                                      topo_by_site       = NULL,
                                      wetland_zones      = NULL,
                                      thresholds_by_site = NULL,
                                      export_dir         = NULL,
                                      dpi                = 600) {
  
  all_plots    <- list()
  summary_rows <- list()
  
  for (swm_name in names(swm_candidates)) {
    
    cat("\n--- Connectivity:", swm_name, "---\n")
    
    export_sub <- if (!is.null(export_dir)) file.path(export_dir, swm_name) else NULL
    
    plots_swm <- plot_swm_connectivity(
      df                 = df,
      valid_keys         = valid_keys,
      swm_list           = swm_candidates[[swm_name]],
      swm_name           = swm_name,
      species_pal        = species_pal,
      mc_centers         = mc_centers,
      topo_by_site       = topo_by_site,
      wetland_zones      = wetland_zones,
      thresholds_by_site = thresholds_by_site,
      export_dir         = export_sub,
      dpi                = dpi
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
    cat("[OK] swm_connectivity_summary.csv exported\n")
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
                                     pt_size_range       = c(2, 14),   # range if size_var is supplied
                                     size_var            = NULL,        # ontogenetic column (e.g. "ont")
                                     show_species_border = FALSE,
                                     export_dir          = NULL,
                                     dpi                 = 600) {
  
  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("patchwork required")
  
  plots_out <- list()
  
  # Global range of size_var (computed once over all df, for cross-site consistency)
  size_range_global <- if (!is.null(size_var) && size_var %in% names(df))
    range(df[[size_var]], na.rm = TRUE) else NULL
  
  for (resp in responses) {
    if (!resp %in% names(df)) { warning("Variable missing: ", resp); next }
    
    resp_label <- RESPONSE_LABELS_LONG[resp]
    
    df_resp <- df |>
      dplyr::filter(!is.na(.data[[resp]]), !is.na(X_m), !is.na(Y_m)) |>
      dplyr::mutate(val = .data[[resp]], species = as.character(species))
    
    if (nrow(df_resp) == 0) next
    
    # If size_var supplied: compute pt_size in the data frame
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
    
    # ── one panel per site ────────────────────────────────────────────────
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
      
      # New fill scale for the points
      p <- p + ggnewscale::new_scale("fill")
      
      # Points — size = pt_size_mapped (fixed or ontogenetic, already computed)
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
      
      # Fill gradient scale (identical to the original)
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
      
      # Size scale — clean legend with round breaks on raw ont values
      if (!is.null(size_var) && size_var %in% names(df_site)) {
        
        # Round breaks across the global range — 3 values
        raw_min   <- size_range_global[1]
        raw_max   <- size_range_global[2]
        raw_mid   <- mean(size_range_global)
        
        # Round to the nearest integer (or to 5 for a large range)
        magnitude <- 10 ^ floor(log10(raw_max - raw_min + 1e-9))
        step      <- max(1, round((raw_max - raw_min) / 2 / magnitude) * magnitude)
        b_low     <- round(raw_min / step) * step
        b_high    <- round(raw_max / step) * step
        b_mid     <- round(raw_mid / step) * step
        # Ensure the 3 breaks are distinct and within the range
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
              linetype  = 0,      # removes stray lines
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
    # ── end .raw_map_site_panel ───────────────────────────────────────────
    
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
          if (!is.null(size_var)) paste0(" | Size \u221d ", size_var) else "",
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
      cat("[OK] Raw map saved: raw_map_", resp, ".png\n", sep = "")
    }
    
    print(fig)
  }
  
  invisible(plots_out)
}

plot_r2_decomposition <- function(disentangling_results,
                                  species_pal = NULL,
                                  export_dir  = NULL,
                                  dpi         = 300) {
  
  # Extract the variance shares from the results
  rows <- lapply(names(disentangling_results), function(k) {
    r <- disentangling_results[[k]]
    data.frame(
      key            = k,
      site           = r$site,
      species        = r$species,
      response       = r$response,
      r2_dist_unique = max(0, r$r2_dist_unique, na.rm = TRUE),
      r2_ont_unique  = max(0, r$r2_ont_unique,  na.rm = TRUE),
      # Shared can be negative (suppression) — clipped to 0 for
      # stacking, and flagged with an annotation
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
                                    "Shared",
                                    "Ontogeny unique")),
      response  = dplyr::recode(response, !!!RESPONSE_LABELS),
      label     = paste0(species, "\n@", site)
    )
  
  comp_pal <- c(
    "Distance unique"  = "#534AB7",
    "Shared"           = "#FFD84D",
    "Ontogeny unique" = "#3CB371"
  )
  
  # One plot per response variable
  plots_out <- list()
  
  for (resp_short in unique(df_r2$response)) {
    
    df_plot <- df_r2 |> dplyr::filter(response == resp_short)
    if (nrow(df_plot) == 0) next
    
    # Annotate suppression cases (r2_shared_raw < 0)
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
      # R²_full as a point above the bar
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
      # Suppression annotation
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
        name   = "R² component"
      ) +
      ggplot2::facet_wrap(~ species, scales = "free_x", nrow = 1) +
      ggplot2::labs(
        title    = paste0("R² decomposition — ", resp_short),
        subtitle = paste0(
          "Purple = spatial-distance unique share  |  ",
          "Green = ontogeny unique share  |  ",
          "Yellow = shared variance  |  ○ = R²_full"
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
      cat("[OK] R² decomposition:", fname, "\n")
    }
    
    print(p)
  }
  
  invisible(plots_out)
}

# ============================================================================
# plot_mem_selection_summary
# Panel A: number of selected MEMs per combination (bars, sorted, coloured by
#           winning matrix, red outline = significant)
# Panel B: global vote — how often each matrix is "best_swm"
#           among significant combinations, with the associated mean R²adj
# ============================================================================

plot_mem_selection_summary <- function(swm_mem_summary,
                                       export_dir = NULL,
                                       dpi        = 300) {
  
  # ── Panel A: n_mem per combination ───────────────────────────────────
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
    ggplot2::scale_fill_brewer(palette = "Set2", name = "Selected SWM") +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::labs(
      title    = "Number of significant MEMs selected per model",
      subtitle = "Red outline = significant spatial structure (Sidak + forward.sel) | label = cumulative R²adj",
      x = NULL, y = "Number of selected MEMs (forward.sel)"
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 8, colour = "grey40"),
      panel.grid.major.y = ggplot2::element_blank()
    )
  
  # ── Panel B: global matrix vote ──────────────────────────────────────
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
      ggplot2::aes(label = paste0(n, " (", pct, "%)\nmean R²adj=", round(r2_mean, 2))),
      hjust = -0.05, size = 2.8
    ) +
    ggplot2::scale_fill_brewer(palette = "Set2") +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::labs(
      title = "Selected weight matrix — vote among significant combinations",
      x = NULL, y = "Number of species x site x trait combinations"
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 10),
      panel.grid.major.y = ggplot2::element_blank()
    )
  
  fig <- patchwork::wrap_plots(p_a, p_b, ncol = 1, heights = c(3, 1.4)) +
    patchwork::plot_annotation(
      title = "SWM / MEM selection (Bauman et al. 2018)",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13))
    )
  
  if (!is.null(export_dir)) {
    dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(
      file.path(export_dir, "mem_selection_summary.png"),
      plot = fig, width = 11, height = max(6, 0.35 * nrow(df_a) + 3),
      dpi = dpi, bg = "white"
    )
    cat("[OK] mem_selection_summary.png exported\n")
  }
  
  invisible(list(panel_A = p_a, panel_B = p_b, combined = fig))
}

# ============================================================================
# export_spatial_word_tables — publication-ready Word (.docx) tables of the
# spatial results of INTEREST only:
#   Table 1  SWM/MEM selection per combination (Bauman 2018): optimal SWM,
#            scale family, adjusted R2 — significant combinations only.
#   Table 2  Getis-Ord Gi* local clustering — combinations with >= 1 cluster.
#   Table 3  Spatial GLS distance-to-centre effect — significant only.
# flextable + officer, styled as the interspecific Word tables.
# ============================================================================
export_spatial_word_tables <- function(swm_mem_summary, getis_summary, gls_summary,
                                       export_dir, alpha = 0.05, focus = NULL) {
  # focus = list(species = "...", site = "...") restricts ALL tables to that
  # focal combination (the hypothesis target), regardless of significance.
  # When focus = NULL, tables fall back to "notable" rows (significant / with
  # clusters).

  stopifnot(requireNamespace("flextable", quietly = TRUE),
            requireNamespace("officer",   quietly = TRUE))
  if (!dir.exists(export_dir)) dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)

  foc <- function(df) if (!is.null(focus))
    dplyr::filter(df, species == focus$species, site == focus$site) else df

  trait_lab <- function(x) dplyr::recode(x,
    "ultimate_tensile_strength" = "UTS", "maximum_strain" = "εmax",
    "young_modulus" = "Ey", "density" = "ρ", "specific_modulus" = "E'")
  sp_lab <- function(x) dplyr::recode(as.character(x),
    "bacaba" = "O. bacaba", "bataua" = "O. bataua", "oleracea" = "E. oleracea",
    "paramaca" = "A. paramaca", "sciophilum" = "A. sciophilum")

  style_ft <- function(ft, caption) {
    ft |>
      flextable::set_caption(caption = caption) |>
      flextable::bold(part = "header") |>
      flextable::italic(j = "Species", part = "body") |>
      flextable::align(align = "center", part = "all") |>
      flextable::align(j = "Species", align = "left", part = "body") |>
      flextable::fontsize(size = 9, part = "all") |>
      flextable::font(fontname = "Times New Roman", part = "all") |>
      flextable::border_outer(part = "all", border = officer::fp_border(width = 1.5)) |>
      flextable::border_inner_h(part = "body", border = officer::fp_border(width = 0.5)) |>
      flextable::border_inner_v(part = "all",  border = officer::fp_border(width = 0.5)) |>
      flextable::autofit()
  }

  # --- Table 1: SWM/MEM selection per combination -----------------------------
  d1 <- foc(swm_mem_summary)
  if (is.null(focus)) d1 <- dplyr::filter(d1, overall_significant)
  t1 <- d1 |>
    dplyr::transmute(
      Species = sp_lab(species), Site = site, Trait = trait_lab(response),
      `Best SWM` = best_swm, `Scale family` = swm_family,
      `R2adj` = round(best_r2_adj, 3), `n MEM` = n_mem_best,
      Sig = ifelse(overall_significant, "*", "")) |>
    dplyr::arrange(Species, Site, Trait)

  # --- Table 2: Getis-Ord local clustering ------------------------------------
  d2 <- foc(getis_summary)
  if (is.null(focus)) d2 <- dplyr::filter(d2, (n_hotspot + n_coldspot) > 0)
  t2 <- d2 |>
    dplyr::transmute(
      Species = sp_lab(species), Site = site, Trait = trait_lab(response),
      `n total` = n_total, `n hotspot` = n_hotspot, `n coldspot` = n_coldspot,
      `max Z*` = max_Zstar, `min Z*` = min_Zstar) |>
    dplyr::arrange(Species, Site, Trait)

  # --- Table 3: spatial GLS distance effect (significant by the raw p) --------
  # One model = one p-value: the raw parametric GLS p (no multiple-testing
  # correction), matching the a-priori distance hypothesis per trait.
  d3 <- foc(gls_summary)
  if (is.null(focus)) d3 <- dplyr::filter(d3, !is.na(p_param) & p_param < alpha)
  t3 <- d3 |>
    dplyr::transmute(
      Species = sp_lab(species), Site = site, Trait = trait_lab(response),
      `beta dist.` = round(beta_distance, 3), SE = round(se_distance, 3),
      p   = signif(p_param, 3),
      Sig = dplyr::case_when(p_param < 0.001 ~ "***", p_param < 0.01 ~ "**",
                             p_param < 0.05 ~ "*", TRUE ~ ""),
      `resid. SAC` = ifelse(sac_residuelle, "yes", "no")) |>
    dplyr::arrange(Species, Site, Trait)

  ft <- function(df, cap) if (nrow(df) > 0) style_ft(flextable::flextable(df), cap) else NULL

  ft1 <- ft(t1, "Table 1. SWM/MEM selection per species x site x trait (Bauman 2018): optimal spatial weighting matrix, scale family and adjusted R2. Significant combinations only.")
  ft2 <- ft(t2, "Table 2. Getis-Ord Gi* local clustering (topo_binary: a uniform binary distance band at the ring-ditch enclosure radius r = sqrt(A/pi)): number of hotspot / coldspot individuals (|Z| > 1.96, 999 permutations). Combinations with at least one significant cluster.")
  ft3 <- ft(t3, "Table 3. Distance-to-centre effect on mechanical traits from a linear model with spatially correlated residuals. beta = the standardised distance-to-ring-ditch coefficient (b1 in Eq. 3 of the main text); with SE and the raw Wald p-value. Significant effects only (raw p < 0.05); resid. SAC = residual spatial autocorrelation (Moran on the model residuals).")

  add_tbl <- function(doc, title, ftx) {
    doc <- officer::body_add_par(doc, title, style = "heading 2")
    doc <- if (is.null(ftx))
             officer::body_add_par(doc, "No results of interest.", style = "Normal")
           else flextable::body_add_flextable(doc, ftx)
    officer::body_add_par(doc, "", style = "Normal")
  }

  doc <- officer::read_docx()
  doc <- add_tbl(doc, "Table 1. SWM/MEM selection per combination (Bauman 2018)", ft1)
  doc <- add_tbl(doc, "Table 2. Getis-Ord local clustering",                      ft2)
  doc <- add_tbl(doc, "Table 3. Distance-to-centre effect (spatial linear model)", ft3)

  target <- file.path(export_dir, "SPATIAL_TABLES_WORD.docx")
  print(doc, target = target)
  cat("[OK] Spatial Word tables saved:", target, "\n")
  invisible(target)
}

# ============================================================================
# export_getis_fwer_supp — SUPPLEMENTARY / OPTIONAL (not used by the Getis maps
# nor by the reported analysis). Per-point Getis-Ord Gi* p-values with a
# family-wise error-rate (FWER) correction, following Ord & Getis (1995, §6).
#
# For each map = (species x site x response), the n local Gi* statistics form a
# family of n dependent tests (the "search for hot spots", §6). Per point we add:
#   p_perm        raw two-sided permutation p (999 sims) — the base p-value
#   p_sidak       Sidak-adjusted FWER p:  1 - (1 - p_perm)^n
#   p_bonf        Bonferroni-adjusted FWER p:  min(1, n * p_perm)
#   z_crit_sidak  per-family critical |Z| for the normal reference (their Table 3):
#                 z = qnorm(1 - alpha1/2),  alpha1 = 1 - (1 - alpha)^(1/n)
#   sig_*         FWER decisions at `alpha`
#
# CAVEATS (Ord & Getis 1995): the Sidak/Bonferroni bound is CONSERVATIVE because
# the Gi* are positively correlated (§5) — it is a lower bound on significance.
# It is the frame for an UNFOCUSED whole-map scan; for the FOCUSED ring-ditch
# hypothesis the confirmatory test is the spatial GLS, not this scan. The family
# is one trait map (species x site x response); it does NOT correct across traits.
# ============================================================================
export_getis_fwer_supp <- function(getis_df,
                                   export_dir = NULL,
                                   alpha      = 0.05,
                                   matrix_lab = NA_character_) {

  stopifnot(all(c("species", "site", "response", "Gistar_Z", "Gistar_P")
                %in% names(getis_df)))

  pts <- getis_df |>
    dplyr::filter(!is.na(Gistar_Z), !is.na(Gistar_P)) |>
    dplyr::group_by(species, site, response) |>
    dplyr::mutate(
      n_family     = dplyr::n(),
      alpha1       = 1 - (1 - alpha)^(1 / n_family),
      z_crit_sidak = round(stats::qnorm(1 - alpha1 / 2), 3),
      p_perm       = Gistar_P,
      p_sidak      = 1 - (1 - Gistar_P)^n_family,
      p_bonf       = pmin(1, n_family * Gistar_P),
      sig_raw      = Gistar_P < alpha,
      sig_sidak    = p_sidak  < alpha,
      sig_bonf     = p_bonf   < alpha,
      sig_Zsidak   = abs(Gistar_Z) > z_crit_sidak
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(matrix_used = matrix_lab) |>
    dplyr::select(matrix_used, species, site, response,
                  dplyr::any_of(c("obs_id", "X_m", "Y_m", "value")),
                  n_family, Gistar_Z, z_crit_sidak,
                  p_perm, p_sidak, p_bonf,
                  sig_raw, sig_sidak, sig_bonf, sig_Zsidak) |>
    dplyr::arrange(species, site, response, dplyr::desc(abs(Gistar_Z)))

  summ <- pts |>
    dplyr::group_by(species, site, response) |>
    dplyr::summarise(
      n            = dplyr::first(n_family),
      z_crit_sidak = dplyr::first(z_crit_sidak),
      n_sig_raw    = sum(sig_raw,   na.rm = TRUE),
      n_sig_sidak  = sum(sig_sidak, na.rm = TRUE),
      n_sig_bonf   = sum(sig_bonf,  na.rm = TRUE),
      min_p_sidak  = round(min(p_sidak, na.rm = TRUE), 4),
      max_absZ     = round(max(abs(Gistar_Z), na.rm = TRUE), 2),
      .groups = "drop") |>
    dplyr::arrange(species, site, response)

  if (!is.null(export_dir)) {
    if (!dir.exists(export_dir)) dir.create(export_dir, recursive = TRUE)
    tag <- if (is.na(matrix_lab) || matrix_lab == "") "" else paste0("_", matrix_lab)
    write.csv(pts,  file.path(export_dir, paste0("getis_FWER", tag, "_points.csv")),
              row.names = FALSE)
    write.csv(summ, file.path(export_dir, paste0("getis_FWER", tag, "_summary.csv")),
              row.names = FALSE)
    cat("[OK] Getis FWER (Sidak) supplementary CSVs written to", export_dir, "\n")
  }
  invisible(list(points = pts, summary = summ))
}

# ============================================================================
# export_getis_sensitivity_word — SUPPLEMENTARY Word (.docx) tables for the
# Getis-Ord SWM sensitivity over the bounded / paper-coherent candidate set.
#   Table S1  neighbourhood audit (n >> m, isolates) — criteria compliance
#   Table S2  Gi* hot+cold robustness across the candidate matrices
#
# comparison_df : output of run_getis_matrix_comparison()
# neigh_df      : rbind of swm_neighbourhood_diag() with a `matrix` column
# matrices      : ordered candidate names (columns of Table S2)
# band_mat/graph_mat : representative names for the S1 two groups
# ============================================================================
export_getis_sensitivity_word <- function(comparison_df, neigh_df,
                                          export_dir,
                                          matrices  = c("topo_binary","topo",
                                                        "min_conn1","min_conn2"),
                                          band_mat  = "topo",
                                          graph_mat = "min_conn1") {

  stopifnot(requireNamespace("flextable", quietly = TRUE),
            requireNamespace("officer",   quietly = TRUE))
  if (!dir.exists(export_dir)) dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)

  trait_lab <- function(x) dplyr::recode(x,
    "ultimate_tensile_strength" = "UTS", "maximum_strain" = "εmax",
    "young_modulus" = "Ey", "density" = "ρ", "specific_modulus" = "E'")
  sp_lab <- function(x) dplyr::recode(as.character(x),
    "bacaba" = "O. bacaba", "bataua" = "O. bataua", "oleracea" = "E. oleracea",
    "paramaca" = "A. paramaca", "sciophilum" = "A. sciophilum")

  style_ft <- function(ft, caption) {
    ft |>
      flextable::set_caption(caption = caption) |>
      flextable::bold(part = "header") |>
      flextable::italic(j = "Species", part = "body") |>
      flextable::align(align = "center", part = "all") |>
      flextable::align(j = "Species", align = "left", part = "body") |>
      flextable::fontsize(size = 9, part = "all") |>
      flextable::font(fontname = "Times New Roman", part = "all") |>
      flextable::border_outer(part = "all", border = officer::fp_border(width = 1.5)) |>
      flextable::border_inner_h(part = "body", border = officer::fp_border(width = 0.5)) |>
      flextable::border_inner_v(part = "all",  border = officer::fp_border(width = 0.5)) |>
      flextable::autofit()
  }

  # --- Table S1: neighbourhood audit (band vs min-connected) ------------------
  band  <- neigh_df |> dplyr::filter(matrix == band_mat)
  graph <- neigh_df |> dplyr::filter(matrix == graph_mat)
  s1 <- band |>
    dplyr::transmute(Species = sp_lab(species), Site = site, n = n,
                     `Band m_med` = m_med, `Band iso` = n_iso,
                     `Band m/n` = m_over_n) |>
    dplyr::left_join(
      graph |> dplyr::transmute(Species = sp_lab(species), Site = site,
                                `MinConn m_med` = m_med, `MinConn iso` = n_iso,
                                `MinConn m/n` = m_over_n),
      by = c("Species", "Site")) |>
    dplyr::arrange(Species, Site)

  # --- Table S2: Gi* robustness (n_sig |Z| with permutation count in parens) --
  s2_long <- comparison_df |>
    dplyr::mutate(matrix = as.character(matrix),
                  cell = paste0(n_sig, " (", n_perm_sig, ")")) |>
    dplyr::select(species, site, response, matrix, cell, n_sig)
  keep <- s2_long |>
    dplyr::group_by(species, site, response) |>
    dplyr::summarise(tot = sum(n_sig, na.rm = TRUE), .groups = "drop") |>
    dplyr::filter(tot > 0)
  s2 <- s2_long |>
    dplyr::semi_join(keep, by = c("species", "site", "response")) |>
    dplyr::select(-n_sig) |>
    tidyr::pivot_wider(names_from = matrix, values_from = cell) |>
    dplyr::transmute(Species = sp_lab(species), Site = site,
                     Trait = trait_lab(response),
                     dplyr::across(dplyr::any_of(matrices))) |>
    dplyr::arrange(Species, Site, Trait)

  ft <- function(df, cap) if (nrow(df) > 0) style_ft(flextable::flextable(df), cap) else NULL
  ft1 <- ft(s1, paste0(
    "Table S1. Neighbourhood diagnostics of the bounded Getis-Ord candidate matrices. ",
    "n = points; m_med = median neighbours; iso = isolates; m/n = median neighbours / n ",
    "(small = local, n >> m). 'Band' = enclosure-radius band (topo, topo_binary, identical ",
    "connectivity); 'MinConn' = minimum-connected graph (min_conn1/2, identical connectivity). ",
    "Isolates get an undefined Gi* (conservative); m/n near 1 indicates a near-complete graph."))
  ft2 <- ft(s2, paste0(
    "Table S2. Getis-Ord Gi* robustness across the bounded distance-based matrices. ",
    "Each cell: number of significant individuals |Z| > 1.96 (hot + cold), with the ",
    "999-permutation-significant count in parentheses. Combinations with at least one ",
    "significant spot. topo_binary = binary band (Getis & Ord 1992); topo = inverse-distance ",
    "band; min_conn1/2 = minimum-connected graph (1/d, 1/d2)."))

  add_tbl <- function(doc, title, ftx) {
    doc <- officer::body_add_par(doc, title, style = "heading 2")
    doc <- if (is.null(ftx))
             officer::body_add_par(doc, "No results.", style = "Normal")
           else flextable::body_add_flextable(doc, ftx)
    officer::body_add_par(doc, "", style = "Normal")
  }

  doc <- officer::read_docx()
  doc <- add_tbl(doc, "Table S1. Neighbourhood diagnostics (candidate audit)",  ft1)
  doc <- add_tbl(doc, "Table S2. Gi* robustness across bounded SWMs",           ft2)

  target <- file.path(export_dir, "SPATIAL_GETIS_SENSITIVITY_SUPP.docx")
  print(doc, target = target)
  cat("[OK] Getis sensitivity Word tables saved:", target, "\n")
  invisible(target)
}

# ============================================================================
# extract_swm_scores — long table of the per-SWM adjusted R2 (all candidates)
# for every species x site x trait, from the raw run_swm_selection_bauman()
# output. Uses the global-test R2 (full MEM model) so ALL candidate SWMs are
# comparable, plus the Sidak-significance flag.
# ============================================================================
extract_swm_scores <- function(swm_selection) {
  dplyr::bind_rows(lapply(swm_selection, function(res) {
    gt <- res$global_tests
    if (is.null(gt) || length(gt) == 0) return(NULL)
    dplyr::bind_rows(lapply(names(gt), function(sw) {
      g <- gt[[sw]]
      data.frame(species  = res$species, site = res$site, response = res$response,
                 swm_name = sw,
                 r2_adj   = as.numeric(g$r2_adj_global),
                 global_p = as.numeric(g$p_value),
                 significant = isTRUE(g$significant),
                 best     = !is.na(res$best_swm) && sw == res$best_swm,
                 stringsAsFactors = FALSE)
    }))
  }))
}

# ============================================================================
# plot_swm_scores_by_combination — one figure per species x site: adjusted R2
# of each candidate SWM, faceted by trait (vertically stacked), 180 mm wide,
# shared legend (SWM family + Sidak significance). Lets one read, per trait,
# which neighbourhood scheme / scale captures the spatial structure.
# ============================================================================
plot_swm_scores_by_combination <- function(scores_df, export_dir = NULL,
                                           width_mm = 180, dpi = 300) {
  if (is.null(scores_df) || nrow(scores_df) == 0) {
    warning("Empty swm scores — nothing to plot."); return(invisible(NULL))
  }
  if (!is.null(export_dir)) dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)

  swm_order <- c("min_conn1", "topo", "delaunay", "gabriel", "relative",
                 "inv_dist1", "expdecay_auto")

  scores_df <- scores_df |>
    dplyr::mutate(
      Family   = .matrix_category(swm_name),
      swm_name = factor(swm_name, levels = intersect(swm_order, unique(swm_name))),
      Trait    = dplyr::recode(response, !!!RESPONSE_LABELS)
    )

  plots <- list()
  combos <- unique(scores_df[, c("species", "site")])

  for (i in seq_len(nrow(combos))) {
    sp <- combos$species[i]; st <- combos$site[i]
    d  <- dplyr::filter(scores_df, species == sp, site == st)
    if (nrow(d) == 0) next

    p <- ggplot2::ggplot(
        d, ggplot2::aes(x = swm_name, y = r2_adj, fill = Family, alpha = significant)) +
      ggplot2::geom_col(colour = "grey30", linewidth = 0.2, width = 0.72) +
      ggplot2::facet_wrap(~ Trait, ncol = 1, strip.position = "right") +
      ggplot2::scale_alpha_manual(
        values = c(`TRUE` = 1, `FALSE` = 0.35), breaks = c(TRUE, FALSE),
        labels = c("significant (Šidák)", "n.s."), name = NULL,
        drop = FALSE) +
      ggplot2::labs(
        title = paste0(stringr::str_to_title(sp), "  ·  ", st),
        subtitle = "Adjusted R² of the MEM model per candidate SWM",
        x = NULL, y = "Adjusted R²", fill = "SWM family") +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::theme(
        legend.position = "bottom",
        legend.box      = "vertical",
        axis.text.x     = ggplot2::element_text(angle = 30, hjust = 1, size = 8),
        strip.text.y    = ggplot2::element_text(angle = 0, face = "bold"),
        panel.grid.major.x = ggplot2::element_blank()) +
      ggplot2::guides(fill  = ggplot2::guide_legend(order = 1, override.aes = list(alpha = 1)),
                      alpha = ggplot2::guide_legend(order = 2))

    plots[[paste(sp, st, sep = "_")]] <- p

    if (!is.null(export_dir)) {
      n_tr   <- dplyr::n_distinct(d$Trait)
      h_mm   <- 45 + 33 * n_tr                 # base (title+legend) + per-facet
      ggplot2::ggsave(
        file.path(export_dir, paste0("swm_scores_", sp, "_", st, ".png")),
        plot = p, width = width_mm, height = h_mm, units = "mm",
        dpi = dpi, bg = "white", limitsize = FALSE)
      cat("[OK] swm_scores figure:", sp, "@", st, "\n")
    }
  }
  invisible(plots)
}
