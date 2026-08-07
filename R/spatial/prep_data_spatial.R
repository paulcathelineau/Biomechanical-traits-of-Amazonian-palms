# ==============================================================================
# prep_data_spatial.R
#
# Data preparation for the spatial biomechanics analysis:
#   1. Import / cleaning of the raw biomechanics + morphology data
#   2. Ontogenetic proxy variable (`ont`)
#   3. UTM projection of coordinates
#   4. Ring-ditch (MC) centre coordinates
#   5. Distance of each individual to its site centre
#   6. Site-level spatial threshold (enclosure polygon radius)
#   7. Coordinates split by site (for the spatial weight matrices)
# ==============================================================================

library(dplyr)
library(stringr)
library(readxl)
library(janitor)
library(sf)

# ------------------------------------------------------------------------------
# 1. IMPORT / CLEANING
# ------------------------------------------------------------------------------

#' Import and clean the biomechanics dataset
#'
#' Reads the morphology (sheet 1) and biomechanics (sheet 2) sheets of the
#' Excel workbook, joins them on a shared `base_id`, derives the replicate
#' number from the sample ID, NA's the tensile-derived traits of the two
#' identified truncated-tensile-test coupons (same exclusion as the
#' interspecific/intraspecific pipelines), and optionally aggregates
#' technical replicates by taking the mean of each mechanical variable.
#'
#' @param xls_file             Path to the Excel workbook (morphology +
#'                              biomechanics sheets).
#' @param scale_deformation     If `TRUE`, `maximum_strain` is divided by 100
#'                              (percentage -> proportion).
#' @param include_deformation   If `FALSE`, `maximum_strain` is dropped from
#'                              the output.
#' @param aggregate_replicates  If `TRUE`, technical replicates sharing the
#'                              same `base_id` are averaged into one row per
#'                              individual.
#'
#' @return A data.frame / tibble, one row per sample (or per individual if
#'   `aggregate_replicates = TRUE`).
prepare_data <- function(xls_file,
                         scale_deformation    = FALSE,
                         include_deformation  = TRUE,
                         aggregate_replicates = TRUE) {
  
  morpho  <- read_excel(xls_file, sheet = 1) |> clean_names()
  biomech <- read_excel(xls_file, sheet = 2) |> clean_names()
  
  # `base_id` is the individual-level identifier shared between sheets;
  # hyphens are normalised to underscores to match the biomechanics sheet.
  morpho2 <- morpho |>
    mutate(base_id = gsub("-", "_", non_redundant_palm_id, fixed = TRUE))
  
  # Replicate samples are suffixed "_<n>" (e.g. "MC87_012_1"); split that
  # suffix off to recover the individual's base_id and replicate number.
  biomech2 <- biomech |>
    mutate(
      base_id = sub("_(\\d+)$", "", sample_id),
      replica = as.integer(sub(".*_(\\d+)$", "\\1", sample_id))
    )
  
  if (scale_deformation && "maximum_strain" %in% names(biomech2)) {
    biomech2 <- biomech2 |>
      mutate(maximum_strain = maximum_strain / 100)
  }
  
  df <- biomech2 |>
    left_join(morpho2, by = "base_id") |>
    mutate(
      base_id   = factor(base_id),
      species   = factor(species),
      site      = factor(site),
      elevation = elevation_when_available |>
        str_replace_all(",", ".") |>
        str_replace_all("[^0-9\\.]", "") |>
        as.numeric()
    )
  
  if (!include_deformation && "maximum_strain" %in% names(df)) {
    df <- df |> select(-maximum_strain)
  }

  # Truncated tensile tests -- propagated from the interspecific/intraspecific
  # pipelines (see prep_data_intraspecific.R step 1b): these two coupons
  # stopped before rupture (strain range < 0.002; the stress-strain curve
  # never reached failure), so their tensile-derived values (Ey, UTS, strain
  # at rupture, specific modulus) are invalid measurement errors. Density is a
  # separate mass/volume measurement and is retained. Applied BEFORE replicate
  # aggregation so the per-individual mean below is computed only from the
  # remaining valid replicates (mean(..., na.rm = TRUE)).
  bad_tensile_samples <- c("GALB_0126_3", "GALB_0116_1")
  df <- df |>
    mutate(across(
      any_of(c("young_modulus", "ultimate_tensile_strength",
               "maximum_strain", "specific_modulus")),
      ~ ifelse(sample_id %in% bad_tensile_samples, NA_real_, .x)
    ))

  if (aggregate_replicates) {
    
    biomech_vars <- c(
      "ultimate_tensile_strength",
      "maximum_strain",
      "young_modulus",
      "density",
      "specific_modulus"
    )
    biomech_vars <- biomech_vars[biomech_vars %in% names(df)]
    
    df <- df |>
      group_by(base_id, species, site) |>
      summarise(
        longitude_x_e         = first(longitude_x_e),
        latitude_y_n          = first(latitude_y_n),
        elevation              = first(elevation),
        ring_ditch_enclosure    = first(ring_ditch_enclosure),
        # -- Ontogenetic variables (kept as-is before add_ont() runs) -------
        # `height` is the standard proxy for all species except paramaca.
        height                          = first(height),
        # `length_of_the_longest_rachis_m` is the proxy used for paramaca.
        length_of_the_longest_rachis_m  = first(length_of_the_longest_rachis_m),
        across(all_of(biomech_vars), ~ mean(.x, na.rm = TRUE)),
        .groups = "drop"
      )
    
    return(df)
  }
  
  return(df)
}

# ------------------------------------------------------------------------------
# 2. ONTOGENETIC PROXY VARIABLE
# ------------------------------------------------------------------------------

#' Add the ontogenetic proxy variable `ont`
#'
#' For every species except paramaca, `ont` is the stipe height (`height`).
#' Paramaca is frequently acaulescent (no measurable stipe), so its
#' ontogenetic stage is instead proxied by the length of its longest rachis
#' (`length_of_the_longest_rachis_m`). Both variables track the same
#' underlying gradient (juvenile -> adult) but are measured on different
#' scales, so:
#'
#'   - `ont` must always be centred and scaled (`scale(ont)`) before being
#'     used in any multi-species model, since the raw ranges are not
#'     comparable across species.
#'   - `ont` should be interpreted as a *relative* ontogenetic stage, not as
#'     an absolute physical measurement.
#'
#' @param df A data.frame produced by `prepare_data()`, containing a
#'   `species` column.
#'
#' @return `df` with an added `ont` column (`NA` where the source value was
#'   missing or invalid).
add_ont <- function(df) {
  
  stopifnot("species" %in% names(df))
  
  # -- Clean `height` --------------------------------------------------------
  # `height` is stored as character in the raw data ("NA", "NAP", "NACC", ...).
  height_clean <- suppressWarnings(
    dplyr::case_when(
      is.na(df$height)                              ~ NA_real_,
      trimws(df$height) %in% c("NA", "NACC", "", " ") ~ NA_real_,
      trimws(df$height) == "NAP"                     ~ 0,
      TRUE                                            ~ as.numeric(df$height)
    )
  )
  
  # -- Clean `length_of_the_longest_rachis_m` --------------------------------
  rachis_clean <- suppressWarnings(
    dplyr::case_when(
      is.na(df$length_of_the_longest_rachis_m)                              ~ NA_real_,
      trimws(df$length_of_the_longest_rachis_m) %in% c("NA", "NACC", "", " ") ~ NA_real_,
      trimws(df$length_of_the_longest_rachis_m) == "NAP"                     ~ 0,
      TRUE ~ as.numeric(df$length_of_the_longest_rachis_m)
    )
  )
  
  # -- Assign proxy by species -------------------------------------------------
  df$ont <- dplyr::if_else(
    as.character(df$species) == "paramaca",
    rachis_clean,
    height_clean
  )
  
  # -- Coverage report ---------------------------------------------------------
  n_total  <- nrow(df)
  n_ont_ok <- sum(!is.na(df$ont))
  
  sp_coverage <- df |>
    dplyr::group_by(species) |>
    dplyr::summarise(
      proxy     = dplyr::if_else(
        dplyr::first(as.character(species)) == "paramaca",
        "rachis_length", "height"
      ),
      n         = dplyr::n(),
      n_ont     = sum(!is.na(ont)),
      pct_ont   = round(n_ont / n * 100, 1),
      ont_range = paste0(
        "[", round(min(ont, na.rm = TRUE), 2), " ; ",
        round(max(ont, na.rm = TRUE), 2), "]"
      ),
      .groups = "drop"
    )
  
  message("\n\U0001f33f Ontogenetic variable `ont` added.")
  message("  Overall coverage: ", n_ont_ok, " / ", n_total,
          " individuals (", round(n_ont_ok / n_total * 100, 1), "%)")
  message("  \u26a0\ufe0f  `ont` is homogeneous as a *proxy* (developmental stage), ",
          "not as a physical unit.")
  message("     -> Always use scale(ont) in multi-species models.")
  print(sp_coverage)
  
  return(df)
}

# ------------------------------------------------------------------------------
# 3. UTM PROJECTION
# ------------------------------------------------------------------------------

#' Project longitude/latitude coordinates to UTM
#'
#' @param df       A data.frame containing `lon_col` and `lat_col` (WGS84).
#' @param lon_col  Name of the longitude column.
#' @param lat_col  Name of the latitude column.
#' @param utm_epsg EPSG code of the target UTM zone.
#'
#' @return `df` with two added columns, `X_m` and `Y_m` (metres, UTM).
add_xy_coordinates <- function(df,
                               lon_col  = "longitude_x_e",
                               lat_col  = "latitude_y_n",
                               utm_epsg = 32622) {
  
  stopifnot(all(c(lon_col, lat_col) %in% names(df)))
  
  sf_points <- st_as_sf(df, coords = c(lon_col, lat_col), crs = 4326, remove = FALSE)
  sf_points <- st_transform(sf_points, utm_epsg)
  coords    <- st_coordinates(sf_points)
  
  df$X_m <- coords[, 1]
  df$Y_m <- coords[, 2]
  
  return(df)
}

# ------------------------------------------------------------------------------
# 4. RING-DITCH (MC) CENTRE COORDINATES
# ------------------------------------------------------------------------------

#' Build a table of site (ring-ditch) centre coordinates in UTM
#'
#' @param df       Unused directly, kept for interface consistency with the
#'                 rest of the pipeline.
#' @param site     Character vector of site names.
#' @param lon,lat  Numeric vectors of longitude/latitude (WGS84), same length
#'                 and order as `site`.
#' @param utm_epsg EPSG code of the target UTM zone.
#'
#' @return A data.frame with columns `site`, `X_m`, `Y_m`.
mc_centers <- function(df, site, lon, lat, utm_epsg = 32622) {
  
  centers    <- data.frame(site = site, lon = lon, lat = lat)
  centers_sf <- st_as_sf(centers, coords = c("lon", "lat"), crs = 4326)
  centers_sf <- st_transform(centers_sf, utm_epsg)
  coords     <- st_coordinates(centers_sf)
  
  centers$X_m  <- coords[, 1]
  centers$Y_m  <- coords[, 2]
  centers$site <- factor(centers$site)
  
  return(centers[, c("site", "X_m", "Y_m")])
}

# ------------------------------------------------------------------------------
# 5. DISTANCE TO SITE CENTRE
# ------------------------------------------------------------------------------

#' Add each individual's Euclidean distance to its site centre
#'
#' @param df        A data.frame with `site`, `X_m`, `Y_m` columns.
#' @param centers_m A data.frame as returned by `mc_centers()`
#'                  (`site`, `X_m`, `Y_m`).
#'
#' @return `df` with an added `distance_rd` column (metres).
add_distance_to_centers <- function(df, centers_m) {
  
  stopifnot(all(c("site", "X_m", "Y_m") %in% names(df)))
  
  df <- df |>
    mutate(
      distance_rd = sqrt(
        (X_m - centers_m$X_m[match(site, centers_m$site)])^2 +
          (Y_m - centers_m$Y_m[match(site, centers_m$site)])^2
      )
    )
  
  return(df)
}

# ------------------------------------------------------------------------------
# 6. SITE-LEVEL SPATIAL THRESHOLD (ENCLOSURE POLYGON RADIUS)
# ------------------------------------------------------------------------------

#' Equivalent-area radius of the ring-ditch enclosure, per site
#'
#' The spatial threshold used by the `topo` matrix (Getis-Ord) is the radius of
#' the circle with the SAME AREA as the enclosure polygon, r = sqrt(area / pi).
#' It is computed directly from the RD enclosure POLYGON geometry — independent
#' of palm sampling and of the polygon's vertex density — which is more
#' defensible than the maximum palm distance-to-centre used previously.
#'
#' @param xls_rd   Path to the "RD centers_enclosures" workbook.
#' @param sites    Sites with an enclosure polygon (default GALB / MC87 / NOUR).
#' @param crs_utm  Projected CRS for the area computation (UTM 22N, metres).
#'
#' @return data.frame(site, r_eqarea_m, spatial_threshold_m); the threshold
#'   equals the equivalent-area radius (band d = r).
compute_enclosure_radius <- function(xls_rd,
                                     sites   = c("GALB", "MC87", "NOUR"),
                                     crs_utm = 32622) {
  stopifnot(requireNamespace("readxl", quietly = TRUE),
            requireNamespace("sf",     quietly = TRUE))

  LON <- "Longitude X (E) degré décimal WGS84"
  LAT <- "Latitude Y (N) degré décimal WGS84"
  rd  <- readxl::read_excel(xls_rd)

  dplyr::bind_rows(lapply(sites, function(s) {
    pp   <- as.data.frame(rd[rd$Site == s & rd$Type == "RD enclosure polygon",
                             c(LON, LAT)])
    ring <- as.matrix(pp)                                # col1 = lon (x), col2 = lat (y)
    if (any(ring[1, ] != ring[nrow(ring), ])) ring <- rbind(ring, ring[1, ])
    poly <- sf::st_transform(
      sf::st_sfc(sf::st_polygon(list(ring)), crs = 4326), crs_utm)
    r <- round(sqrt(as.numeric(sf::st_area(poly)) / pi), 1)
    data.frame(site = s, r_eqarea_m = r, spatial_threshold_m = r)
  }))
}

# ------------------------------------------------------------------------------
# 7. COORDINATES SPLIT BY SITE
# ------------------------------------------------------------------------------

#' Split coordinates into a list of data.frames, one per site
#'
#' Used as the input format expected by the spatial weight matrix builders
#' in `spatial_model.R`.
#'
#' @param df       A data.frame with `site_col`, `x_col`, `y_col`.
#' @param site_col Name of the site column.
#' @param x_col    Name of the X (easting) column.
#' @param y_col    Name of the Y (northing) column.
#'
#' @return A named list of data.frames (one per site), each with columns
#'   `x_col`, `y_col`. Rows with missing coordinates are dropped.
build_coords_by_site <- function(df,
                                 site_col = "site",
                                 x_col    = "X_m",
                                 y_col    = "Y_m") {
  
  stopifnot(all(c(site_col, x_col, y_col) %in% names(df)))
  
  df <- df |>
    filter(!is.na(.data[[x_col]]), !is.na(.data[[y_col]]))
  
  split(df[, c(x_col, y_col)], df[[site_col]])
}