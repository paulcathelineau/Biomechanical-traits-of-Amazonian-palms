# spatial_model.R ---------------------------------------------------------------
library(dplyr)
library(spdep)

# ----------------------------------------------------------------------
# 3. Matrices de distances euclidiennes
# ----------------------------------------------------------------------

build_distance_matrices <- function(coords_by_site,
                                    x_col = "X_m",
                                    y_col = "Y_m") {
  
  lapply(coords_by_site, function(d) {
    coords <- as.matrix(d[, c(x_col, y_col)])
    D <- as.matrix(dist(coords, method = "euclidean"))
    diag(D) <- 0
    D
  })
}

# ----------------------------------------------------------------------
# 4. Matrices de connectivité (seuil)
# ----------------------------------------------------------------------

build_connectivity_matrices <- function(dist_by_site,
                                        thresholds_by_site,
                                        site_col = "site") {
  
  mapply(function(D, s) {
    
    d_thresh <- thresholds_by_site |>
      filter(.data[[site_col]] == s) |>
      pull(spatial_threshold_m)
    
    if (length(d_thresh) != 1 || is.na(d_thresh)) {
      stop("Seuil invalide pour le site : ", s)
    }
    
    (D > 0 & D <= d_thresh) * 1
    
  }, dist_by_site, names(dist_by_site), SIMPLIFY = FALSE)
}

# ----------------------------------------------------------------------
# 6. Matrice de pondération binaire (connectivité)
# ----------------------------------------------------------------------

build_weights_binary <- function(connectivity_by_site) {
  
  lapply(connectivity_by_site, function(M) {
    mat2listw(M, style = "W", zero.policy = TRUE)
  })
}

# ----------------------------------------------------------------------
# 7. Matrices de pondération par distance (avec ou sans seuil)
# ----------------------------------------------------------------------

build_weights_inverse_distance <- function(dist_by_site,
                                           thresholds_by_site = NULL,
                                           site_col = "site",
                                           power = 1,
                                           use_threshold = FALSE) {
  
  mapply(function(D, s) {
    
    # Cas sans seuil
    if (!use_threshold) {
      
      W <- ifelse(D != 0, 1 / (D^power), 0)
      return(mat2listw(W, style = "W", zero.policy = TRUE))
    }
    
    # Cas avec seuil
    if (is.null(thresholds_by_site)) {
      stop("thresholds_by_site doit être fourni si use_threshold = TRUE")
    }
    
    d_thresh <- thresholds_by_site |>
      dplyr::filter(.data[[site_col]] == s) |>
      dplyr::pull(spatial_threshold_m)
    
    if (length(d_thresh) != 1 || is.na(d_thresh)) {
      stop("Seuil invalide pour le site : ", s)
    }
    
    W <- ifelse(D <= d_thresh & D != 0, 1 / (D^power), 0)
    
    mat2listw(W, style = "W", zero.policy = TRUE)
    
  }, dist_by_site, names(dist_by_site), SIMPLIFY = FALSE)
}

# ----------------------------------------------------------------------
# 8. Matrice de distance réduite standardisée
# ----------------------------------------------------------------------
build_weights_minimal_connected <- function(coords_by_site,
                                            power = 1) {
  
  lapply(coords_by_site, function(d) {
    
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    
    # 1. plus proche voisin
    knn1 <- knn2nb(knearneigh(coords, k = 1))
    
    # 2. distance max au plus proche voisin
    d_max <- max(unlist(nbdists(knn1, coords)))
    
    # 3. graphe minimal connexe
    nb_min <- dnearneigh(coords, 0, d_max)
    
    # 4. pondération par distance
    dists <- nbdists(nb_min, coords)
    weights <- lapply(dists, function(x) 1 / (x^power))
    
    nb2listw(nb_min, glist = weights, style = "W", zero.policy = TRUE)
  })
}

# ----------------------------------------------------------------------
# 9. Matrices kNN (2 à 5 voisins) par site
# ----------------------------------------------------------------------
build_weights_knn <- function(coords_by_site,
                              k = 4,
                              style = "W") {
  
  lapply(coords_by_site, function(d) {
    
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    
    nb <- knn2nb(knearneigh(coords, k = k))
    
    nb2listw(nb, style = style, zero.policy = FALSE)
  })
}

# ----------------------------------------------------------------------
# 10. Tests de Moran (normal, randomisation, Monte-Carlo)
# ----------------------------------------------------------------------

run_moran_tests <- function(x,
                            listw_by_name,
                            zero.policy = TRUE,
                            nsim = 999) {
  
  x <- x[!is.na(x)]
  if (length(x) < 5) {
    stop("Vecteur trop court pour Moran I")
  }
  
  stopifnot(is.numeric(x))
  stopifnot(is.list(listw_by_name))
  
  results <- lapply(names(listw_by_name), function(nm) {
    
    lw <- listw_by_name[[nm]]
    
    # 1. Test analytique (normal)
    moran_norm <- moran.test(
      x,
      lw,
      zero.policy = zero.policy,
      randomisation = FALSE
    )
    
    # 2. Test par randomisation
    moran_rand <- moran.test(
      x,
      lw,
      zero.policy = zero.policy,
      randomisation = TRUE
    )
    
    # 3. Test Monte-Carlo
    moran_mc <- moran.mc(
      x,
      lw,
      zero.policy = zero.policy,
      nsim = nsim
    )
    
    data.frame(
      Matrix = nm,
      Moran_I = moran_norm$estimate[["Moran I statistic"]],
      P_norm = moran_norm$p.value,
      P_rand = moran_rand$p.value,
      P_mc = moran_mc$p.value
    )
  })
  
  do.call(rbind, results)
}
