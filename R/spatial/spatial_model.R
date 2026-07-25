# ==============================================================================
# spatial_model.R
#
# Spatial models and tests: construction of spatial weight matrices (SWM),
# global Moran tests, Getis-Ord, SWM/MEM selection (Bauman 2018), per-site
# LMMs, species-vs-distance disentangling, and per-species x site spatial
# GLS.
#
# File structure:
#   0. Generic internal helpers (parsing, lookup, permutation, p-values,
#      Moran test on residuals)
#   1. Construction of distance and spatial weight matrices
#   2. Exploratory matrices (not wired into the default pipeline)
#   3. Moran tests (global)
#   4. Getis-Ord (Gi / Gi*)
#   5. SWM/MEM selection (Bauman 2018)
#   6. Per-site LMM
#   7. Species vs distance disentangling
#   8. Per-species x site spatial GLS
# ==============================================================================

library(dplyr)
library(spdep)
library(igraph)

# ==============================================================================
# 0. GENERIC INTERNAL HELPERS
# ==============================================================================

# ------------------------------------------------------------------------------
# Robust parsing of "species_site" keys.
# The site is always the LAST token, which is robust to underscores inside
# the species name (e.g. "sp_nova_MC87" -> species = "sp_nova", site = "MC87").
# ------------------------------------------------------------------------------
.parse_key <- function(key) {
  parts <- strsplit(key, "_")[[1]]
  n     <- length(parts)
  list(species = paste(parts[-n], collapse = "_"),
       site    = parts[n])
}

# ------------------------------------------------------------------------------
# Categorisation of spatial weight matrices (for tables/figures).
# ------------------------------------------------------------------------------
.matrix_category <- function(matrix_col) {
  dplyr::case_when(
    matrix_col %in% c("min_conn1", "min_conn2")      ~ "Minimum connected distance",
    matrix_col == "bio"                                ~ "Biological threshold",
    matrix_col %in% c("expdecay_bio", "expdecay_auto") ~ "Exponential decay",
    TRUE                                               ~ "Other"
  )
}

# ------------------------------------------------------------------------------
# Look up a scalar value per site in a data.frame (threshold, tau, ...).
# Centralises the validation used by build_weights_inverse_distance() and
# build_weights_exp_decay().
# ------------------------------------------------------------------------------
.lookup_site_value <- function(lookup_df, site_col, site_val, value_col) {
  if (is.null(lookup_df))
    stop(value_col, ": no threshold data.frame supplied")
  
  v <- lookup_df |>
    dplyr::filter(.data[[site_col]] == site_val) |>
    dplyr::pull(.data[[value_col]])
  
  if (length(v) != 1 || is.na(v))
    stop("Invalid value (", value_col, ") for site: ", site_val)
  
  v
}

# ------------------------------------------------------------------------------
# Convert an spdep neighbour object (nb) into a listw weighted by inverse
# distance. Factorises the shared closing steps of
# build_weights_minimal_connected / _delaunay / _gabriel / _rel.
# ------------------------------------------------------------------------------
.nb_to_weighted_listw <- function(nb, coords, power = 1) {
  dists   <- spdep::nbdists(nb, coords)
  weights <- lapply(dists, function(x) 1 / (x^power))
  spdep::nb2listw(nb, glist = weights, style = "W", zero.policy = TRUE)
}

# ------------------------------------------------------------------------------
# .add_self_weight — add a self-neighbour to a listw object while preserving
# the *relative* weighting scheme of the original matrix.
#
# Context / bug fixed here: Getis-Ord Gi* requires each unit to be its own
# neighbour. The previous implementation built this via
# `spdep::include.self(lw$neighbours)` followed by a fresh, unweighted
# `nb2listw(..., style = "W")` call — which discards the original edge
# weights entirely and silently turns *any* weighting scheme (inverse
# distance, exponential decay, biological threshold, ...) into a plain
# binary/uniform matrix. This meant Gi and Gi* were, in practice, computed
# on two different definitions of "neighbour weight".
#
# This helper instead keeps each unit's original relative weights towards
# its neighbours, and inserts a self-weight computed from those same
# weights (mean by default — a standard, defensible convention when there
# is no meaningful "distance to self"), before row-standardising the whole
# set again. Units with no neighbours get a self-weight of 1 (they become
# entirely self-referential, as spdep expects).
#
# @param lw          A listw object (as produced by nb2listw / mat2listw).
# @param self_weight How to derive the self-weight from a unit's existing
#                     neighbour weights: "mean" (default), "max", or "one".
#
# @return A new listw object including self-neighbours, style = "W".
# ------------------------------------------------------------------------------
.add_self_weight <- function(lw, self_weight = c("mean", "max", "one")) {
  
  self_weight <- match.arg(self_weight)
  
  nb_orig <- lw$neighbours
  w_orig  <- lw$weights
  nb_self <- spdep::include.self(nb_orig)
  
  glist <- vector("list", length(nb_self))
  
  for (i in seq_along(nb_self)) {
    
    orig_nb_i      <- nb_orig[[i]]
    orig_w_i       <- w_orig[[i]]
    has_neighbours <- !(length(orig_nb_i) == 1 && orig_nb_i == 0)
    
    self_w <- if (!has_neighbours) {
      1
    } else {
      switch(self_weight,
             mean = mean(orig_w_i),
             max  = max(orig_w_i),
             one  = 1)
    }
    
    new_nb_i <- nb_self[[i]]
    
    glist[[i]] <- vapply(new_nb_i, function(j) {
      if (j == i) return(self_w)
      pos <- match(j, orig_nb_i)
      if (is.na(pos)) return(self_w)  # safety fallback, should not happen
      orig_w_i[pos]
    }, numeric(1))
  }
  
  spdep::nb2listw(nb_self, glist = glist, style = "W", zero.policy = TRUE)
}

# ------------------------------------------------------------------------------
# .permutation_test — generic permutation-test engine.
#
# Replaces the three near-identical permutation loops previously duplicated
# across run_swm_selection_bauman, run_species_distance_disentangling and
# run_gls_spatial.
#
# @param nsim        Number of permutations.
# @param generate_fn function(i) -> a permuted dataset/vector.
# @param stat_fn     function(permuted) -> a scalar statistic (NA on failure).
# @param observed    Observed (non-permuted) value of the statistic.
# @param alternative "two.sided" (test on |stat|) or "greater" (one-sided
#                     test, useful for an R^2 that can only be extreme on
#                     the high side).
#
# The p-value uses the standard additive-smoothing formula:
#   (1 + n_extreme) / (1 + n_valid_permutations)
# — it never returns exactly 0, and failed fits (NA) are excluded from the
# denominator rather than treated as zeros.
# ------------------------------------------------------------------------------
.permutation_test <- function(nsim, generate_fn, stat_fn, observed,
                              alternative = c("two.sided", "greater")) {
  
  alternative <- match.arg(alternative)
  
  perm_stats <- vapply(seq_len(nsim), function(i) {
    tryCatch({
      permuted <- generate_fn(i)
      val      <- stat_fn(permuted)
      if (is.null(val) || length(val) == 0) NA_real_ else as.numeric(val)
    }, error = function(e) NA_real_)
  }, numeric(1))
  
  perm_valid <- perm_stats[!is.na(perm_stats)]
  n_valid    <- length(perm_valid)
  
  p_value <- if (n_valid == 0) {
    NA_real_
  } else if (alternative == "greater") {
    (sum(perm_valid >= observed) + 1) / (n_valid + 1)
  } else {
    (sum(abs(perm_valid) >= abs(observed)) + 1) / (n_valid + 1)
  }
  
  list(p_value = p_value, perm_values = perm_valid, n_valid = n_valid)
}

# ------------------------------------------------------------------------------
# .pvalue_stars — centralised p-value -> significance-stars mapping (used in
# summary_gls_spatial, and reusable from spatial_figures.R and the main
# script, to avoid divergent thresholds across the codebase).
# ------------------------------------------------------------------------------
.pvalue_stars <- function(p, include_marginal = TRUE, ns_label = "") {
  dplyr::case_when(
    is.na(p)                    ~ "",
    p < 0.001                   ~ "***",
    p < 0.01                    ~ "**",
    p < 0.05                    ~ "*",
    include_marginal & p < 0.10 ~ ".",
    TRUE                        ~ ns_label
  )
}

# ------------------------------------------------------------------------------
# .safe_value — guards against a NULL field before round()/data.frame().
# An unprotected NULL field produces a length-0 vector that silently breaks
# data.frame() via recycling.
# ------------------------------------------------------------------------------
.safe_value <- function(x, default = NA_real_) if (is.null(x)) default else x

# ------------------------------------------------------------------------------
# test_moran_on_residuals — generic Moran test on a residual vector.
#
# Factorises the logic duplicated between run_gls_spatial (step 4) and the
# "Moran on LMM residuals" block of the main script (PART 6B): build an MST
# on the coordinates, then run moran.test().
#
# @param resid  Residual vector (same order as coords).
# @param coords n x 2 matrix (X_m, Y_m), same rows as resid.
# @param alpha  Significance threshold used for the flag.
#
# @return list(I, p, flag) — flag is a ready-to-print/store string.
# ------------------------------------------------------------------------------
test_moran_on_residuals <- function(resid, coords, alpha = 0.05) {
  
  if (length(resid) < 3 || is.null(coords) || nrow(coords) != length(resid))
    return(list(I = NA_real_, p = NA_real_, flag = "not testable (dimension mismatch)"))
  
  W <- tryCatch(
    build_weights_mst(list(coords = coords), power = 1)[[1]],
    error = function(e) NULL
  )
  if (is.null(W) || sum(spdep::card(W$neighbours)) == 0)
    return(list(I = NA_real_, p = NA_real_, flag = "not testable (no neighbours)"))
  
  mt <- tryCatch(
    spdep::moran.test(resid, W, randomisation = TRUE, zero.policy = TRUE),
    error = function(e) NULL
  )
  if (is.null(mt))
    return(list(I = NA_real_, p = NA_real_, flag = "not testable (moran.test failed)"))
  
  p <- mt$p.value
  list(
    I    = as.numeric(mt$estimate["Moran I statistic"]),
    p    = p,
    flag = if (!is.na(p) && p < alpha) "\u26a0\ufe0f residual SAC" else "\u2705 OK"
  )
}


# ==============================================================================
# 1. CONSTRUCTION OF DISTANCE AND SPATIAL WEIGHT MATRICES
# ==============================================================================

# ------------------------------------------------------------------------------
# Euclidean distance matrices.
# ------------------------------------------------------------------------------
build_distance_matrices <- function(coords_by_site,
                                    x_col = "X_m",
                                    y_col = "Y_m") {
  
  lapply(coords_by_site, function(d) {
    coords   <- as.matrix(d[, c(x_col, y_col)])
    D        <- as.matrix(dist(coords, method = "euclidean"))
    diag(D)  <- 0
    D
  })
}

# ------------------------------------------------------------------------------
# Inverse-distance weight matrix (with or without a hard threshold).
# ------------------------------------------------------------------------------
build_weights_inverse_distance <- function(dist_by_site,
                                           thresholds_by_site = NULL,
                                           site_col = "site",
                                           power = 1,
                                           use_threshold = FALSE) {
  
  mapply(function(D, s) {
    
    if (!use_threshold) {
      W <- ifelse(D != 0, 1 / (D^power), 0)
      return(mat2listw(W, style = "W", zero.policy = TRUE))
    }
    
    d_thresh <- .lookup_site_value(thresholds_by_site, site_col, s,
                                   "spatial_threshold_m")
    
    W <- ifelse(D <= d_thresh & D != 0, 1 / (D^power), 0)
    mat2listw(W, style = "W", zero.policy = TRUE)
    
  }, dist_by_site, names(dist_by_site), SIMPLIFY = FALSE)
}

# ------------------------------------------------------------------------------
# Negative exponential decay weight matrix:
#     w_ij = exp(-D_ij / tau)
#
#     tau = spatial decay range (metres):
#       - tau_by_site    : data.frame(site, tau_m) — range fixed per site.
#       - tau (scalar)   : a single range applied to every key.
#       - neither given  : tau is estimated automatically as the mean
#         nearest-neighbour distance (i.e. the sampling scale).
#
#     use_threshold + thresholds_by_site: an optional hard cutoff on top of
#     the decay (as in build_weights_inverse_distance).
# ------------------------------------------------------------------------------
build_weights_exp_decay <- function(dist_by_site,
                                    tau_by_site        = NULL,
                                    site_col           = "site",
                                    tau                = NULL,
                                    use_threshold      = FALSE,
                                    thresholds_by_site = NULL) {
  
  mapply(function(D, s) {
    
    tau_val <- if (!is.null(tau_by_site)) {
      .lookup_site_value(tau_by_site, site_col, s, "tau_m")
    } else if (!is.null(tau)) {
      tau
    } else {
      # Automatic tau: mean nearest-neighbour distance.
      D_nz       <- D
      diag(D_nz) <- NA
      nn_dist    <- apply(D_nz, 1, min, na.rm = TRUE)
      val        <- mean(nn_dist, na.rm = TRUE)
      if (!is.finite(val) || val <= 0)
        stop("Invalid automatic tau (degenerate nn_dist) for: ", s)
      val
    }
    
    W <- ifelse(D != 0, exp(-D / tau_val), 0)
    
    if (use_threshold) {
      d_thresh <- .lookup_site_value(thresholds_by_site, site_col, s,
                                     "spatial_threshold_m")
      W <- ifelse(D <= d_thresh, W, 0)
    }
    
    mat2listw(W, style = "W", zero.policy = TRUE)
    
  }, dist_by_site, names(dist_by_site), SIMPLIFY = FALSE)
}

# ------------------------------------------------------------------------------
# Minimum connected graph (threshold = maximum nearest-neighbour distance),
# weighted by inverse distance.
# ------------------------------------------------------------------------------
build_weights_minimal_connected <- function(coords_by_site, power = 1) {
  
  lapply(coords_by_site, function(d) {
    
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    
    knn1   <- knn2nb(knearneigh(coords, k = 1))
    d_max  <- max(unlist(nbdists(knn1, coords)))
    nb_min <- dnearneigh(coords, 0, d_max)
    
    .nb_to_weighted_listw(nb_min, coords, power)
  })
}

# ------------------------------------------------------------------------------
# Weight matrix based on a Minimum Spanning Tree (MST).
# Algorithm: Kruskal only (mst(), igraph >= 2.0.0) — Prim was removed:
# results are identical on data with no tied distances, and
# minimum.spanning.tree() is deprecated.
#
# Note: row-standardisation is performed once, by mat2listw(style = "W");
# an earlier version additionally divided W_mat by its own row sums before
# that call, which was a redundant (harmless but confusing) double
# normalisation and has been removed here.
# ------------------------------------------------------------------------------
build_weights_mst <- function(coords_by_site, power = 1) {
  
  lapply(coords_by_site, function(d) {
    
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    n      <- nrow(coords)
    if (n < 2) return(NULL)
    
    D       <- as.matrix(dist(coords, method = "euclidean"))
    diag(D) <- 0
    
    g <- igraph::graph_from_adjacency_matrix(
      D, mode = "undirected", weighted = TRUE, diag = FALSE
    )
    
    mst_g <- tryCatch(
      igraph::mst(g, weights = igraph::E(g)$weight),
      error = function(e) {
        warning("Error in mst(): ", e$message)
        NULL
      }
    )
    if (is.null(mst_g) || igraph::ecount(mst_g) == 0) return(NULL)
    
    edges <- igraph::as_edgelist(mst_g, names = FALSE)
    
    W_mat <- matrix(0, nrow = n, ncol = n)
    for (i in seq_len(nrow(edges))) {
      e1 <- edges[i, 1]; e2 <- edges[i, 2]
      W_mat[e1, e2] <- 1 / (D[e1, e2]^power)
      W_mat[e2, e1] <- W_mat[e1, e2]
    }
    
    # Row-standardisation happens here, once, via style = "W".
    spdep::mat2listw(W_mat, style = "W", zero.policy = TRUE)
  })
}


# ==============================================================================
# 2. EXPLORATORY MATRICES
#    Not wired by default into swm_candidates in the main script. Kept here
#    for compatibility / occasional use; consider moving to a separate file
#    (e.g. spatial_model_experimental.R) if they remain unused long-term.
# ==============================================================================

# ------------------------------------------------------------------------------
# kNN matrices (fixed k neighbours) per site.
# ------------------------------------------------------------------------------
build_weights_knn <- function(coords_by_site, k = 4, style = "W") {
  
  lapply(coords_by_site, function(d) {
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    nb     <- knn2nb(knearneigh(coords, k = k))
    nb2listw(nb, style = style, zero.policy = TRUE)
  })
}

# ------------------------------------------------------------------------------
# Delaunay triangulation (requires >= 3 points).
# ------------------------------------------------------------------------------
build_weights_delaunay <- function(coords_by_site, power = 1) {
  lapply(coords_by_site, function(d) {
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    if (nrow(coords) < 3) return(NULL)
    nb <- spdep::tri2nb(coords)
    .nb_to_weighted_listw(nb, coords, power)
  })
}

# ------------------------------------------------------------------------------
# Gabriel graph (requires >= 3 points).
# ------------------------------------------------------------------------------
build_weights_gabriel <- function(coords_by_site, power = 1) {
  lapply(coords_by_site, function(d) {
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    if (nrow(coords) < 3) return(NULL)
    nb <- spdep::graph2nb(spdep::gabrielneigh(coords), sym = TRUE)
    .nb_to_weighted_listw(nb, coords, power)
  })
}

# ------------------------------------------------------------------------------
# Relative neighbourhood graph (requires >= 3 points).
# ------------------------------------------------------------------------------
build_weights_rel <- function(coords_by_site, power = 1) {
  lapply(coords_by_site, function(d) {
    coords <- as.matrix(d[, c("X_m", "Y_m")])
    if (nrow(coords) < 3) return(NULL)
    nb <- spdep::graph2nb(spdep::relativeneigh(coords), sym = TRUE)
    .nb_to_weighted_listw(nb, coords, power)
  })
}

# ------------------------------------------------------------------------------
# .build_W_seuil — fixed hard-threshold binary matrices, one per valid key.
# Used by run_getis_ord_multi_seuil() to sweep a grid of thresholds.
# (Previously referenced but not defined — implemented here.)
# ------------------------------------------------------------------------------
.build_W_seuil <- function(dist_by_site, valid_keys, seuil, zero.policy = TRUE) {
  
  out <- lapply(valid_keys, function(key) {
    D <- dist_by_site[[key]]
    if (is.null(D) || nrow(D) < 2) return(NULL)
    
    W <- ifelse(D <= seuil & D != 0, 1, 0)
    if (sum(W) == 0) return(NULL)   # everyone isolated at this threshold
    
    tryCatch(spdep::mat2listw(W, style = "W", zero.policy = zero.policy),
             error = function(e) NULL)
  })
  names(out) <- valid_keys
  out
}


# ==============================================================================
# 3. MORAN TESTS (GLOBAL ONLY)
# ==============================================================================

# ------------------------------------------------------------------------------
# Global Moran tests (normal, randomisation, Monte Carlo) — for several SWMs
# at once. This is the only "global" Moran diagnostic kept in the pipeline;
# see test_moran_on_residuals() (section 0) for the residual-side check.
# ------------------------------------------------------------------------------
run_moran_tests <- function(x, listw_by_name, zero.policy = TRUE, nsim = 999) {
  
  x <- x[!is.na(x)]
  if (length(x) < 5) stop("Vector too short for Moran's I")
  stopifnot(is.numeric(x), is.list(listw_by_name))
  
  results <- lapply(names(listw_by_name), function(nm) {
    
    lw <- listw_by_name[[nm]]
    
    moran_norm <- moran.test(x, lw, zero.policy = zero.policy, randomisation = FALSE)
    moran_rand <- moran.test(x, lw, zero.policy = zero.policy, randomisation = TRUE)
    moran_mc   <- moran.mc(x, lw, zero.policy = zero.policy, nsim = nsim)
    
    data.frame(
      Matrix  = nm,
      Moran_I = moran_norm$estimate[["Moran I statistic"]],
      P_norm  = moran_norm$p.value,
      P_rand  = moran_rand$p.value,
      P_mc    = moran_mc$p.value
    )
  })
  
  do.call(rbind, results)
}

# ==============================================================================
# 4. GETIS-ORD
# ==============================================================================

# ------------------------------------------------------------------------------
# Gi  : listw_by_key      (no self-neighbour).
# Gi* : listw_star_by_key (self-neighbour added via .add_self_weight(), which
#       preserves the original relative weighting scheme — see the helper's
#       documentation in section 0 for the rationale).
# ------------------------------------------------------------------------------
run_getis_ord <- function(df, valid_keys, responses,
                          listw_by_key, listw_star_by_key,
                          nsim = 999, zero.policy = TRUE) {
  
  results <- list()
  
  gi_breaks <- c(-Inf, -3.29, -2.58, -1.96, 1.96, 2.58, 3.29, Inf)
  gi_labels <- c(
    "Coldspot (p = 0.001)", "Coldspot (p = 0.01)", "Coldspot (p = 0.05)",
    "N.s",
    "Hotspot (p = 0.05)", "Hotspot (p = 0.01)", "Hotspot (p = 0.001)"
  )
  
  for (key in valid_keys) {
    
    parsed <- .parse_key(key)
    sp <- parsed$species; st <- parsed$site
    
    df_ss <- df |> dplyr::filter(species == sp, site == st)
    if (nrow(df_ss) < 5) next
    
    W_g <- listw_by_key[[key]]
    if (is.null(W_g)) { warning("No Gi matrix for: ", key); next }
    
    W_bio <- listw_star_by_key[[key]]
    if (is.null(W_bio)) { warning("No Gi* matrix for: ", key); next }
    
    W_gstar <- tryCatch(
      .add_self_weight(W_bio, self_weight = "mean"),
      error = function(e) NULL
    )
    if (is.null(W_gstar)) { warning("Could not build W_gstar for: ", key); next }
    
    for (resp in responses) {
      
      x       <- df_ss[[resp]]
      x_valid <- na.omit(x)
      if (length(x_valid) < 5) next
      if (var(x_valid) < 1e-10) {
        message("\u23ed Zero variance for ", resp, " [", key, "] \u2014 skipping")
        next
      }
      
      x_filled <- dplyr::if_else(is.na(x), mean(x_valid), x)
      
      gi_mc     <- tryCatch(spdep::localG_perm(x_filled, W_g,     nsim = nsim, zero.policy = zero.policy), error = function(e) NULL)
      gistar_mc <- tryCatch(spdep::localG_perm(x_filled, W_gstar, nsim = nsim, zero.policy = zero.policy), error = function(e) NULL)
      if (is.null(gi_mc) || is.null(gistar_mc)) next
      
      gi_z     <- as.numeric(gi_mc)
      gistar_z <- as.numeric(gistar_mc)
      gi_p     <- attr(gi_mc,     "internals")[, "Pr(z != E(Gi))"]
      gistar_p <- attr(gistar_mc, "internals")[, "Pr(z != E(Gi))"]
      
      n <- nrow(df_ss)
      results[[length(results) + 1]] <- data.frame(
        species = sp, site = st, response = resp,
        obs_id = seq_len(n), X_m = df_ss$X_m, Y_m = df_ss$Y_m,
        value = x_filled,
        Gi_Z = gi_z, Gi_P = gi_p,
        Gi_class = cut(gi_z, breaks = gi_breaks, labels = gi_labels),
        Gistar_Z = gistar_z, Gistar_P = gistar_p,
        Gistar_class = cut(gistar_z, breaks = gi_breaks, labels = gi_labels),
        concordant = sign(gi_z) == sign(gistar_z) & gi_p < 0.05 & gistar_p < 0.05,
        stringsAsFactors = FALSE
      )
    }
  }
  
  dplyr::bind_rows(results)
}

# ------------------------------------------------------------------------------
# Gi* computed over a grid of hard distance thresholds (exploratory sweep of
# the spatial range). Returns a long data.frame with a `seuil` column.
# Relies on .build_W_seuil (section 2) and .add_self_weight (section 0).
# ------------------------------------------------------------------------------
run_getis_ord_multi_seuil <- function(df,
                                      valid_keys,
                                      responses,
                                      dist_by_species_site,
                                      seuils      = c(50, 100, 150, 200, 300, 400, 500, 700, 1000),
                                      nsim        = 999,
                                      zero.policy = TRUE) {
  
  gi_breaks <- c(-Inf, -3.29, -2.58, -1.96, 1.96, 2.58, 3.29, Inf)
  gi_labels <- c(
    "Coldspot (p = 0.001)", "Coldspot (p = 0.01)", "Coldspot (p = 0.05)",
    "N.s",
    "Hotspot (p = 0.05)", "Hotspot (p = 0.01)", "Hotspot (p = 0.001)"
  )
  
  results <- list()
  pb <- txtProgressBar(min = 0, max = length(seuils), style = 3)
  
  for (s_idx in seq_along(seuils)) {
    
    s       <- seuils[s_idx]
    W_seuil <- .build_W_seuil(dist_by_species_site, valid_keys, seuil = s,
                              zero.policy = zero.policy)
    
    for (key in valid_keys) {
      
      parsed <- .parse_key(key)
      sp <- parsed$species; st <- parsed$site
      
      df_ss <- df |> dplyr::filter(species == sp, site == st)
      if (nrow(df_ss) < 5) next
      
      W_g <- W_seuil[[key]]
      if (is.null(W_g)) next   # everyone isolated at this threshold
      
      W_gstar <- tryCatch(.add_self_weight(W_g, self_weight = "mean"), error = function(e) NULL)
      if (is.null(W_gstar)) next
      
      for (resp in responses) {
        
        x <- df_ss[[resp]]
        if (all(is.na(x)) || length(na.omit(x)) < 5) next
        
        x_filled <- dplyr::if_else(is.na(x), mean(x, na.rm = TRUE), x)
        
        gistar_mc <- tryCatch(
          spdep::localG_perm(x_filled, W_gstar, nsim = nsim, zero.policy = zero.policy),
          error = function(e) NULL
        )
        if (is.null(gistar_mc)) next
        
        gistar_z <- as.numeric(gistar_mc)
        gistar_p <- attr(gistar_mc, "internals")[, "Pr(z != E(Gi))"]
        
        n <- nrow(df_ss)
        results[[length(results) + 1]] <- data.frame(
          seuil = s, species = sp, site = st, response = resp,
          obs_id = seq_len(n), X_m = df_ss$X_m, Y_m = df_ss$Y_m,
          value = x_filled,
          Gistar_Z = gistar_z, Gistar_P = gistar_p,
          Gistar_class = cut(gistar_z, breaks = gi_breaks, labels = gi_labels),
          stringsAsFactors = FALSE
        )
      }
    }
    
    setTxtProgressBar(pb, s_idx)
  }
  
  close(pb)
  dplyr::bind_rows(results)
}


# ==============================================================================
# 5. SWM/MEM SELECTION (Bauman et al. 2018)
# ==============================================================================

# ------------------------------------------------------------------------------
# run_swm_selection_bauman — selection of the optimal SWM.
#
# Two-step procedure:
#   1. A global permutation test for each candidate SWM (via
#      .permutation_test, alternative = "greater" since an unusually high
#      R^2 is the only extreme case of interest here). Sidak correction
#      across the k tests.
#   2. Forward selection (Blanchet 2008) on the MEMs of each retained SWM,
#      at the nominal alpha (not the corrected one — this avoids a double
#      penalty). The SWM with the highest cumulative adjusted R^2 is
#      declared optimal.
# ------------------------------------------------------------------------------
run_swm_selection_bauman <- function(df,
                                     valid_keys,
                                     responses,
                                     swm_candidates,
                                     alpha      = 0.05,
                                     nsim       = 999,
                                     scale_vars = TRUE) {
  
  if (!requireNamespace("adespatial", quietly = TRUE)) stop("adespatial is required")
  
  results <- list()
  k       <- length(swm_candidates)
  
  alpha_sidak <- 1 - (1 - alpha)^(1 / k)
  cat(sprintf("\u2139\ufe0f  k=%d candidate SWMs | Sid\u00e1k alpha = %.4f\n", k, alpha_sidak))
  
  for (key in valid_keys) {
    
    parsed <- .parse_key(key)
    sp <- parsed$species; st <- parsed$site
    
    df_ss <- df |>
      dplyr::filter(species == sp, site == st) |>
      dplyr::select(X_m, Y_m, dplyr::all_of(responses)) |>
      tidyr::drop_na(X_m, Y_m)
    if (nrow(df_ss) < 10) next
    
    for (resp in responses) {
      
      df_r <- df_ss |>
        dplyr::select(X_m, Y_m, dplyr::all_of(resp)) |>
        tidyr::drop_na()
      if (nrow(df_r) < 10) next
      
      y <- df_r[[resp]]
      if (scale_vars) y <- as.numeric(scale(y))
      
      # -- STEP 1: global test + Sidak correction --------------------------
      global_results <- list()
      
      for (swm_name in names(swm_candidates)) {
        
        lw <- swm_candidates[[swm_name]][[key]]
        if (is.null(lw)) next
        
        mem_res <- tryCatch(adespatial::mem(lw, MEM.autocor = "positive"), error = function(e) NULL)
        if (is.null(mem_res) || ncol(mem_res) == 0) next
        
        lm_full <- tryCatch(lm(y ~ ., data = as.data.frame(mem_res)), error = function(e) NULL)
        if (is.null(lm_full)) next
        
        r2_obs     <- summary(lm_full)$r.squared
        r2_adj_obs <- summary(lm_full)$adj.r.squared
        
        perm <- .permutation_test(
          nsim        = nsim,
          generate_fn = function(i) sample(y),
          stat_fn     = function(y_p) summary(lm(y_p ~ ., data = as.data.frame(mem_res)))$r.squared,
          observed    = r2_obs,
          alternative = "greater"
        )
        
        global_results[[swm_name]] <- list(
          significant   = perm$p_value < alpha_sidak,
          p_value       = perm$p_value,
          r2_global     = r2_obs,
          r2_adj_global = r2_adj_obs,
          mem_res       = mem_res
        )
      }
      
      significant_swms <- names(global_results)[
        sapply(global_results, function(x) isTRUE(x$significant))
      ]
      if (length(significant_swms) == 0) {
        cat(sprintf("\u26a0\ufe0f  No significant SWM: %s | %s\n", key, resp))
        next
      }
      
      # -- STEP 2: forward selection — nominal alpha, R2thresh = global adj. R2 --
      best_r2    <- -Inf
      best_swm   <- NA_character_
      swm_scores <- list()
      
      for (swm_name in significant_swms) {
        
        gr      <- global_results[[swm_name]]
        mem_res <- gr$mem_res
        
        r2thresh_blanchet <- max(0, gr$r2_adj_global)
        
        fwd <- tryCatch(
          adespatial::forward.sel(
            Y = y, X = as.data.frame(mem_res),
            alpha = alpha, nperm = nsim, R2thresh = r2thresh_blanchet
          ),
          error = function(e) NULL
        )
        
        # AdjR2Cum (adjusted), not R2Cum (raw, always increasing — which
        # would bias the comparison between matrices that retain different
        # numbers of MEMs).
        r2_adj    <- if (!is.null(fwd) && nrow(fwd) > 0) fwd$AdjR2Cum[nrow(fwd)] else 0
        n_mem_sel <- if (!is.null(fwd)) nrow(fwd) else 0
        
        swm_scores[[swm_name]] <- data.frame(
          swm_name = swm_name, r2_adj = r2_adj, n_mem = n_mem_sel,
          r2thresh = r2thresh_blanchet, global_p = gr$p_value,
          species = sp, site = st, response = resp
        )
        
        if (r2_adj > best_r2) { best_r2 <- r2_adj; best_swm <- swm_name }
      }
      
      out_key <- paste(key, resp, sep = "_")
      results[[out_key]] <- list(
        species = sp, site = st, response = resp,
        best_swm = best_swm, best_r2 = best_r2,
        k_tested = k, alpha_sidak = alpha_sidak,
        all_scores   = dplyr::bind_rows(swm_scores),
        global_tests = global_results
      )
      
      cat(sprintf("\u2705 %-20s | %-20s | best=%-12s | R\u00b2adj=%.3f\n",
                  key, resp, best_swm, best_r2))
    }
  }
  
  results
}

# ------------------------------------------------------------------------------
# summarize_swm_mem_selection — summary table for reporting.
# ------------------------------------------------------------------------------
summarize_swm_mem_selection <- function(swm_selection) {
  
  rows <- lapply(names(swm_selection), function(k) {
    
    res <- swm_selection[[k]]
    
    gt        <- res$global_tests
    k_tested  <- length(gt)
    sig_names <- names(gt)[sapply(gt, function(x) isTRUE(x$significant))]
    n_sig     <- length(sig_names)
    
    all_sc   <- res$all_scores
    best_row <- if (!is.null(all_sc) && nrow(all_sc) > 0 && !is.na(res$best_swm))
      all_sc[all_sc$swm_name == res$best_swm, ] else NULL
    
    n_mem_best    <- if (!is.null(best_row) && nrow(best_row) > 0) best_row$n_mem[1]    else NA_integer_
    global_p_best <- if (!is.null(best_row) && nrow(best_row) > 0) best_row$global_p[1] else NA_real_
    r2thresh_best <- if (!is.null(best_row) && nrow(best_row) > 0) best_row$r2thresh[1] else NA_real_
    
    data.frame(
      key = k, species = res$species, site = res$site, response = res$response,
      k_tested = k_tested, n_swm_significant = n_sig,
      swm_significant = paste(sig_names, collapse = "; "),
      best_swm = res$best_swm, best_r2_adj = res$best_r2,
      n_mem_best = n_mem_best, global_p_best = global_p_best,
      r2thresh_best = r2thresh_best,
      overall_significant = n_sig > 0 & !is.na(res$best_r2) & res$best_r2 > 0,
      stringsAsFactors = FALSE
    )
  })
  
  out <- dplyr::bind_rows(rows) |> dplyr::arrange(species, site, response)
  
  n_total <- nrow(out)
  n_sig   <- sum(out$overall_significant, na.rm = TRUE)
  
  cat(sprintf(
    "\n\u2139\ufe0f  %d species x site x trait combinations tested | %d candidate matrices per combination\n",
    n_total, if (n_total > 0) out$k_tested[1] else NA
  ))
  cat(sprintf(
    "\u2705 %d / %d combinations with significant spatial structure (Sid\u00e1k + forward.sel)\n\n",
    n_sig, n_total
  ))
  
  out
}


# ==============================================================================
# 6. PER-SITE LMM
# ==============================================================================

# ------------------------------------------------------------------------------
# Possible formulas depending on the options:
#   trait ~ distance_rd + ont + (1 | species)   [use_distance=TRUE,  use_ontogeny=TRUE]
#   trait ~ distance_rd +       (1 | species)   [use_distance=TRUE,  use_ontogeny=FALSE]
#   trait ~ zone        + ont + (1 | species)   [use_distance=FALSE, use_ontogeny=TRUE]
#   trait ~ zone        +       (1 | species)   [use_distance=FALSE, use_ontogeny=FALSE]
# ------------------------------------------------------------------------------
run_lmm_by_site <- function(df,
                            responses,
                            sites,
                            enclosure_col  = "ring_ditch_enclosure",
                            within_value   = "within enclosure",
                            ont_col        = "ont",
                            use_ontogeny   = TRUE,
                            use_distance   = TRUE,
                            ontogeny_fixed = TRUE,
                            scale_vars     = TRUE) {
  
  if (!requireNamespace("lme4",     quietly = TRUE)) stop("lme4 is required")
  if (!requireNamespace("lmerTest", quietly = TRUE)) stop("lmerTest is required")
  
  stopifnot("distance_rd" %in% names(df))
  stopifnot(ont_col %in% names(df) || !use_ontogeny)
  
  results <- list()
  
  for (st in sites) {
    
    df_st <- df |>
      dplyr::filter(site == st) |>
      dplyr::mutate(
        zone = factor(
          dplyr::if_else(.data[[enclosure_col]] == within_value, "within", "outside"),
          levels = c("outside", "within")
        )
      )
    
    n_sp <- dplyr::n_distinct(df_st$species)
    
    for (resp in responses) {
      
      cols_needed <- c(resp, "species", "distance_rd", "zone", if (use_ontogeny) ont_col)
      
      df_r <- df_st |>
        dplyr::select(dplyr::all_of(cols_needed)) |>
        tidyr::drop_na(dplyr::all_of(c(resp, "distance_rd")))
      if (nrow(df_r) < 10) next
      
      if (scale_vars) {
        df_r[[resp]]          <- as.numeric(scale(df_r[[resp]]))
        df_r[["distance_rd"]] <- as.numeric(scale(df_r[["distance_rd"]]))
        if (use_ontogeny && ont_col %in% names(df_r))
          df_r[[ont_col]] <- as.numeric(scale(df_r[[ont_col]]))
      }
      
      has_ont <- use_ontogeny && ont_col %in% names(df_r) &&
        sum(!is.na(df_r[[ont_col]])) > 5
      
      spatial_pred <- if (use_distance) "distance_rd" else "zone"
      
      if (n_sp >= 2) {
        form <- if (has_ont && ontogeny_fixed) {
          as.formula(paste0(resp, " ~ ", spatial_pred, " + ", ont_col, " + (1 | species)"))
        } else if (has_ont && !ontogeny_fixed) {
          as.formula(paste0(resp, " ~ ", spatial_pred, " + (", ont_col, " | species)"))
        } else {
          as.formula(paste0(resp, " ~ ", spatial_pred, " + (1 | species)"))
        }
      } else {
        cat("\u26a0\ufe0f  Site", st, "\u2014 a single species, model without random effect\n")
        form <- if (has_ont) {
          as.formula(paste0(resp, " ~ ", spatial_pred, " + ", ont_col))
        } else {
          as.formula(paste0(resp, " ~ ", spatial_pred))
        }
      }
      
      mod <- tryCatch(
        lmerTest::lmer(form, data = df_r, REML = TRUE,
                       control = lme4::lmerControl(optimizer = "bobyqa")),
        error = function(e) {
          warning("LMM convergence failed (", st, " | ", resp,
                  ") \u2014 falling back without ontogeny: ", e$message)
          form_fallback <- if (n_sp >= 2) {
            as.formula(paste0(resp, " ~ ", spatial_pred, " + (1 | species)"))
          } else {
            as.formula(paste0(resp, " ~ ", spatial_pred))
          }
          tryCatch(
            lmerTest::lmer(form_fallback, data = df_r, REML = TRUE,
                           control = lme4::lmerControl(optimizer = "bobyqa")),
            error = function(e2) NULL
          )
        }
      )
      
      if (is.null(mod)) {
        warning("LMM failed permanently: ", st, " | ", resp)
        next
      }
      
      vc        <- as.data.frame(lme4::VarCorr(mod))
      var_sp    <- sum(vc$vcov[vc$grp != "Residual"])
      var_resid <- vc$vcov[vc$grp == "Residual"]
      icc       <- var_sp / (var_sp + var_resid)
      
      coef_df      <- as.data.frame(summary(mod)$coefficients)
      coef_df$term <- rownames(coef_df)
      colnames(coef_df)[1:5] <- c("estimate", "std_error", "df_satt", "t_value", "p_value")
      
      out_key <- paste(st, resp, sep = "_")
      results[[out_key]] <- list(
        site = st, response = resp, model = mod, coef = coef_df,
        icc = icc, n = nrow(df_r), formula = deparse(formula(mod)),
        n_species = n_sp, use_distance = use_distance, has_ont = has_ont
      )
      
      spat_row <- coef_df[grepl(paste0("^", spatial_pred), coef_df$term), ]
      ont_row  <- if (has_ont) coef_df[grepl(paste0("^", ont_col), coef_df$term), ] else NULL
      
      cat(sprintf(
        "\u2705 LMM %-6s | %-25s | n=%3d | ICC=%.2f | \u03b2_%s=%+.3f p=%.4f%s\n",
        st, resp, nrow(df_r), icc, spatial_pred,
        if (nrow(spat_row) > 0) spat_row$estimate[1] else NA,
        if (nrow(spat_row) > 0) spat_row$p_value[1]  else NA,
        if (!is.null(ont_row) && nrow(ont_row) > 0)
          sprintf(" | \u03b2_%s=%+.3f p=%.4f", ont_col, ont_row$estimate[1], ont_row$p_value[1]) else ""
      ))
    }
  }
  
  results
}


# ==============================================================================
# 7. SPECIES VS DISTANCE DISENTANGLING
# ==============================================================================
#
# For each site x response x species, three nested models are fitted:
#   mod_full      : trait ~ distance_rd + ont   (partial, controlled effect)
#   mod_dist_only : trait ~ distance_rd          (raw distance effect)
#   mod_ont_only  : trait ~ ont                  (raw ontogeny effect)
#
# and R^2_full is decomposed into unique + shared parts (semi-partial R^2):
#   r2_dist_unique = R^2(full) - R^2(ont_only)
#   r2_ont_unique  = R^2(full) - R^2(dist_only)
#   r2_shared      = R^2(full) - r2_dist_unique - r2_ont_unique
#
# The significance of the distance effect is tested by permuting
# distance_rd within species (ontogeny held fixed), via .permutation_test.
# ------------------------------------------------------------------------------

run_species_distance_disentangling <- function(df,
                                               responses,
                                               sites,
                                               ont_col          = "ont",
                                               nsim             = 999,
                                               alpha            = 0.05,
                                               collinearity_thr = 0.4) {
  
  if (!requireNamespace("lme4",        quietly = TRUE)) stop("lme4 is required")
  if (!requireNamespace("performance", quietly = TRUE)) stop("performance is required")
  
  results <- list()
  
  for (st in sites) {
    
    cat("\n", paste(rep("=", 60), collapse = ""), "\n")
    cat("Site:", st, "\n")
    cat(paste(rep("=", 60), collapse = ""), "\n")
    
    df_st           <- df |> dplyr::filter(site == st, !is.na(distance_rd))
    species_in_site <- unique(df_st$species)
    
    for (resp in responses) {
      
      cat("\n--- Variable:", resp, "---\n")
      
      for (sp in species_in_site) {
        
        cat("  Species:", sp, "\n")
        
        df_r <- df_st |>
          dplyr::filter(species == sp, !is.na(.data[[resp]]), !is.na(.data[[ont_col]])) |>
          dplyr::select(dplyr::all_of(c(resp, "distance_rd", ont_col))) |>
          tidyr::drop_na()
        
        if (nrow(df_r) < 10) {
          cat("    \u26a0\ufe0f  Not enough data (n =", nrow(df_r), ")\n")
          next
        }
        
        df_r[[resp]]          <- as.numeric(scale(df_r[[resp]]))
        df_r[["distance_rd"]] <- as.numeric(scale(df_r[["distance_rd"]]))
        df_r[[ont_col]]       <- as.numeric(scale(df_r[[ont_col]]))
        
        cor_test   <- tryCatch(cor.test(df_r[["distance_rd"]], df_r[[ont_col]], method = "pearson"),
                               error = function(e) NULL)
        r_dist_ont <- if (!is.null(cor_test)) cor_test$estimate else NA_real_
        p_cor      <- if (!is.null(cor_test)) cor_test$p.value  else NA_real_
        
        if (!is.na(r_dist_ont) && abs(r_dist_ont) >= collinearity_thr)
          cat(sprintf("    \u26a0\ufe0f  Collinearity distance x %s: r = %.2f (p = %.4f)\n",
                      ont_col, r_dist_ont, p_cor))
        
        form_full      <- as.formula(paste0(resp, " ~ distance_rd + ", ont_col))
        form_ont_only  <- as.formula(paste0(resp, " ~ ", ont_col))
        form_dist_only <- as.formula(paste0(resp, " ~ distance_rd"))
        
        mod_full      <- tryCatch(lm(form_full,      data = df_r), error = function(e) NULL)
        mod_ont_only  <- tryCatch(lm(form_ont_only,  data = df_r), error = function(e) NULL)
        mod_dist_only <- tryCatch(lm(form_dist_only, data = df_r), error = function(e) NULL)
        
        if (is.null(mod_full)) {
          cat("    \u26a0\ufe0f  Full model did not converge\n")
          next
        }
        
        coef_obs        <- summary(mod_full)$coefficients
        observed_effect <- coef_obs["distance_rd", "Estimate"]
        observed_p      <- coef_obs["distance_rd", "Pr(>|t|)"]
        
        effect_dist_brut <- if (!is.null(mod_dist_only)) {
          cd <- summary(mod_dist_only)$coefficients
          if ("distance_rd" %in% rownames(cd)) cd["distance_rd", "Estimate"] else NA_real_
        } else NA_real_
        
        r2_full      <- summary(mod_full)$r.squared
        r2_ont_only  <- if (!is.null(mod_ont_only))  summary(mod_ont_only)$r.squared  else NA_real_
        r2_dist_only <- if (!is.null(mod_dist_only)) summary(mod_dist_only)$r.squared else NA_real_
        
        r2_dist_unique <- r2_full - r2_ont_only
        r2_ont_unique  <- r2_full - r2_dist_only
        r2_shared      <- r2_full - r2_dist_unique - r2_ont_unique
        
        anova_spatial <- if (!is.null(mod_ont_only))
          tryCatch(anova(mod_ont_only, mod_full), error = function(e) NULL) else NULL
        p_spatial <- if (!is.null(anova_spatial) && nrow(anova_spatial) > 1)
          anova_spatial[2, "Pr(>F)"] else NA_real_
        
        anova_ont <- if (!is.null(mod_dist_only))
          tryCatch(anova(mod_dist_only, mod_full), error = function(e) NULL) else NULL
        p_ont <- if (!is.null(anova_ont) && nrow(anova_ont) > 1)
          anova_ont[2, "Pr(>F)"] else NA_real_
        
        # -- Permutation of distance_rd within species (ontogeny fixed) ------
        perm <- .permutation_test(
          nsim = nsim,
          generate_fn = function(i) {
            d <- df_r
            d[["distance_rd"]] <- sample(d[["distance_rd"]])
            d
          },
          stat_fn = function(d) {
            mp <- lm(form_full, data = d)
            coef(mp)["distance_rd"]
          },
          observed    = observed_effect,
          alternative = "two.sided"
        )
        
        key <- paste(st, sp, resp, sep = "_")
        
        results[[key]] <- list(
          site = st, species = sp, response = resp, n = nrow(df_r),
          model_full = mod_full, model_ont_only = mod_ont_only, model_dist_only = mod_dist_only,
          r_dist_ont = as.numeric(r_dist_ont), p_cor_dist_ont = as.numeric(p_cor),
          collinearity_flag = !is.na(r_dist_ont) && abs(r_dist_ont) >= collinearity_thr,
          effect_distance_partial = observed_effect,
          effect_distance_brut    = effect_dist_brut,
          p_distance_parametric   = observed_p,
          p_spatial_lrt = p_spatial, p_ont_lrt = p_ont,
          perm_p_value       = perm$p_value,
          perm_effects_valid = perm$perm_values,
          r2_full = r2_full, r2_dist_only = r2_dist_only, r2_ont_only = r2_ont_only,
          r2_dist_unique = r2_dist_unique, r2_ont_unique = r2_ont_unique, r2_shared = r2_shared
        )
        
        cat(sprintf(
          "    \U0001F4CA n=%d | r_col=%.2f | \u03b2_part=%.3f | \u03b2_raw=%.3f | p_param=%.4f | p_perm=%.4f\n",
          nrow(df_r), ifelse(is.na(r_dist_ont), 0, r_dist_ont),
          observed_effect, ifelse(is.na(effect_dist_brut), NA, effect_dist_brut),
          observed_p, ifelse(is.na(perm$p_value), NA, perm$p_value)
        ))
        cat(sprintf(
          "    \U0001F4D0 R\u00b2_full=%.3f | R\u00b2_dist_uniq=%.3f | R\u00b2_ont_uniq=%.3f | R\u00b2_shared=%.3f\n",
          r2_full, ifelse(is.na(r2_dist_unique), NA, r2_dist_unique),
          ifelse(is.na(r2_ont_unique), NA, r2_ont_unique), ifelse(is.na(r2_shared), NA, r2_shared)
        ))
      }
    }
  }
  
  results
}

# ------------------------------------------------------------------------------
# summary_species_distance — summary table with Holm correction.
# ------------------------------------------------------------------------------
summary_species_distance <- function(disentangling_results, alpha = 0.05) {
  
  summary_list <- lapply(names(disentangling_results), function(key) {
    
    res <- disentangling_results[[key]]
    
    confounding_risk <- dplyr::case_when(
      is.na(res$p_spatial_lrt) ~ "UNCLEAR",
      res$p_spatial_lrt >= alpha ~ "NO SPATIAL EFFECT",
      res$p_spatial_lrt <  alpha & !is.na(res$perm_p_value) & res$perm_p_value >= alpha ~ "LOW - effect robust",
      res$p_spatial_lrt <  alpha & !is.na(res$perm_p_value) & res$perm_p_value <  alpha ~ "HIGH - spatially structured",
      TRUE ~ "UNCLEAR"
    )
    
    data.frame(
      site = res$site, species = res$species, response = res$response, n = res$n,
      r_dist_ont         = round(.safe_value(res$r_dist_ont), 3),
      p_cor_dist_ont      = round(.safe_value(res$p_cor_dist_ont), 4),
      collinearity_flag   = isTRUE(res$collinearity_flag),
      effect_dist_partial = round(.safe_value(res$effect_distance_partial), 3),
      effect_dist_brut     = round(.safe_value(res$effect_distance_brut), 3),
      p_parametric         = round(.safe_value(res$p_distance_parametric), 4),
      p_lrt_spatial         = round(.safe_value(res$p_spatial_lrt), 4),
      p_lrt_ont              = round(.safe_value(res$p_ont_lrt), 4),
      p_permutation           = round(.safe_value(res$perm_p_value), 4),
      r2_full          = round(.safe_value(res$r2_full), 3),
      r2_dist_unique    = round(.safe_value(res$r2_dist_unique), 3),
      r2_ont_unique      = round(.safe_value(res$r2_ont_unique), 3),
      r2_shared           = round(.safe_value(res$r2_shared), 3),
      confounding_risk    = confounding_risk,
      stringsAsFactors    = FALSE
    )
  })
  
  out <- dplyr::bind_rows(summary_list) |>
    dplyr::group_by(site, response) |>
    dplyr::mutate(p_lrt_holm = p.adjust(p_lrt_spatial, method = "holm")) |>
    dplyr::ungroup()
  
  out
}

# ------------------------------------------------------------------------------
# plot_slopes_by_species — visualisation of the beta_distance slopes by
# species.
# Note: this is a figure-producing function, kept here as it depends
# directly on run_species_distance_disentangling / summary_species_distance;
# it could move to spatial_figures.R if you prefer to centralise all
# rendering there.
# ------------------------------------------------------------------------------
plot_slopes_by_species <- function(disentangling_results,
                                   species_pal = NULL,
                                   export_dir  = NULL,
                                   alpha       = 0.05,
                                   effect_col  = c("partial", "brut")) {
  
  effect_col    <- match.arg(effect_col)
  use_ggpattern <- requireNamespace("ggpattern", quietly = TRUE)
  
  plots <- list()
  
  keys_df <- do.call(rbind, lapply(names(disentangling_results), function(k) {
    r <- disentangling_results[[k]]
    data.frame(key = k, site = r$site, species = r$species, response = r$response,
               stringsAsFactors = FALSE)
  }))
  
  group_keys <- unique(paste(keys_df$site, keys_df$response, sep = "__"))
  
  for (gk in group_keys) {
    
    parts <- strsplit(gk, "__")[[1]]
    st <- parts[1]; resp <- parts[2]
    
    sub_keys <- keys_df$key[keys_df$site == st & keys_df$response == resp]
    if (length(sub_keys) == 0) next
    
    rows <- lapply(sub_keys, function(k) {
      
      r   <- disentangling_results[[k]]
      mod <- r$model_full
      
      beta <- if (effect_col == "partial") r$effect_distance_partial else r$effect_distance_brut
      
      ci <- tryCatch({
        ci_mat <- confint(mod, parm = "distance_rd", level = 1 - alpha)
        c(ci_mat[1], ci_mat[2])
      }, error = function(e) c(NA_real_, NA_real_))
      
      pval  <- ifelse(!is.na(r$perm_p_value), r$perm_p_value, r$p_distance_parametric)
      stars <- .pvalue_stars(pval)
      
      data.frame(
        species = r$species, beta = beta, ci_lower = ci[1], ci_upper = ci[2],
        p_perm = r$perm_p_value, p_param = r$p_distance_parametric, stars = stars,
        r2_dist_unique = r$r2_dist_unique, r2_shared = r$r2_shared,
        collinearity_flag = isTRUE(r$collinearity_flag), r_dist_ont = r$r_dist_ont,
        n = r$n, stringsAsFactors = FALSE
      )
    })
    
    slopes_df <- do.call(rbind, rows)
    if (nrow(slopes_df) == 0) next
    
    slopes_df$species <- factor(slopes_df$species, levels = slopes_df$species[order(slopes_df$beta)])
    slopes_df$r2_label <- ifelse(!is.na(slopes_df$r2_dist_unique),
                                 paste0("\u0394R\u00b2=", round(slopes_df$r2_dist_unique, 3)), "")
    slopes_df$star_y <- ifelse(
      slopes_df$beta >= 0,
      pmax(slopes_df$ci_upper, slopes_df$beta, na.rm = TRUE) + 0.03,
      pmin(slopes_df$ci_lower, slopes_df$beta, na.rm = TRUE) - 0.03
    )
    
    beta_col <- if (effect_col == "partial") "\u03b2 distance (partial | ont)" else "\u03b2 distance (raw)"
    n_total  <- sum(slopes_df$n)
    any_coll <- any(slopes_df$collinearity_flag)
    
    subtitle_parts <- c(
      paste0("total n = ", n_total),
      paste0(round((1 - alpha) * 100), "% analytical CI"),
      if (any_coll) "\u26a0 distance x ontogeny collinearity (|r| \u2265 threshold)" else NULL
    )
    
    if (use_ggpattern) {
      p <- ggplot2::ggplot(
        slopes_df,
        ggplot2::aes(x = species, y = beta, fill = species, pattern = collinearity_flag)
      ) +
        ggpattern::geom_col_pattern(
          width = 0.65, alpha = 0.85,
          pattern_fill = "grey20", pattern_colour = "grey20",
          pattern_density = 0.15, pattern_spacing = 0.05,
          pattern_key_scale_factor = 0.5
        ) +
        ggpattern::scale_pattern_manual(
          values = c("FALSE" = "none", "TRUE" = "stripe"),
          guide  = ggplot2::guide_legend(title = "Collinearity")
        )
    } else {
      slopes_df$ltype <- ifelse(slopes_df$collinearity_flag, "dashed", "solid")
      p <- ggplot2::ggplot(slopes_df, ggplot2::aes(x = species, y = beta, fill = species)) +
        ggplot2::geom_col(width = 0.65, alpha = 0.85, linetype = slopes_df$ltype,
                          colour = "grey30", linewidth = 0.4)
    }
    
    p <- p +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
                             width = 0.22, colour = "grey20", linewidth = 0.55, na.rm = TRUE) +
      ggplot2::geom_text(ggplot2::aes(y = star_y, label = stars),
                         size = 4, colour = "grey15", na.rm = TRUE) +
      ggplot2::geom_text(ggplot2::aes(y = 0, label = r2_label),
                         hjust = -0.05, vjust = 0.5, size = 2.8, colour = "grey40",
                         na.rm = TRUE, position = ggplot2::position_nudge(y = -0.005)) +
      ggplot2::labs(title = paste(st, "\u2014", resp),
                    subtitle = paste(subtitle_parts, collapse = "  |  "),
                    x = NULL, y = beta_col) +
      ggplot2::coord_flip() +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold"),
        plot.subtitle = ggplot2::element_text(size = 9, colour = "grey40"),
        panel.grid.major.y = ggplot2::element_blank(),
        legend.position = "none"
      )
    
    if (!is.null(species_pal)) p <- p + ggplot2::scale_fill_manual(values = species_pal)
    
    plots[[gk]] <- p
    
    if (!is.null(export_dir)) {
      fname <- paste0("slopes_", st, "_", resp, ".png")
      ggplot2::ggsave(file.path(export_dir, fname), plot = p, width = 7,
                      height = max(3, 0.65 * nrow(slopes_df) + 2), dpi = 300, bg = "white")
      cat(sprintf("  \u2192 %s\n", fname))
    }
  }
  
  invisible(plots)
}


# ==============================================================================
# 8. PER-SPECIES x SITE SPATIAL GLS
# ==============================================================================

# ------------------------------------------------------------------------------
# .compute_r2_decomposition_gls — robust R^2 decomposition.
#
# When cor_structure == "none", R^2(lm) == R^2(gls) -> exact decomposition.
# Otherwise, a complementary pseudo-partial GLS R^2 is computed from
# normalised residuals (full model vs null GLS model), and a
# r2_decomp_reliable flag is exposed to signal the approximation.
# ------------------------------------------------------------------------------
.compute_r2_decomposition_gls <- function(df_r,
                                          form_null, form_ont, form_dist, form_full,
                                          mod_reml, cor_best, ont_col, resp) {
  
  mod_lm_null <- tryCatch(lm(form_null, data = df_r), error = function(e) NULL)
  mod_lm_ont  <- tryCatch(lm(form_ont,  data = df_r), error = function(e) NULL)
  mod_lm_dist <- tryCatch(lm(form_dist, data = df_r), error = function(e) NULL)
  mod_lm_full <- tryCatch(lm(form_full, data = df_r), error = function(e) NULL)
  
  r2_ont  <- if (!is.null(mod_lm_ont))  summary(mod_lm_ont)$r.squared  else NA_real_
  r2_dist <- if (!is.null(mod_lm_dist)) summary(mod_lm_dist)$r.squared else NA_real_
  r2_full <- if (!is.null(mod_lm_full)) summary(mod_lm_full)$r.squared else NA_real_
  
  r2_dist_unique <- if (!is.na(r2_full) && !is.na(r2_ont))  r2_full - r2_ont  else NA_real_
  r2_ont_unique  <- if (!is.na(r2_full) && !is.na(r2_dist)) r2_full - r2_dist else NA_real_
  r2_shared      <- if (!is.na(r2_full) && !is.na(r2_dist_unique) && !is.na(r2_ont_unique))
    r2_full - r2_dist_unique - r2_ont_unique else NA_real_
  
  cor_struct_name    <- if (is.null(cor_best)) "none" else class(cor_best)[1]
  r2_decomp_reliable <- is.null(cor_best)
  
  # Pseudo-GLS R^2: comparison of the normalised residuals of the full
  # model against a null GLS model sharing the same correlation structure.
  r2_gls_pseudo <- NA_real_
  
  if (!is.null(mod_reml) && !is.null(cor_best)) {
    
    mod_gls_null <- tryCatch(
      nlme::gls(form_null, data = df_r, correlation = cor_best, method = "REML",
                control = nlme::glsControl(optimMethod = "BFGS", maxIter = 200)),
      error = function(e) NULL
    )
    
    if (!is.null(mod_gls_null)) {
      resid_full <- residuals(mod_reml,     type = "normalized")
      resid_null <- residuals(mod_gls_null, type = "normalized")
      var_full   <- var(resid_full, na.rm = TRUE)
      var_null   <- var(resid_null, na.rm = TRUE)
      if (!is.na(var_null) && var_null > 0) r2_gls_pseudo <- 1 - var_full / var_null
    }
  }
  
  lrt_dist_vs_null <- tryCatch(anova(mod_lm_null, mod_lm_dist), error = function(e) NULL)
  lrt_ont_vs_null  <- tryCatch(anova(mod_lm_null, mod_lm_ont),  error = function(e) NULL)
  lrt_full_vs_ont  <- tryCatch(anova(mod_lm_ont,  mod_lm_full), error = function(e) NULL)
  lrt_full_vs_dist <- tryCatch(anova(mod_lm_dist, mod_lm_full), error = function(e) NULL)
  
  p_lrt_dist_brut    <- if (!is.null(lrt_dist_vs_null) && nrow(lrt_dist_vs_null) > 1) lrt_dist_vs_null[2, "Pr(>F)"] else NA_real_
  p_lrt_ont_brut     <- if (!is.null(lrt_ont_vs_null)  && nrow(lrt_ont_vs_null)  > 1) lrt_ont_vs_null[2,  "Pr(>F)"] else NA_real_
  p_lrt_dist_partial <- if (!is.null(lrt_full_vs_ont)  && nrow(lrt_full_vs_ont)  > 1) lrt_full_vs_ont[2,  "Pr(>F)"] else NA_real_
  p_lrt_ont_partial  <- if (!is.null(lrt_full_vs_dist) && nrow(lrt_full_vs_dist) > 1) lrt_full_vs_dist[2, "Pr(>F)"] else NA_real_
  
  cat(sprintf(
    "      [3] R\u00b2_full=%.3f | R\u00b2_dist_unique=%.3f | R\u00b2_ont_unique=%.3f | R\u00b2_shared=%.3f\n",
    ifelse(is.na(r2_full), NA, r2_full), ifelse(is.na(r2_dist_unique), NA, r2_dist_unique),
    ifelse(is.na(r2_ont_unique), NA, r2_ont_unique), ifelse(is.na(r2_shared), NA, r2_shared)
  ))
  
  if (!r2_decomp_reliable) {
    cat(sprintf("           \u26a0\ufe0f  Approximate R\u00b2 decomposition (cor. structure = %s \u2260 none)\n", cor_struct_name))
    if (!is.na(r2_gls_pseudo))
      cat(sprintf("           R\u00b2_pseudo_GLS = %.3f (normalised residuals, for verification)\n", r2_gls_pseudo))
    if (!is.na(r2_gls_pseudo) && !is.na(r2_full) && abs(r2_full - r2_gls_pseudo) > 0.10)
      cat(sprintf("           \u26a0\ufe0f  R\u00b2_LM vs R\u00b2_GLS gap > 0.10 (\u0394=%.3f) \u2014 interpret with caution\n",
                  abs(r2_full - r2_gls_pseudo)))
  }
  
  cat(sprintf("           LRT dist (raw) p=%.4f | LRT dist (partial|ont) p=%.4f\n",
              ifelse(is.na(p_lrt_dist_brut), NA, p_lrt_dist_brut),
              ifelse(is.na(p_lrt_dist_partial), NA, p_lrt_dist_partial)))
  
  list(
    r2_null = 0, r2_dist_only = r2_dist, r2_ont_only = r2_ont, r2_full = r2_full,
    r2_dist_unique = r2_dist_unique, r2_ont_unique = r2_ont_unique, r2_shared = r2_shared,
    r2_gls_pseudo = r2_gls_pseudo, r2_decomp_reliable = r2_decomp_reliable,
    p_lrt_dist_brut = p_lrt_dist_brut, p_lrt_ont_brut = p_lrt_ont_brut,
    p_lrt_dist_partial = p_lrt_dist_partial, p_lrt_ont_partial = p_lrt_ont_partial
  )
}

# ------------------------------------------------------------------------------
# run_gls_spatial — per-species x site spatial GLS.
#
#   Step 1: correlation structure selection (none/Exp/Gaus/Spher) by AIC on
#           ML fits.
#   Step 2: beta_distance inference in REML + permutation test (via
#           .permutation_test).
#   Step 3: R^2 decomposition (via .compute_r2_decomposition_gls).
#   Step 4: validation — Moran test on normalised residuals (via
#           test_moran_on_residuals).
# ------------------------------------------------------------------------------
run_gls_spatial <- function(df,
                            responses,
                            sites,
                            ont_col          = "ont",
                            nsim             = 999,
                            alpha            = 0.05,
                            min_n            = 10,
                            collinearity_thr = 0.4) {
  
  if (!requireNamespace("nlme",  quietly = TRUE)) stop("nlme is required")
  if (!requireNamespace("spdep", quietly = TRUE)) stop("spdep is required")
  
  required_cols  <- c("distance_rd", "X_m", "Y_m", ont_col)
  missing_global <- setdiff(required_cols, names(df))
  if (length(missing_global) > 0)
    stop("Missing columns in df: ", paste(missing_global, collapse = ", "),
         "\n\u2192 Re-run add_xy_coordinates(), add_distance_to_centers() and add_ont().")
  
  cat("\u2705 All required columns present:", paste(required_cols, collapse = ", "), "\n")
  
  results <- list()
  
  for (st in sites) {
    
    cat("\n", paste(rep("=", 60), collapse = ""), "\n")
    cat("Site:", st, "\n")
    cat(paste(rep("=", 60), collapse = ""), "\n")
    
    df_st <- df |> dplyr::filter(.data[["site"]] == st, !is.na(.data[["distance_rd"]]))
    if (nrow(df_st) == 0) { cat("  \u26a0\ufe0f  No observations for", st, "\u2014 site skipped\n"); next }
    
    for (sp in unique(df_st$species)) {
      
      cat("\n  Species:", sp, "\n")
      
      for (resp in responses) {
        
        cat("    Variable:", resp, "\n")
        
        if (!resp %in% names(df_st))    { cat("      column absent \u2014 skipped\n"); next }
        if (!ont_col %in% names(df_st)) { cat("      ont absent \u2014 skipped\n");     next }
        
        cols_needed <- c(resp, "distance_rd", ont_col, "X_m", "Y_m")
        
        df_r <- df_st |>
          dplyr::filter(species == sp) |>
          dplyr::select(dplyr::all_of(cols_needed)) |>
          tidyr::drop_na()
        
        n <- nrow(df_r)
        if (n < min_n) { cat("      skipped (n =", n, "< min_n =", min_n, ")\n"); next }
        
        df_r[[resp]]          <- as.numeric(scale(df_r[[resp]]))
        df_r[["distance_rd"]] <- as.numeric(scale(df_r[["distance_rd"]]))
        df_r[[ont_col]]       <- as.numeric(scale(df_r[[ont_col]]))
        
        cor_test   <- tryCatch(cor.test(df_r[["distance_rd"]], df_r[[ont_col]], method = "pearson"),
                               error = function(e) NULL)
        r_dist_ont <- if (!is.null(cor_test)) as.numeric(cor_test$estimate) else NA_real_
        
        if (!is.na(r_dist_ont) && abs(r_dist_ont) >= collinearity_thr)
          cat(sprintf("      \u26a0\ufe0f  Collinearity distance x %s: r = %.2f\n", ont_col, r_dist_ont))
        
        form_null <- as.formula(paste0(resp, " ~ 1"))
        form_ont  <- as.formula(paste0(resp, " ~ ", ont_col))
        form_dist <- as.formula(paste0(resp, " ~ distance_rd"))
        form_full <- as.formula(paste0(resp, " ~ distance_rd + ", ont_col))
        
        # ================================================================
        # STEP 1 — correlation structure selection (AIC on ML fits)
        # ================================================================
        
        fit_gls <- function(formula, cor_struct = NULL) {
          tryCatch(
            nlme::gls(formula, data = df_r, correlation = cor_struct, method = "ML",
                      control = nlme::glsControl(optimMethod = "BFGS", maxIter = 200)),
            error   = function(e) NULL,
            warning = function(w) tryCatch(
              nlme::gls(formula, data = df_r, correlation = cor_struct, method = "ML",
                        control = nlme::glsControl(optimMethod = "Nelder-Mead", maxIter = 500)),
              error = function(e2) NULL
            )
          )
        }
        
        gls_none  <- fit_gls(form_full)
        gls_exp   <- fit_gls(form_full, nlme::corExp(  form = ~ X_m + Y_m, nugget = TRUE))
        gls_gaus  <- fit_gls(form_full, nlme::corGaus( form = ~ X_m + Y_m, nugget = TRUE))
        gls_spher <- fit_gls(form_full, nlme::corSpher(form = ~ X_m + Y_m, nugget = TRUE))
        
        aic_vals <- c(
          none  = if (!is.null(gls_none))  AIC(gls_none)  else Inf,
          Exp   = if (!is.null(gls_exp))   AIC(gls_exp)   else Inf,
          Gaus  = if (!is.null(gls_gaus))  AIC(gls_gaus)  else Inf,
          Spher = if (!is.null(gls_spher)) AIC(gls_spher) else Inf
        )
        
        aic_table <- data.frame(structure = names(aic_vals), AIC = round(aic_vals, 2),
                                dAIC = round(aic_vals - min(aic_vals), 2)) |> dplyr::arrange(AIC)
        
        best_name <- names(which.min(aic_vals))
        cor_best  <- switch(best_name,
                            none  = NULL,
                            Exp   = nlme::corExp(  form = ~ X_m + Y_m, nugget = TRUE),
                            Gaus  = nlme::corGaus( form = ~ X_m + Y_m, nugget = TRUE),
                            Spher = nlme::corSpher(form = ~ X_m + Y_m, nugget = TRUE))
        
        cat(sprintf("      [1] Structure retained: %s (min dAIC=0)\n", best_name))
        print(aic_table)
        
        # ================================================================
        # STEP 2 — beta_distance inference (REML + permutation)
        # ================================================================
        
        mod_reml <- tryCatch(
          nlme::gls(form_full, data = df_r, correlation = cor_best, method = "REML",
                    control = nlme::glsControl(optimMethod = "BFGS", maxIter = 200)),
          error = function(e) NULL
        )
        if (is.null(mod_reml)) { cat("      \u26a0\ufe0f  REML failed \u2014 skipped\n"); next }
        
        coef_sum <- summary(mod_reml)$tTable
        if (!"distance_rd" %in% rownames(coef_sum)) { cat("      beta_distance absent \u2014 skipped\n"); next }
        
        beta_dist <- coef_sum["distance_rd", "Value"]
        se_dist   <- coef_sum["distance_rd", "Std.Error"]
        t_val     <- coef_sum["distance_rd", "t-value"]
        p_param   <- coef_sum["distance_rd", "p-value"]
        
        perm <- .permutation_test(
          nsim = nsim,
          generate_fn = function(i) {
            d <- df_r
            d[["distance_rd"]] <- sample(d[["distance_rd"]])
            d
          },
          stat_fn = function(d) {
            mp <- nlme::gls(form_full, data = d, correlation = cor_best, method = "ML",
                            control = nlme::glsControl(maxIter = 100))
            summary(mp)$tTable["distance_rd", "Value"]
          },
          observed    = beta_dist,
          alternative = "two.sided"
        )
        
        cat(sprintf(
          "      [2] beta_distance = %.3f (SE=%.3f) | p_param=%.4f | p_perm=%.4f\n",
          beta_dist, se_dist, p_param, ifelse(is.na(perm$p_value), NA, perm$p_value)
        ))
        
        # ================================================================
        # STEP 3 — R^2 decomposition with reliability flag
        # ================================================================
        
        r2_res <- .compute_r2_decomposition_gls(
          df_r = df_r, form_null = form_null, form_ont = form_ont,
          form_dist = form_dist, form_full = form_full,
          mod_reml = mod_reml, cor_best = cor_best, ont_col = ont_col, resp = resp
        )
        
        # ================================================================
        # STEP 4 — Validation: Moran test on the retained GLS's normalised
        # residuals
        # ================================================================
        
        resid_gls  <- residuals(mod_reml, type = "normalized")
        coords_mat <- as.matrix(df_r[, c("X_m", "Y_m")])
        
        moran_res <- test_moran_on_residuals(resid_gls, coords_mat, alpha = alpha)
        
        cat(sprintf(
          "      [4] Residual Moran: I=%.3f p=%.4f %s\n",
          ifelse(is.na(moran_res$I), NA, moran_res$I),
          ifelse(is.na(moran_res$p), NA, moran_res$p),
          moran_res$flag
        ))
        
        key_res <- paste(st, sp, resp, sep = "_")
        
        results[[key_res]] <- list(
          site = st, species = sp, response = resp, n = n, r_dist_ont = r_dist_ont,
          cor_structure = best_name, aic_table = aic_table,
          model = mod_reml, beta_distance = beta_dist, se_distance = se_dist,
          t_value = t_val, p_param = p_param, p_perm = perm$p_value,
          perm_effects = perm$perm_values,
          r2_null = r2_res$r2_null, r2_dist_only = r2_res$r2_dist_only,
          r2_ont_only = r2_res$r2_ont_only, r2_full = r2_res$r2_full,
          r2_dist_unique = r2_res$r2_dist_unique, r2_ont_unique = r2_res$r2_ont_unique,
          r2_shared = r2_res$r2_shared, r2_gls_pseudo = r2_res$r2_gls_pseudo,
          r2_decomp_reliable = r2_res$r2_decomp_reliable,
          p_lrt_dist_brut = r2_res$p_lrt_dist_brut, p_lrt_ont_brut = r2_res$p_lrt_ont_brut,
          p_lrt_dist_partial = r2_res$p_lrt_dist_partial, p_lrt_ont_partial = r2_res$p_lrt_ont_partial,
          moran_I = moran_res$I, moran_p = moran_res$p, moran_flag = moran_res$flag
        )
      }
    }
  }
  
  results
}

# ------------------------------------------------------------------------------
# summary_gls_spatial — summary table with Holm correction.
# ------------------------------------------------------------------------------
summary_gls_spatial <- function(gls_results, alpha = 0.05) {
  
  if (is.null(gls_results) || length(gls_results) == 0) {
    cat("\u26a0\ufe0f  gls_results is empty.\n")
    return(data.frame())
  }
  
  valid_keys <- names(gls_results)[sapply(names(gls_results), function(k) {
    r <- gls_results[[k]]
    !is.null(r$response) && !is.null(r$beta_distance) && !is.null(r$site)
  })]
  
  if (length(valid_keys) == 0) {
    cat("\u26a0\ufe0f  No valid entries in gls_results.\n")
    return(data.frame())
  }
  
  rows <- lapply(valid_keys, function(key) {
    r       <- gls_results[[key]]
    p_perm  <- .safe_value(r$p_perm)
    p_param <- .safe_value(r$p_param)
    p_use   <- if (!is.na(p_perm)) p_perm else p_param
    moran_p <- .safe_value(r$moran_p)
    
    r2_reliable <- isTRUE(r$r2_decomp_reliable)
    r2_pseudo   <- .safe_value(r$r2_gls_pseudo)
    r2_full_val <- .safe_value(r$r2_full)
    
    warning_r2 <- if (!r2_reliable && !is.na(r2_pseudo) && !is.na(r2_full_val) &&
                      abs(r2_full_val - r2_pseudo) > 0.10)
      paste0("\u26a0 \u0394=", round(abs(r2_full_val - r2_pseudo), 3))
    else if (!r2_reliable) "approx." else "reliable"
    
    data.frame(
      site = .safe_value(r$site, NA_character_),
      species = .safe_value(r$species, NA_character_),
      response = .safe_value(r$response, NA_character_),
      n = .safe_value(r$n, NA_integer_),
      r_dist_ont = round(.safe_value(r$r_dist_ont), 3),
      cor_structure = .safe_value(r$cor_structure, NA_character_),
      beta_distance = round(.safe_value(r$beta_distance), 3),
      se_distance = round(.safe_value(r$se_distance), 3),
      t_value = round(.safe_value(r$t_value), 3),
      p_param = round(p_param, 4),
      p_perm = round(p_perm, 4),
      stars = .pvalue_stars(p_use),
      r2_full = round(.safe_value(r$r2_full), 3),
      r2_dist_unique = round(.safe_value(r$r2_dist_unique), 3),
      r2_ont_unique = round(.safe_value(r$r2_ont_unique), 3),
      r2_shared = round(.safe_value(r$r2_shared), 3),
      r2_gls_pseudo = round(r2_pseudo, 3),
      r2_decomp_reliable = r2_reliable,
      warning_r2 = warning_r2,
      p_lrt_dist_brut = round(.safe_value(r$p_lrt_dist_brut), 4),
      p_lrt_dist_partial = round(.safe_value(r$p_lrt_dist_partial), 4),
      p_lrt_ont_partial = round(.safe_value(r$p_lrt_ont_partial), 4),
      moran_I_resid = round(.safe_value(r$moran_I), 3),
      moran_p_resid = round(moran_p, 4),
      sac_residuelle = !is.na(moran_p) & moran_p < alpha,
      stringsAsFactors = FALSE
    )
  })
  
  out <- dplyr::bind_rows(rows)
  if (nrow(out) == 0) return(out)
  
  out <- out |>
    dplyr::group_by(site, species) |>
    dplyr::mutate(
      p_perm_holm             = p.adjust(p_perm, method = "holm"),
      p_param_holm            = p.adjust(p_param, method = "holm"),
      p_lrt_dist_partial_holm = p.adjust(p_lrt_dist_partial, method = "holm"),
      stars_holm              = .pvalue_stars(p_perm_holm)
    ) |>
    dplyr::ungroup() |>
    dplyr::arrange(response, site, species)
  
  n_approx <- sum(!out$r2_decomp_reliable, na.rm = TRUE)
  if (n_approx > 0) {
    cat(sprintf("\n\u26a0\ufe0f  %d cases with an approximate R\u00b2 decomposition (cor_structure \u2260 none).\n", n_approx))
    cat("   Columns 'r2_gls_pseudo' and 'warning_r2' are available for verification.\n")
    cat("   Interpret r2_dist_unique / r2_shared with caution for these cases.\n\n")
  }
  
  out
}