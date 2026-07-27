# ============================================================================
# test_mem_varpart.R  —  EXPERIMENTAL / TEST (not sourced by main_spatial.R)
# ----------------------------------------------------------------------------
# Refines the MEM signal statistically. For each species x site x trait:
#   1. Rebuild the ACTIVE (min_conn1) neighbour graph + MEMs on the complete-
#      case subset (so MEM / MSR stay aligned with the trait).
#   2. Select the spatial MEMs (broad + fine) with the Blanchet procedure.
#   3. VARIATION PARTITIONING of the trait between [distance_rd + ontogeny] and
#      [selected MEMs] -> adjusted-R2 fractions:
#        R2a_dist_pure    = distance effect independent of residual spatial str.
#        R2a_shared       = distance component that IS the spatial structure
#        R2a_spatial_pure = spatial structure unrelated to distance (env. gradient)
#      with permutation tests of the pure fractions.
#   4. MORAN SPECTRAL RANDOMIZATION (MSR) test of trait ~ distance: a p-value
#      that accounts for the trait's spatial autocorrelation (Wagner & Dray 2015).
#
# Requires spatial_model.R to be sourced first (uses .parse_key,
# .permutation_test, build_weights_minimal_connected) + vegan, adespatial.
# ============================================================================

run_mem_varpart <- function(df, valid_keys, responses,
                            dist_col = "distance_rd", ont_col = "ont",
                            power = 1, nsim = 999, alpha = 0.05) {

  stopifnot(requireNamespace("vegan",      quietly = TRUE),
            requireNamespace("adespatial", quietly = TRUE))

  # Blanchet selection (global gate + adjusted-R2 double stop) on a MEM subset.
  .sel <- function(y, memsub) {
    if (ncol(memsub) == 0) return(character(0))
    X   <- as.data.frame(memsub)
    lmf <- tryCatch(lm(y ~ ., data = X), error = function(e) NULL)
    if (is.null(lmf)) return(character(0))
    r2  <- summary(lmf)$r.squared; r2a <- summary(lmf)$adj.r.squared
    if (!is.finite(r2) || r2 <= 0) return(character(0))
    p <- .permutation_test(nsim, function(i) sample(y),
           function(yp) summary(lm(yp ~ ., data = X))$r.squared, r2, "greater")
    if (is.na(p$p_value) || p$p_value >= alpha) return(character(0))
    fwd <- tryCatch(adespatial::forward.sel(Y = y, X = X, alpha = alpha,
             nperm = nsim, R2thresh = max(0, r2a)), error = function(e) NULL)
    if (is.null(fwd) || nrow(fwd) == 0) return(character(0))
    fwd$variables
  }

  out <- list()

  for (key in valid_keys) {

    parsed <- .parse_key(key); sp <- parsed$species; st <- parsed$site
    base <- df |> dplyr::filter(species == sp, site == st,
                                !is.na(.data[[dist_col]]), !is.na(.data[[ont_col]]),
                                !is.na(X_m), !is.na(Y_m))
    if (nrow(base) < 12) next

    for (resp in responses) {

      d <- base[is.finite(base[[resp]]), , drop = FALSE]
      if (nrow(d) < 12) next
      n <- nrow(d)

      lw  <- tryCatch(build_weights_minimal_connected(
                        list(s = d[, c("X_m", "Y_m")]), power = power)[[1]],
                      error = function(e) NULL)
      if (is.null(lw)) next
      mem <- tryCatch(adespatial::mem(lw, MEM.autocor = "all"), error = function(e) NULL)
      if (is.null(mem)) next
      ev    <- as.numeric(attr(mem, "values"))
      memdf <- as.data.frame(mem)

      y  <- as.numeric(scale(d[[resp]]))
      X1 <- data.frame(dist = as.numeric(scale(d[[dist_col]])),
                       ont  = as.numeric(scale(d[[ont_col]])))

      sel <- unique(c(
        if (any(ev > 0)) .sel(y, memdf[, which(ev > 0), drop = FALSE]) else character(0),
        if (any(ev < 0)) .sel(y, memdf[, which(ev < 0), drop = FALSE]) else character(0)
      ))
      n_mem <- length(sel)

      r_dist <- suppressWarnings(cor(y, X1$dist))

      # MSR test of trait ~ distance (null preserves the trait's autocorrelation)
      p_msr <- NA_real_
      msr_null <- tryCatch(adespatial::msr(y, lw, nrepet = nsim), error = function(e) NULL)
      if (!is.null(msr_null)) {
        null_r <- apply(as.matrix(msr_null), 2, function(z) cor(z, X1$dist))
        p_msr  <- (1 + sum(abs(null_r) >= abs(r_dist), na.rm = TRUE)) /
                  (1 + sum(is.finite(null_r)))
      }

      row <- data.frame(
        species = sp, site = st, response = resp, n = n, n_mem = n_mem,
        r_dist = round(r_dist, 3), p_msr_dist = round(p_msr, 4),
        R2a_dist_pure = NA_real_, R2a_shared = NA_real_,
        R2a_spatial_pure = NA_real_, R2a_total = NA_real_,
        p_dist_pure = NA_real_, p_spatial_pure = NA_real_,
        stringsAsFactors = FALSE)

      if (n_mem > 0) {
        X2 <- memdf[, sel, drop = FALSE]
        vp <- tryCatch(vegan::varpart(y, X1, X2), error = function(e) NULL)
        if (!is.null(vp)) {
          fr <- vp$part$indfract$Adj.R.square   # [a] dist|spat, [b] shared, [c] spat|dist, [d] resid
          row$R2a_dist_pure    <- round(fr[1], 3)
          row$R2a_shared       <- round(fr[2], 3)
          row$R2a_spatial_pure <- round(fr[3], 3)
          row$R2a_total        <- round(1 - fr[4], 3)
          row$p_dist_pure    <- tryCatch(
            anova(vegan::rda(y, X1, X2), permutations = nsim)$`Pr(>F)`[1],
            error = function(e) NA_real_)
          row$p_spatial_pure <- tryCatch(
            anova(vegan::rda(y, X2, X1), permutations = nsim)$`Pr(>F)`[1],
            error = function(e) NA_real_)
        }
      } else {
        vp1 <- tryCatch(vegan::rda(y, X1), error = function(e) NULL)
        if (!is.null(vp1))
          row$R2a_dist_pure <- round(vegan::RsquareAdj(vp1)$adj.r.squared, 3)
      }

      out[[length(out) + 1]] <- row
    }

    cat(sprintf("[OK] varpart: %-20s\n", key))
  }

  dplyr::bind_rows(out)
}
