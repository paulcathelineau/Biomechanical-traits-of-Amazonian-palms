# ============================================================================
# interspecific_models_analysis.R
# ----------------------------------------------------------------------------
# ROLE   : Outlier filtering + multivariate analyses.
#          Library sourced by main_interspecific.R (PARTS 2 and 6).
# PROVIDES
#   prepare_from_global_model(mod, response_name, transform, alpha)
#       Rebuild the model frame, optionally log-transform, refit and drop the
#       DHARMa outliers -> one clean data frame per trait.
#   prepare_multivariate(df, vars, sp_valid)  build the raw multivariate table
#   run_pca(df_mv, vars)                       PCA + explained variance
#   run_lda(df_mv, vars)                       LDA + LOO-CV confusion matrix
# REQUIRES : tidyverse/dplyr, lme4, DHARMa, MASS.
# ============================================================================

# ----------------------------------------------------------------------
# 3 : Retrieve models from the global .rds and filter outliers
# ----------------------------------------------------------------------
prepare_from_global_model <- function(mod, response_name, transform = c("log", "none"),
                                      alpha = 0.005) {
  transform <- match.arg(transform)
  lower <- alpha / 2
  upper <- 1 - alpha / 2

  df_y <- stats::model.frame(mod)

  if (!response_name %in% names(df_y)) {
    stop("Variable ", response_name, " not found in the model.frame.")
  }

  if (transform == "log") {
    n0 <- nrow(df_y)
    df_y <- df_y |>
      dplyr::filter(is.finite(.data[[response_name]]),
                    .data[[response_name]] > 0)
    n1 <- nrow(df_y)
    message("[", response_name, "] log-transform: ",
            n1, "/", n0, " rows kept (", n0 - n1, " dropped).")
    resp_col <- paste0("log_", response_name)
    df_y <- df_y |>
      dplyr::mutate(!!resp_col := log(.data[[response_name]]))
  } else {
    resp_col <- response_name
  }

  form <- stats::as.formula(paste0(resp_col, " ~ species + (1 | base_id)"))
  m1 <- lme4::lmer(form, data = df_y)

  set.seed(42)
  res <- DHARMa::simulateResiduals(m1, refit = FALSE)
  r   <- as.numeric(res$scaledResiduals)

  is_out <- (r < lower | r > upper)

  mf <- stats::model.frame(m1)
  used_ids <- as.integer(rownames(mf))
  if (any(is.na(used_ids))) {
    df_y <- df_y |>
      dplyr::mutate(.row_id_tmp = dplyr::row_number())
    m1 <- lme4::lmer(form, data = df_y)
    mf <- stats::model.frame(m1)
    used_ids <- mf$.row_id_tmp
  }
  out_ids <- used_ids[is_out]

  message("[", response_name, "] Number of DHARMa outliers: ", length(out_ids))

  if (length(out_ids) > 0) {
    # Drop the rows matching these outliers
    keep <- ! (seq_len(nrow(df_y)) %in% match(out_ids, used_ids))
    df_clean <- df_y[keep, , drop = FALSE]
  } else {
    df_clean <- df_y
  }

  invisible(list(
    df_clean = df_clean,
    resp_col = resp_col,
    n_out    = length(out_ids)
  ))
}

# ----------------------------------------------------------------------------
# MULTIVARIATE ANALYSIS — PCA + LDA
# ----------------------------------------------------------------------------

# ── 0. Palette and valid-species filter ──────────────────────────────────────
species_valid <- c("bataua", "bacaba", "oleracea", "paramaca", "sciophilum")

mech_vars <- c("density", "young_modulus", "ultimate_tensile_strength", "maximum_strain")

# ── 1. Build the raw multivariate table ──────────────────────────────────────
# Start from df (raw, before log-transform) with the 4 raw variables.
# Filter: valid species + listwise deletion on the 4 variables.

prepare_multivariate <- function(df, vars = mech_vars, sp_valid = species_valid) {

  df_mv <- df[as.character(df$species) %in% sp_valid, c("species", "base_id", vars)]
  df_mv$species <- factor(as.character(df_mv$species), levels = sp_valid)

  # Listwise deletion
  df_mv <- df_mv[complete.cases(df_mv[, vars]), ]

  message(
    "Multivariate table: ", nrow(df_mv), " observations x ", length(vars),
    " variables — ", nlevels(df_mv$species), " species"
  )

  df_mv
}

# ── 2. PCA ───────────────────────────────────────────────────────────────────

run_pca <- function(df_mv, vars = mech_vars) {

  pca <- prcomp(df_mv[, vars], center = TRUE, scale. = TRUE)

  # Explained variance
  var_exp <- summary(pca)$importance
  cat("\n=== PCA — Explained variance ===\n")
  print(var_exp)

  # Scores + metadata
  scores_df <- as.data.frame(pca$x)
  scores_df$species  <- df_mv$species
  scores_df$base_id  <- df_mv$base_id

  # Loadings
  loadings_df <- as.data.frame(pca$rotation)
  loadings_df$variable <- rownames(loadings_df)

  list(
    pca         = pca,
    scores_df   = scores_df,
    loadings_df = loadings_df,
    var_exp     = var_exp
  )
}

# ── 3. LDA ───────────────────────────────────────────────────────────────────

run_lda <- function(df_mv, vars = mech_vars) {

  lda_mod <- MASS::lda(
    species ~ .,
    data  = df_mv[, c("species", vars)],
    prior = rep(1 / length(unique(df_mv$species)), length(unique(df_mv$species)))  # uniform prior
  )

  cat("\n=== LDA — Discriminant coefficients ===\n")
  print(lda_mod$scaling)

  cat("\n=== LDA — Proportion of trace (variance explained per axis) ===\n")
  print(lda_mod$svd^2 / sum(lda_mod$svd^2))

  # LD scores
  lda_pred   <- predict(lda_mod, df_mv[, c("species", vars)])
  scores_lda <- as.data.frame(lda_pred$x)
  scores_lda$species   <- df_mv$species
  scores_lda$base_id   <- df_mv$base_id
  scores_lda$predicted <- lda_pred$class

  # Reclassification rate (leave-one-out CV)
  lda_cv  <- MASS::lda(
    species ~ .,
    data  = df_mv[, c("species", vars)],
    prior = rep(1 / length(unique(df_mv$species)), length(unique(df_mv$species))),
    CV    = TRUE
  )

  conf_mat    <- table(Observed = df_mv$species, Predicted = lda_cv$class)
  taux_global <- sum(diag(conf_mat)) / sum(conf_mat)

  cat("\n=== LDA — Confusion matrix (LOO-CV) ===\n")
  print(conf_mat)
  cat("\nOverall reclassification rate (LOO-CV):", round(taux_global * 100, 1), "%\n")

  list(
    lda_mod     = lda_mod,
    scores_lda  = scores_lda,
    conf_mat    = conf_mat,
    taux_global = taux_global,
    prop_trace  = lda_mod$svd^2 / sum(lda_mod$svd^2)
  )
}
