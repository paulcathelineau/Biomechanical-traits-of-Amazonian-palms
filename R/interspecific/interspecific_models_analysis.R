# ============================================================================
# interspecific_models_analysis.R
# ----------------------------------------------------------------------------
# ROLE   : Preliminary-LMM outlier flagging (sensitivity only).
#          Library sourced by main_interspecific.R (PART 2).
# PROVIDES
#   prepare_from_global_model(mod, response_name, transform, alpha, remove_outliers)
#       Rebuild the model frame, optionally log-transform, refit a preliminary
#       homoscedastic LMM, and flag (optionally drop) DHARMa outliers.
# REQUIRES : tidyverse/dplyr, lme4, DHARMa.
# ============================================================================

# ----------------------------------------------------------------------
# 3 : Retrieve models from the global .rds and filter outliers
# ----------------------------------------------------------------------
# remove_outliers = FALSE (default here) keeps ALL observations in the main
# analysis -- automatic DHARMa exclusion, which is judged under a homoscedastic
# preliminary model and therefore over-flags naturally variable species, is
# reported only for transparency and used as a sensitivity analysis (set TRUE).
prepare_from_global_model <- function(mod, response_name, transform = c("log", "none"),
                                      alpha = 0.005, remove_outliers = FALSE) {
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
    # Cause-based removal (ALWAYS applied, independent of remove_outliers): a
    # mechanical property equal to zero is physically impossible (e.g. a strain
    # at rupture of 0 means rupture without deformation) and treated as a
    # recording error. Log-transformed traits already drop non-positive values
    # above; here we enforce the same positivity for the untransformed trait.
    n0 <- nrow(df_y)
    df_y <- df_y |>
      dplyr::filter(is.finite(.data[[response_name]]),
                    .data[[response_name]] > 0)
    n1 <- nrow(df_y)
    if (n0 > n1)
      message("[", response_name, "] dropped ", n0 - n1,
              " non-positive value(s) (physically impossible, e.g. value = 0).")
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

  message("[", response_name, "] DHARMa outliers flagged: ", length(out_ids), "/", nrow(df_y),
          if (!remove_outliers) "  (RETAINED -- main analysis keeps all observations)"
          else                  "  (REMOVED -- sensitivity analysis)")

  if (remove_outliers && length(out_ids) > 0) {
    # Drop the rows matching these outliers (sensitivity analysis only)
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

