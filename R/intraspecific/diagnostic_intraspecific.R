# ============================================================================
# diagnostic_intraspecific.R
# ----------------------------------------------------------------------------
# ROLE   : Data-driven diagnostics for the intraspecific LMMs.
#          Library sourced by main_intraspecific.R (PART 2).
# PROVIDES
#   diagnostic_intra(df_sp, response, sp_name, ...)
#       For one species x trait: add the ontogenetic covariate, compare the
#       candidate response scales (raw vs log) with DHARMa + AICc, keep the
#       best one, conditionally remove DHARMa outliers, and export a
#       diagnostic PNG, CSVs and a text report.
#
# METHOD
#   1. TRANSFORMATION CHOICE IS DATA-DRIVEN.
#      For every response with a candidate log scale (all but maximum_strain),
#      two preliminary models are fitted on the SAME subset: one on the raw
#      scale, one on log(y). Both are checked with DHARMa (dispersion,
#      uniformity). The scale with fewer significant problems (p < 0.05) is
#      kept; ties are broken by AICc, then by parsimony (raw scale preferred).
#   2. OUTLIER REMOVAL IS CONDITIONAL.
#      Observations with extreme DHARMa residuals are removed ONLY IF the
#      selected model fails at least one DHARMa test (dispersion, uniformity,
#      outliers) at p < 0.05. A well-calibrated model keeps all observations.
# REQUIRES : tidyverse, lme4, DHARMa, readr, MuMIn.
# ============================================================================

library(tidyverse)
library(lme4)
library(DHARMa)
library(readr)


# ------------------------------------------------------------------------------
# 1. Candidate transformations
# ------------------------------------------------------------------------------
# For each variable, the CANDIDATE transformation to compare against the raw
# scale. maximum_strain has no log candidate (it can be zero/negative depending
# on the unit): it stays on its raw scale, no comparison needed.

intra_transformations <- list(

  density = list(
    transformed_name = "log_density",
    fun = function(x) {
      ifelse(is.finite(x) & x > 0, log(x), NA_real_)
    }
  ),

  young_modulus = list(
    transformed_name = "log_young_modulus",
    fun = function(x) {
      ifelse(is.finite(x) & x > 0, log(x), NA_real_)
    }
  ),

  ultimate_tensile_strength = list(
    transformed_name = "log_ultimate_tensile_strength",
    fun = function(x) {
      ifelse(is.finite(x) & x > 0, log(x), NA_real_)
    }
  ),

  specific_modulus = list(
    transformed_name = "log_specific_modulus",
    fun = function(x) {
      ifelse(is.finite(x) & x > 0, log(x), NA_real_)
    }
  ),

  maximum_strain = list(
    transformed_name = "maximum_strain",  # no log candidate
    fun = function(x) {
      as.numeric(x)
    }
  )
)


# ------------------------------------------------------------------------------
# 2. Helper to extract a field from a DHARMa test object
# ------------------------------------------------------------------------------

extract_test_value <- function(test_object, field) {

  if (is.null(test_object)) {
    return(NA_real_)
  }

  value <- test_object[[field]]

  if (is.null(value) || length(value) == 0) {
    return(NA_real_)
  }

  suppressWarnings(
    as.numeric(value)[1]
  )
}


# ------------------------------------------------------------------------------
# 3. Build the transformation candidates for a given response
# ------------------------------------------------------------------------------
# Returns a named list of candidates, each with $name (transformed column name)
# and $fun (transformation function). When there is no distinct log candidate
# (maximum_strain), a single "raw" candidate is returned: no comparison needed.

build_transformation_candidates <- function(response) {

  candidates <- list(
    raw = list(name = response, fun = function(x) as.numeric(x))
  )

  if (response %in% names(intra_transformations)) {
    info <- intra_transformations[[response]]

    if (!identical(info$transformed_name, response)) {
      candidates$log <- list(
        name = info$transformed_name,
        fun  = info$fun
      )
    }
  }

  candidates
}


# ------------------------------------------------------------------------------
# 4. Evaluate one candidate: fit + DHARMa tests + AICc
# ------------------------------------------------------------------------------

.evaluate_candidate <- function(df_common, candidate_name_col, nsim = 1000, seed = 123) {

  f <- stats::as.formula(
    paste0(candidate_name_col, " ~ site + ont + (1 | base_id)")
  )

  m <- tryCatch(
    lme4::lmer(
      formula = f,
      data = df_common,
      REML = FALSE,
      control = lme4::lmerControl(
        optimizer = "bobyqa",
        optCtrl = list(maxfun = 2e5)
      )
    ),
    error = function(e) NULL
  )

  if (is.null(m)) {
    return(list(ok = FALSE))
  }

  set.seed(seed)
  dh <- tryCatch(
    DHARMa::simulateResiduals(fittedModel = m, n = nsim, refit = FALSE),
    error = function(e) NULL
  )

  if (is.null(dh)) {
    return(list(ok = FALSE))
  }

  disp <- tryCatch(DHARMa::testDispersion(dh), error = function(e) NULL)
  unif <- tryCatch(DHARMa::testUniformity(dh), error = function(e) NULL)
  outl <- tryCatch(DHARMa::testOutliers(dh), error = function(e) NULL)

  p_dispersion <- extract_test_value(disp, "p.value")
  p_uniformity <- extract_test_value(unif, "p.value")
  p_outliers   <- extract_test_value(outl, "p.value")

  # Number of significant "structural" tests (dispersion, uniformity).
  # testOutliers is deliberately not counted here: it feeds the outlier
  # removal decision, not the transformation choice.
  n_fail <- sum(c(p_dispersion, p_uniformity) < 0.05, na.rm = TRUE)

  list(
    ok = TRUE,
    formula = f,
    model = m,
    dharma = dh,
    tests = list(dispersion = disp, uniformity = unif, outliers = outl),
    p_dispersion = p_dispersion,
    p_uniformity = p_uniformity,
    p_outliers = p_outliers,
    n_fail = n_fail,
    aicc = tryCatch(MuMIn::AICc(m), error = function(e) NA_real_)
  )
}


# ------------------------------------------------------------------------------
# 5. Main diagnostic
# ------------------------------------------------------------------------------

diagnostic_intra <- function(
    df_sp,
    response,
    sp_name,
    out_dir = diag_out_dir,
    alpha_outlier = 0.005,
    nsim = 1000,
    verbose = TRUE
) {

  # --------------------------------------------------------------------------
  # Checks
  # --------------------------------------------------------------------------

  if (!is.data.frame(df_sp)) {
    stop("df_sp must be a data.frame.")
  }

  if (!response %in% names(df_sp)) {
    stop("Variable missing for ", sp_name, ": ", response)
  }

  if (
    !is.numeric(alpha_outlier) ||
    length(alpha_outlier) != 1 ||
    alpha_outlier <= 0 ||
    alpha_outlier >= 1
  ) {
    stop("alpha_outlier must lie between 0 and 1.")
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


  # --------------------------------------------------------------------------
  # Add the ontogenetic covariate
  # --------------------------------------------------------------------------

  df2 <- add_ont(df_sp = df_sp, sp_name = sp_name)

  if (!"ont" %in% names(df2)) {
    stop("The `ont` variable was not created for: ", sp_name)
  }


  # --------------------------------------------------------------------------
  # Common base dataset (before transforming the response)
  # --------------------------------------------------------------------------

  df_base <- df2 %>%
    dplyr::filter(
      !is.na(.data[[response]]),
      is.finite(.data[[response]]),
      !is.na(ont),
      is.finite(ont),
      !is.na(site),
      !is.na(base_id)
    ) %>%
    droplevels()


  # --------------------------------------------------------------------------
  # Build the candidates + the transformed columns
  # --------------------------------------------------------------------------

  candidates_def <- build_transformation_candidates(response)

  for (cand_key in names(candidates_def)) {
    col_name <- candidates_def[[cand_key]]$name
    df_base[[col_name]] <- candidates_def[[cand_key]]$fun(df_base[[response]])
  }

  # Keep only rows valid for ALL candidates, so the AICc / DHARMa comparison
  # uses a strictly identical sample between the raw and log scales.
  valid_cols <- vapply(candidates_def, function(c) c$name, character(1))

  common_valid <- Reduce(
    `&`,
    lapply(valid_cols, function(cn) is.finite(df_base[[cn]]))
  )

  df_common <- df_base[common_valid, ] %>% droplevels()

  n_initial <- nrow(df_common)
  n_individuals <- dplyr::n_distinct(df_common$base_id)
  n_sites <- dplyr::n_distinct(df_common$site)

  if (n_initial < 10) {
    stop("Not enough observations for ", response, " in ", sp_name, ": n = ", n_initial)
  }

  if (n_individuals < 3) {
    stop("Not enough individuals for ", response, " in ", sp_name, ": n = ", n_individuals)
  }

  if (n_sites < 2) {
    stop(
      "Only one site is represented for ", response, " in ", sp_name,
      ". The full site + ont model cannot be fitted."
    )
  }


  # --------------------------------------------------------------------------
  # Evaluate the candidates (1 or 2 depending on the variable)
  # --------------------------------------------------------------------------

  evaluations <- purrr::imap(candidates_def, function(cand, cand_key) {
    res <- .evaluate_candidate(df_common, cand$name, nsim = nsim)
    res$candidate_key <- cand_key
    res$response_model <- cand$name
    res
  })

  evaluations_ok <- purrr::keep(evaluations, ~ isTRUE(.x$ok))

  if (length(evaluations_ok) == 0) {
    stop("No candidate model could be fitted for ", response, " in ", sp_name, ".")
  }

  # --------------------------------------------------------------------------
  # Comparison table (useful even with a single candidate)
  # --------------------------------------------------------------------------

  comparison_table <- purrr::map_dfr(evaluations_ok, function(ev) {
    tibble::tibble(
      candidate      = ev$candidate_key,
      response_model = ev$response_model,
      AICc           = ev$aicc,
      p_dispersion   = ev$p_dispersion,
      p_uniformity   = ev$p_uniformity,
      p_outliers     = ev$p_outliers,
      n_fail         = ev$n_fail
    )
  })


  # --------------------------------------------------------------------------
  # Select the winning candidate
  # --------------------------------------------------------------------------
  # Rule: fewest failing structural tests (dispersion, uniformity); on a tie,
  # lowest AICc; on a further tie, prefer the raw scale (parsimony).

  if (length(evaluations_ok) == 1) {

    winner <- evaluations_ok[[1]]
    transformation_reason <- "No distinct candidate transformation: variable modelled on its single scale."

  } else {

    ranked <- comparison_table %>%
      dplyr::mutate(
        is_raw = candidate == "raw",
        rank_key = paste(n_fail, AICc)
      ) %>%
      dplyr::arrange(n_fail, AICc, dplyr::desc(is_raw))

    best_candidate_key <- ranked$candidate[1]
    winner <- evaluations_ok[[best_candidate_key]]

    row_raw <- comparison_table %>% dplyr::filter(candidate == "raw")
    row_log <- comparison_table %>% dplyr::filter(candidate == "log")

    if (nrow(row_raw) == 1 && nrow(row_log) == 1) {
      if (row_raw$n_fail != row_log$n_fail) {
        transformation_reason <- paste0(
          "Choice based on DHARMa tests: ", best_candidate_key,
          " has fewer significant tests (dispersion/uniformity) ",
          "(", ifelse(best_candidate_key == "raw", row_raw$n_fail, row_log$n_fail), " failure(s) vs ",
          ifelse(best_candidate_key == "raw", row_log$n_fail, row_raw$n_fail), ")."
        )
      } else if (abs(row_raw$AICc - row_log$AICc) > 2) {
        transformation_reason <- paste0(
          "DHARMa tests equivalent between scales; choice based on the lowest ",
          "AICc (", best_candidate_key, ")."
        )
      } else {
        transformation_reason <- paste0(
          "DHARMa tests and AICc equivalent between scales; raw scale kept ",
          "by parsimony."
        )
      }
    } else {
      transformation_reason <- paste0("Selected candidate: ", best_candidate_key, ".")
    }
  }

  response_model <- winner$response_model
  transformation_chosen <- winner$candidate_key
  preliminary_model <- winner$model
  dharma_res <- winner$dharma
  full_formula <- winner$formula

  p_dispersion <- winner$p_dispersion
  p_uniformity <- winner$p_uniformity
  p_outliers   <- winner$p_outliers

  singular_model <- lme4::isSingular(preliminary_model, tol = 1e-4)

  scaled_residuals <- dharma_res$scaledResiduals

  if (length(scaled_residuals) != nrow(df_common)) {
    stop(
      "The number of DHARMa residuals does not match the number of observations for ",
      response, " in ", sp_name, "."
    )
  }


  # --------------------------------------------------------------------------
  # Outlier removal decision — CONDITIONAL on the DHARMa tests
  # --------------------------------------------------------------------------

  lower_threshold <- alpha_outlier / 2
  upper_threshold <- 1 - alpha_outlier / 2

  problem_detected <- any(
    c(p_dispersion, p_uniformity, p_outliers) < 0.05,
    na.rm = TRUE
  )

  df_common <- df_common %>%
    dplyr::mutate(
      dharma_scaled_residual = scaled_residuals,
      dharma_outlier =
        problem_detected & (
          dharma_scaled_residual < lower_threshold |
            dharma_scaled_residual > upper_threshold
        )
    )

  outlier_rows <- df_common %>% dplyr::filter(dharma_outlier)

  df_clean <- df_common %>%
    dplyr::filter(!dharma_outlier) %>%
    droplevels()

  n_excluded <- nrow(outlier_rows)
  n_clean <- nrow(df_clean)

  outlier_removal_reason <- if (!problem_detected) {
    "No exclusion: the DHARMa tests (dispersion, uniformity, outliers) detect no significant problem (p >= 0.05) on the selected model."
  } else if (n_excluded == 0) {
    "One DHARMa test is significant, but no observation exceeds the extreme-residual threshold."
  } else {
    paste0(
      "Exclusion applied: at least one significant DHARMa test (p < 0.05) ",
      "on the selected model (dispersion p = ", signif(p_dispersion, 3),
      ", uniformity p = ", signif(p_uniformity, 3),
      ", outliers p = ", signif(p_outliers, 3), ")."
    )
  }


  # --------------------------------------------------------------------------
  # DHARMa test table (selected model, for export/report)
  # --------------------------------------------------------------------------

  tests_table <- tibble::tibble(
    test = c("Dispersion", "Outliers", "Uniformity"),
    statistic = c(
      extract_test_value(winner$tests$dispersion, "statistic"),
      extract_test_value(winner$tests$outliers, "statistic"),
      extract_test_value(winner$tests$uniformity, "statistic")
    ),
    p_value = c(p_dispersion, p_outliers, p_uniformity)
  )


  # --------------------------------------------------------------------------
  # Output folders and paths
  # --------------------------------------------------------------------------

  response_dir <- file.path(out_dir, sp_name, response)
  dir.create(response_dir, recursive = TRUE, showWarnings = FALSE)

  diagnostic_png <- file.path(response_dir, paste0(sp_name, "_", response, "_diagnostics.png"))
  outlier_csv    <- file.path(response_dir, paste0(sp_name, "_", response, "_outliers.csv"))
  clean_csv      <- file.path(response_dir, paste0(sp_name, "_", response, "_clean_data.csv"))
  tests_csv      <- file.path(response_dir, paste0(sp_name, "_", response, "_DHARMa_tests.csv"))
  comparison_csv <- file.path(response_dir, paste0(sp_name, "_", response, "_transformation_comparison.csv"))
  report_txt     <- file.path(response_dir, paste0(sp_name, "_", response, "_report.txt"))


  # --------------------------------------------------------------------------
  # Diagnostic figure (selected model)
  # --------------------------------------------------------------------------

  fitted_values <- stats::fitted(preliminary_model)
  raw_residuals <- stats::residuals(preliminary_model)

  grDevices::png(filename = diagnostic_png, width = 1800, height = 600, res = 150)
  graphics::par(mfrow = c(1, 3), mar = c(5, 4, 3, 1))

  graphics::plot(
    fitted_values, raw_residuals, pch = 16, cex = 0.7,
    xlab = "Fitted values", ylab = "Residuals",
    main = paste("Residuals vs fitted", sp_name, response_model, sep = "\n")
  )
  graphics::abline(h = 0, col = "grey60", lty = 2)
  if (length(unique(fitted_values)) > 1) {
    graphics::lines(stats::lowess(fitted_values, raw_residuals), col = "red", lwd = 2)
  }

  sqrt_abs_residuals <- sqrt(abs(raw_residuals))
  graphics::plot(
    fitted_values, sqrt_abs_residuals, pch = 16, cex = 0.7,
    xlab = "Fitted values", ylab = expression(sqrt("|Residuals|")),
    main = "Scale-location"
  )
  if (length(unique(fitted_values)) > 1) {
    graphics::lines(stats::lowess(fitted_values, sqrt_abs_residuals), col = "red", lwd = 2)
  }

  DHARMa::plotQQunif(dharma_res, main = "DHARMa QQ-uniform")

  grDevices::dev.off()


  # --------------------------------------------------------------------------
  # CSV exports
  # --------------------------------------------------------------------------

  outlier_export <- outlier_rows %>%
    dplyr::select(dplyr::any_of(unique(c(
      "sample_id", "base_id", "replica", "species", "site", "ont",
      response, response_model, "dharma_scaled_residual", "dharma_outlier"
    ))))

  clean_export <- df_clean %>%
    dplyr::select(dplyr::any_of(unique(c(
      "sample_id", "base_id", "replica", "species", "site", "ont",
      response, response_model, "dharma_scaled_residual"
    ))))

  readr::write_csv(outlier_export, outlier_csv)
  readr::write_csv(clean_export, clean_csv)
  readr::write_csv(tests_table, tests_csv)
  readr::write_csv(comparison_table, comparison_csv)


  # --------------------------------------------------------------------------
  # Text report
  # --------------------------------------------------------------------------

  capture.output(
    {
      cat("INTRASPECIFIC LMM DIAGNOSTICS\n\n")

      cat("Species:", sp_name, "\n")
      cat("Raw response:", response, "\n")
      cat("Model response (selected):", response_model, "\n")
      cat("Formula:", deparse(full_formula), "\n\n")

      cat("--- TRANSFORMATION ---\n")
      cat("Candidates evaluated:", paste(comparison_table$candidate, collapse = ", "), "\n")
      print(comparison_table)
      cat("Selected transformation:", transformation_chosen, "(", response_model, ")\n")
      cat("Reason:", transformation_reason, "\n\n")

      cat("Number of sites:", n_sites, "\n")
      cat("Number of individuals:", n_individuals, "\n")
      cat("Initial observations (common sample):", n_initial, "\n")
      cat("Singular preliminary model:", singular_model, "\n\n")

      cat("--- OUTLIERS ---\n")
      cat("Problem detected by the DHARMa tests:", problem_detected, "\n")
      cat("Exclusion decision reason:", outlier_removal_reason, "\n")
      cat("Excluded observations:", n_excluded, "\n")
      cat("Final observations:", n_clean, "\n")
      cat("Percentage excluded:", round(100 * n_excluded / n_initial, 3), "%\n")
      cat("DHARMa thresholds:", lower_threshold, "and", upper_threshold, "\n\n")

      cat("MODEL SUMMARY\n\n")
      print(summary(preliminary_model))

      cat("\nDHARMa TESTS (selected model)\n\n")
      print(tests_table)
    },
    file = report_txt
  )


  # --------------------------------------------------------------------------
  # Console messages
  # --------------------------------------------------------------------------

  if (verbose) {
    message("\nDiagnostic: ", sp_name, " / ", response)
    message("  Selected transformation: ", transformation_chosen, " (", response_model, ")")
    message("  ", transformation_reason)
    message("  Observations (common sample): ", n_initial)
    message("  Problem detected (DHARMa tests): ", problem_detected)
    message("  ", outlier_removal_reason)
    message("  Excluded observations: ", n_excluded)
    message("  Final observations: ", n_clean)
    message("  Singular model: ", singular_model)
    message("  Dispersion p = ", signif(p_dispersion, 4))
    message("  Outliers p = ", signif(p_outliers, 4))
    message("  Uniformity p = ", signif(p_uniformity, 4))
    message(strrep("-", 60))
  }


  # --------------------------------------------------------------------------
  # Returned object
  # --------------------------------------------------------------------------

  invisible(
    list(
      species = sp_name,
      response = response,
      response_model = response_model,

      transformation_chosen = transformation_chosen,
      transformation_reason = transformation_reason,
      comparison_table = comparison_table,

      outliers_removed = problem_detected && n_excluded > 0,
      outlier_removal_reason = outlier_removal_reason,

      formula = full_formula,
      preliminary_model = preliminary_model,
      singular_model = singular_model,

      dharma = dharma_res,
      tests = tests_table,

      df_initial = df_common,
      df_clean = df_clean,
      excluded = outlier_export,

      n_initial = n_initial,
      n_excluded = n_excluded,
      n_clean = n_clean,

      diagnostic_png = diagnostic_png,
      outlier_csv = outlier_csv,
      clean_csv = clean_csv,
      tests_csv = tests_csv,
      comparison_csv = comparison_csv,
      report_txt = report_txt
    )
  )
}
