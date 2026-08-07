# ============================================================================
# diagnostic_interspecific.R
# ----------------------------------------------------------------------------
# ROLE   : Per-trait interspecific LMM diagnostics.
#          Library sourced by main_interspecific.R (PART 1).
# PROVIDES
#   diagnostic_inter(df_all, response, out_dir, verbose)
#     Fits `response ~ species + (1|base_id)` for one trait, runs DHARMa
#     dispersion/outlier tests, writes a 3-panel diagnostic PNG (residuals vs
#     fitted, scale-location, QQ-uniform), a DHARMa test CSV and a text report,
#     and returns the fitted model together with the output paths.
# REQUIRES : tidyverse, lme4, DHARMa. Writes to the global `diag_out_dir`.
# ============================================================================

library(tidyverse)
library(lme4)
library(DHARMa)
library(influence.ME)
library(janitor)
library(readxl)

# ----------------------------------------------------------------------
# 2 : Interspecific LMM diagnostic function
# ----------------------------------------------------------------------

diagnostic_inter <- function(df_all, response, out_dir = diag_out_dir, verbose = FALSE) {

  stopifnot(response %in% names(df_all))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # 1) Filtering
  data_local <- df_all %>%
    filter(!is.na(.data[[response]]), is.finite(.data[[response]])) %>%
    droplevels()

  # 2) Minimal checks
  if (!("species" %in% names(data_local) && "base_id" %in% names(data_local))) {
    stop("Required columns missing: species / base_id")
  }
  if (nrow(data_local) < 10 || nlevels(data_local$species) < 2) {
    stop(sprintf("'%s': not enough data or < 2 species levels", response))
  }

  # 3) Model
  fm <- as.formula(paste(response, "~ species + (1|base_id)"))
  m1 <- lmer(fm, data = data_local,
             control = lmerControl(optCtrl = list(maxfun = 2e5)))

  # 4) DHARMa
  set.seed(123)
  res_dh <- simulateResiduals(m1, n = 1000, refit = FALSE)
  t_disp <- DHARMa::testDispersion(res_dh)
  t_out  <- DHARMa::testOutliers(res_dh)

  # 5) Residuals
  f_all <- fitted(m1)
  r_all <- residuals(m1)
  keep_fr <- is.finite(f_all) & is.finite(r_all)
  f <- f_all[keep_fr]
  r <- r_all[keep_fr]

  # 6) Output paths
  stamp  <- format(Sys.time(), "%Y%m%d-%H%M%S")
  subdir <- file.path(out_dir, response)
  dir.create(subdir, TRUE, FALSE)

  fig_comb   <- file.path(subdir, paste0(response, "_DIAG_", stamp, ".png"))
  tests_csv  <- file.path(subdir, paste0(response, "_DHARMa_tests_", stamp, ".csv"))
  report_txt <- file.path(subdir, paste0(response, "_report_", stamp, ".txt"))

  # 7) Save DHARMa tests
  write_csv(tibble(
    test      = c("Dispersion", "Outliers"),
    statistic = c(as.numeric(t_disp$statistic %||% NA),
                  as.numeric(t_out$statistic %||% NA)),
    p_value   = c(as.numeric(t_disp$p.value %||% NA),
                  as.numeric(t_out$p.value %||% NA)),
    method    = c(as.character(t_disp$method %||% NA),
                  as.character(t_out$method %||% NA))
  ), tests_csv)

  # 8) Combined plot (3 panels)
  png(fig_comb, width = 1800, height = 600, res = 150)
  op <- par(no.readonly = TRUE)
  on.exit({ par(op); if (dev.cur() > 1) dev.off() }, add = TRUE)
  par(mfrow = c(1,3), mar = c(5,4,3,1))

  # A) Residuals vs Fitted
  if (length(f) >= 3) {
    plot(f, r, pch = 16, cex = 0.7,
         main = paste("Residuals vs Fitted\nVariable:", response),
         xlab = "Fitted", ylab = "Residuals")
    lines(lowess(f, r), col = "red", lwd = 2)
    abline(h = 0, col = "grey60", lty = 2)
  } else { plot.new(); title("Residuals vs Fitted\n(Insufficient)") }

  # B) Scale-location
  sr <- sqrt(abs(r))
  if (length(sr) >= 3) {
    plot(f, sr, pch = 16, cex = 0.7,
         main = paste("Scale-Location\nVariable:", response),
         xlab = "Fitted", ylab = "sqrt(|Residuals|)")
    lines(lowess(f, sr), col = "red", lwd = 2)
  } else { plot.new(); title("Scale-Location\n(Insufficient)") }

  # C) DHARMa QQ-uniform
  tryCatch(
    DHARMa::plotQQunif(res_dh,
                       main = paste("DHARMa QQ-uniform\nVariable:", response)),
    error = function(e) { plot.new(); title("QQ-uniform unavailable") }
  )
  # device closed by the guarded on.exit() above (avoids a double dev.off())

  # 9) Text report
  capture.output({
    cat("### LMER DIAGNOSTIC (INTERSPECIFIC) ###\n")
    cat("Variable:", response, "\n")
    cat("Date:", stamp, "\n\n")
    print(summary(m1))
    cat("\n--- DHARMa tests ---\n")
    print(t_disp); print(t_out)
    cat("\nFiles:\n -", fig_comb, "\n -", tests_csv, "\n")
  }, file = report_txt)

  # 10) Console output (if verbose)
  if (verbose) {
    t_uni <- tryCatch(DHARMa::testUniformity(res_dh), error = function(e) NULL)
    message("\nVariable: ", response)
    if (!is.null(t_uni)) message("  -> Uniformity: ", round(t_uni$p.value, 4))
    message("  -> Dispersion: ", round(t_disp$p.value, 4))
    message("  -> Outliers:   ", round(t_out$p.value, 4))
    message("-------------------------------------------")
  }

  invisible(list(
    response   = response,
    model      = m1,
    fig_comb   = fig_comb,
    dharma_csv = tests_csv,
    report_txt = report_txt
  ))
}
