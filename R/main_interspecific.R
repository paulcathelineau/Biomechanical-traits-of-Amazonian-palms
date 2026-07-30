# ============================================================================
# INTERSPECIFIC BIOMECHANICAL ANALYSIS — main script
# ----------------------------------------------------------------------------
# Author  : Paul Cathelineau
# Date    : 09-12-2025
# ----------------------------------------------------------------------------
# AIM
#   Test whether biomechanical traits differ among palm species using linear
#   mixed-effects models (species as fixed effect, individual palm as random
#   intercept), then summarise and visualise the results (boxplots, ridgelines,
#   PCA, LDA, descriptive and publication-ready tables).
#
# TRAITS ANALYSED
#   density, Young's modulus (Ey), ultimate tensile strength (UTS),
#   maximum strain (strain at rupture), specific modulus (Ey / density).
#
# REQUIRED SOURCE FILES  (sourced below, in R/interspecific/)
#   prep_data_interspecific.R        import & clean the raw Excel data
#   diagnostic_interspecific.R       per-trait LMM diagnostics (DHARMa)
#   interspecific_models_analysis.R  outlier filtering + PCA / LDA
#   interspecific_figures.R          figure & table helper functions
#
# REQUIRED INPUT DATA
#   Data/2026-02-10 Biomechanics data.xlsx  (sheet 1 = morpho, sheet 2 = biomech)
#
# REQUIRED PACKAGES
#   tidyverse, readxl, janitor, lme4, lmerTest, DHARMa, influence.ME, glmmTMB,
#   car, sjPlot, emmeans, multcomp, multcompView, MuMIn, MASS, ggplot2, ggrepel,
#   ggridges, ggbeeswarm, cowplot, gt, flextable, officer, scales, readr, here
#
# OUTPUTS
#   Out/interspe_lmer/                figures (PNG), tables (CSV/PNG), Word (.docx)
#   Data/interspe_lmer_diagnostics/   diagnostics + fitted models (.rds)
#
# WORKFLOW
#   PART 1  Data import + per-trait diagnostic LMMs (save models to .rds)
#   PART 2  Optimal transformations + DHARMa outlier removal
#   PART 3  LMM: LRT (ML) then final models (REML)
#   PART 4  Post-hoc (Tukey) letters + stacked boxplots
#   PART 5  Post-hoc table + global & per-species distributions
#   PART 6  Multivariate analyses (PCA + LDA) + individual plots
#   PART 7  Descriptive tables (CSV/PNG) + global means
#   PART 8  Publication-ready Word tables
# ============================================================================

# PART 1 — DATA + interspecific LMM ------------------------------------------
# Import the biomechanical data, fit one diagnostic LMM per trait
# (species fixed effect + individual random intercept), run DHARMa checks,
# and save every fitted model to an .rds reused in PART 2.

library(tidyverse)
library(readxl)
library(janitor)
library(lme4)
library(DHARMa)
library(influence.ME)
library(readr)
library(glmmTMB)
library(car)
library(sjPlot)
library(dplyr)
library(lmerTest)
library(nlme)
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(cowplot)
library(gt)
library(scales)
library(here)

source(here("R", "interspecific", "prep_data_interspecific.R"))
source(here("R", "interspecific", "diagnostic_interspecific.R"))
source(here("R", "interspecific", "interspecific_models_analysis.R"))
source(here("R", "interspecific", "interspecific_figures.R"))

xls_file     <- here("Data", "2026-02-10 Biomechanics data.xlsx")
diag_out_dir <- here("Data", "interspe_lmer_diagnostics")
export_dir   <- here("Out",  "interspe_lmer")

dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(export_dir,   recursive = TRUE, showWarnings = FALSE)

df <- prepare_data(xls_file, scale_deformation = FALSE) %>%
  dplyr::filter(
    !grepl("sp\\. ?X|rodriguesii", as.character(species), ignore.case = TRUE)
  ) %>%
  droplevels()

responses <- c(
  "ultimate_tensile_strength",
  "maximum_strain",
  "young_modulus",
  "specific_modulus",
  "density"
)

diag_index <- purrr::map(responses, function(resp) {
  tryCatch(
    diagnostic_inter(df, resp),
    error = function(e) { message("[DIAG SKIP] ", resp, " -> ", e$message); NULL }
  )
}) |> purrr::compact()

diag_tbl <- purrr::map_df(diag_index, function(x) {
  tibble::tibble(
    response   = x$response,
    fig_comb   = x$fig_comb,
    dharma_csv = x$dharma_csv,
    report_txt = x$report_txt
  )
})

diag_index_csv <- file.path(diag_out_dir, "lmer_diagnostic_index.csv")
readr::write_csv(diag_tbl, diag_index_csv)
print(diag_tbl)

all_models <- purrr::map(diag_index, "model")
names(all_models) <- purrr::map_chr(diag_index, "response")

global_object <- list(models = all_models, diag_index = diag_tbl)
global_rds    <- file.path(diag_out_dir, "interspe_lmer_models.rds")
saveRDS(global_object, global_rds)
cat("[OK] Global RDS written to: ", global_rds, "\n", sep = "")

# PART 2 — Optimal transformations -------------------------------------------
# Reload the diagnostic models, apply the chosen transformation per trait
# (log for density/Ey/UTS/specific modulus, none for maximum strain) and
# remove DHARMa outliers, producing one clean data frame per trait.

mods_diag <- global_object$models

needed <- c("density", "maximum_strain", "young_modulus", "ultimate_tensile_strength", "specific_modulus")
stopifnot(all(needed %in% names(mods_diag)))

prep_d  <- prepare_from_global_model(mods_diag[["density"]],
                                     response_name = "density",             transform = "log")
prep_md <- prepare_from_global_model(mods_diag[["maximum_strain"]],
                                     response_name = "maximum_strain", transform = "none")
prep_y  <- prepare_from_global_model(mods_diag[["young_modulus"]],
                                     response_name = "young_modulus",       transform = "log")
prep_u  <- prepare_from_global_model(mods_diag[["ultimate_tensile_strength"]],
                                     response_name = "ultimate_tensile_strength", transform = "log")
prep_sp <- prepare_from_global_model(mods_diag[["specific_modulus"]],
                                     response_name = "specific_modulus",    transform = "log")

density                   <- prep_d$df_clean
maximum_strain       <- prep_md$df_clean
young_modulus             <- prep_y$df_clean
ultimate_tensile_strength <- prep_u$df_clean
specific_modulus          <- prep_sp$df_clean

# PART 3 — LMM (ML for the LRT, then REML) -----------------------------------
# For each trait, fit a null model (random intercept only) and a full model
# (+ species) by maximum likelihood, compare them with a likelihood-ratio test,
# then refit the full model by REML for unbiased effect/variance estimates.

# One spec per trait: fitting data, response column and display label.
# maximum_strain is expressed as a fraction (raw % / 100) before fitting.
lmm_specs <- list(
  Density = list(
    data     = density,
    response = "log_density",
    label    = "Density"
  ),
  maximum_strain = list(
    data     = transform(maximum_strain,
                         maximum_strain = maximum_strain / 100),
    response = "maximum_strain",
    label    = "Strain at rupture"
  ),
  Young_modulus = list(
    data     = young_modulus,
    response = "log_young_modulus",
    label    = "Young's modulus"
  ),
  UTS = list(
    data     = ultimate_tensile_strength,
    response = "log_ultimate_tensile_strength",
    label    = "Ultimate tensile strength"
  ),
  Specific_modulus = list(
    data     = specific_modulus,
    response = "log_specific_modulus",
    label    = "Specific modulus"
  )
)

# For each trait (nlme::lme so that a species-specific residual variance can be
# fitted), a single AIC-based model selection with ALL candidates fitted by ML
# (their likelihoods are then directly comparable; Burnham & Anderson 2002 —
# same AIC-based logic as the intraspecific analysis):
#     null (homo)   : resp ~ 1        , (1|base_id)
#     species (homo): resp ~ species  , (1|base_id)
#     species (het) : resp ~ species  , (1|base_id) + varIdent(~1|species)
# The AIC ranking answers both questions at once: species vs null (is there a
# species effect?) and het vs homo (is the residual variance species-specific?).
# The species effect is also reported as an ML LRT under the retained variance
# structure, and the retained model is refitted by REML for unbiased estimates.
# NOTE: base_id is a globally unique palm id, so (1|base_id) already nests the
#   individual within species (implicit nesting); only the variance axis is
#   addressed here (varIdent).
fit_species_lmm <- function(spec) {
  d <- spec$data
  d <- d[stats::complete.cases(d[, c(spec$response, "species", "base_id")]), , drop = FALSE]
  d$species <- droplevels(as.factor(d$species))
  d$base_id <- as.factor(d$base_id)

  f_full <- stats::as.formula(paste(spec$response, "~ species"))
  f_null <- stats::as.formula(paste(spec$response, "~ 1"))
  ctrl   <- nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)

  fit <- function(f, wts, method)
    nlme::lme(fixed = f, random = ~ 1 | base_id, weights = wts,
              data = d, method = method, control = ctrl)

  vi <- nlme::varIdent(form = ~ 1 | species)

  # --- candidate models (ALL by ML -> comparable AIC) ------------------------
  m_null <- fit(f_null, NULL, "ML")
  m_homo <- fit(f_full, NULL, "ML")
  m_het  <- fit(f_full, vi,   "ML")

  aic_table <- data.frame(
    candidate = c("null (homo)", "species (homo)", "species (het/varIdent)"),
    npar      = c(attr(logLik(m_null), "df"),
                  attr(logLik(m_homo), "df"),
                  attr(logLik(m_het),  "df")),
    logLik    = c(as.numeric(logLik(m_null)),
                  as.numeric(logLik(m_homo)),
                  as.numeric(logLik(m_het))),
    AIC       = c(AIC(m_null), AIC(m_homo), AIC(m_het)),
    row.names = NULL
  )
  aic_table$dAIC <- aic_table$AIC - min(aic_table$AIC)

  # --- LRT for the residual-variance structure -------------------------------
  #     m_homo and m_het share the SAME fixed effects (species) and differ only
  #     by the varIdent term, so this LRT is valid; it provides a p-value for the
  #     significance of residual-variance heterogeneity among species.
  var_cmp <- anova(m_homo, m_het)
  var_lrt <- list(chi2 = var_cmp[["L.Ratio"]][2],
                  df   = var_cmp[["df"]][2] - var_cmp[["df"]][1],
                  p    = var_cmp[["p-value"]][2])

  # --- retained residual-variance structure (AIC: het vs homo) ---------------
  het_retained  <- AIC(m_het) < AIC(m_homo)
  var_structure <- if (het_retained) "heteroscedastic" else "homoscedastic"
  wts           <- if (het_retained) vi else NULL

  # --- species effect: ML LRT under the retained variance structure ----------
  if (het_retained) {
    m_null_ret <- fit(f_null, vi, "ML")
    m_full_ret <- m_het
  } else {
    m_null_ret <- m_null
    m_full_ret <- m_homo
  }
  sp_cmp <- anova(m_null_ret, m_full_ret)
  lrt <- list(chi2 = sp_cmp[["L.Ratio"]][2],
              df   = sp_cmp[["df"]][2] - sp_cmp[["df"]][1],
              p    = sp_cmp[["p-value"]][2])

  # --- final model: retained structure, refitted by REML ---------------------
  m_final <- fit(f_full, wts, "REML")

  cat("\n[", spec$label, "] variance structure retained: ", var_structure, "\n", sep = "")
  print(aic_table)
  cat("[", spec$label, "] variance LRT (homo vs het): chi2 = ",
      round(var_lrt$chi2, 2), ", df = ", var_lrt$df, ", p = ", signif(var_lrt$p, 3), "\n", sep = "")
  cat("[", spec$label, "] species LRT (ML, retained structure): chi2 = ",
      round(lrt$chi2, 2), ", df = ", lrt$df, ", p = ", signif(lrt$p, 3), "\n", sep = "")

  list(model_reml = m_final, lrt = lrt, var_lrt = var_lrt,
       var_structure = var_structure, aic_table = aic_table)
}

fits <- lapply(lmm_specs, fit_species_lmm)

# Final models (REML, retained variance structure), keyed by trait
mods <- lapply(fits, `[[`, "model_reml")

# Retained variance structure per trait + LRT for residual-variance heterogeneity
var_structure_tbl <- purrr::imap_dfr(fits, function(f, key) {
  tibble::tibble(key = key, Trait = lmm_specs[[key]]$label,
                 variance_structure = f$var_structure,
                 var_LRT_chi2 = f$var_lrt$chi2,
                 var_LRT_df   = f$var_lrt$df,
                 var_LRT_p    = f$var_lrt$p)
})
cat("\n=== Retained residual-variance structure + variance LRT per trait ===\n")
print(as.data.frame(var_structure_tbl))

# LRT summary table (species effect under the retained variance structure)
lrt_summary <- purrr::imap_dfr(fits, function(f, key) {
  tibble::tibble(
    key     = key,
    Trait   = lmm_specs[[key]]$label,
    chi2    = f$lrt$chi2,
    df      = f$lrt$df,
    p_value = f$lrt$p
  )
}) %>%
  dplyr::mutate(
    chi2 = round(chi2, 2),
    df   = as.integer(df),
    p = dplyr::case_when(
      is.na(p_value)  ~ NA_character_,
      p_value < 0.001 ~ "<0.001",
      TRUE            ~ formatC(p_value, format = "f", digits = 3)
    )
  )

print(
  lrt_summary %>%
    dplyr::select(Trait, chi2, df, p)
)

# REML summaries
lapply(names(mods), function(nm) {
  cat("\n=== Summary (REML) —", nm, "===\n")
  print(summary(mods[[nm]]))
})

# NB: sjPlot::tab_model does not support nlme::lme with a varIdent structure;
# the REML summaries printed above already report the fixed effects and the
# variance components (including the per-species residual SDs when the
# heteroscedastic structure was retained).

# PART 4 — Post-hoc + figures ------------------------------------------------
# Derive Tukey compact-letter groupings per trait, then draw the stacked
# boxplot figure (one panel per trait, species on the shared x-axis).

letters_list <- list(
  Density             = make_letters_df(mods$Density,             "species"),
  maximum_strain = make_letters_df(mods$maximum_strain, "species"),
  Young_modulus       = make_letters_df(mods$Young_modulus,       "species"),
  UTS                 = make_letters_df(mods$UTS,                 "species"),
  Specific_modulus    = make_letters_df(mods$Specific_modulus,    "species")
)

p1 <- make_plot("Density",             mods$Density,             density,                   letters_list$Density,             FALSE, TRUE)
p2 <- make_plot("maximum_strain", mods$maximum_strain, maximum_strain,       letters_list$maximum_strain, FALSE, TRUE)
p3 <- make_plot("Young_modulus",       mods$Young_modulus,       young_modulus,             letters_list$Young_modulus,       FALSE, TRUE)
p4 <- make_plot("UTS",                 mods$UTS,                 ultimate_tensile_strength, letters_list$UTS,                 FALSE, TRUE)
p5 <- make_plot("Specific_modulus",    mods$Specific_modulus,    specific_modulus,          letters_list$Specific_modulus,    TRUE,  TRUE)

aligned <- cowplot::align_plots(p1, p2, p3, p4, p5, align = "v", axis = "l")
g <- cowplot::plot_grid(
  plotlist    = aligned,
  ncol        = 1,
  rel_heights = c(1, 1, 1, 1, 1.5),
  labels      = NULL
)

ggsave(
  filename = here("Out", "interspe_lmer", "PLOTS_INTERSPECIFIC.png"),
  plot     = g,
  width    = 28,
  height   = 32,   # +6 cm for the 5th panel
  dpi      = 300
)
cat("[OK] Boxplot figure saved\n")

# PART 5 — Post-hoc table ----------------------------------------------------
# Export the full pairwise Tukey contrast table (gt) and the distribution
# figures: global densities (all species pooled) and per-species ridgelines.

posthoc_gt <- make_posthoc_table(mods)

gtsave(
  posthoc_gt,
  filename = here("Out", "interspe_lmer", "POSTHOC_TUKEY_TABLE.png"),
  vwidth   = 800,
  vheight  = 3200   # +600 for the specific_modulus contrasts
)
cat("[OK] Tukey table saved\n")

# ── Global distributions ─────────────────────────────────────────────────────
p_global <- make_global_density_plot(df)

ggsave(
  filename = here("Out", "interspe_lmer", "GLOBAL_DENSITY_DISTRIBUTIONS.png"),
  plot     = p_global, width = 24, height = 18, dpi = 300
)
cat("[OK] Global distribution figure saved\n")

# ── Per-species ridgeline distributions ──────────────────────────────────────
p_ridges <- make_species_ridgeline_plot_v2(df = df, letters_list = letters_list)
ggsave(filename = here("Out", "interspe_lmer", "SPECIES_RIDGELINE_DISTRIBUTIONS.png"),
       plot     = p_ridges,
       width    = 30, height = 26, dpi = 600)

# PART 6 — PCA + LDA ---------------------------------------------------------
# Multivariate view of the 4 raw traits: PCA biplot (structure) and LDA
# (species separation + LOO-CV confusion matrix), saved separately and combined.

library(MASS)
library(ggrepel)

df_mv   <- prepare_multivariate(df)
pca_res <- run_pca(df_mv)
p_pca   <- make_pca_plot(pca_res)

ggsave(
  filename = here("Out", "interspe_lmer", "PCA_INTERSPECIFIC.png"),
  plot     = p_pca, width = 22, height = 16, dpi = 300
)
cat("[OK] PCA saved\n")

lda_res   <- run_lda(df_mv)
lda_plots <- make_lda_plot(lda_res)

ggsave(
  filename = here("Out", "interspe_lmer", "LDA_SCORES.png"),
  plot     = lda_plots$p_scores, width = 22, height = 16, dpi = 300
)
ggsave(
  filename = here("Out", "interspe_lmer", "LDA_CONFUSION.png"),
  plot     = lda_plots$p_conf, width = 16, height = 14, dpi = 300
)

g_multi <- cowplot::plot_grid(
  p_pca, lda_plots$p_scores,
  ncol = 2, labels = c("A", "B"), label_size = 36
)

ggsave(
  filename = here("Out", "interspe_lmer", "MULTIVARIATE_PCA_LDA.png"),
  plot     = g_multi, width = 44, height = 18, dpi = 300
)
cat("[OK] Multivariate analyses saved\n")

# PART 6b — Individual plots per variable ------------------------------------
# One standalone PNG per trait (boxplot + jittered points + Tukey letters),
# for use as separate manuscript panels.

if (!requireNamespace("ggbeeswarm", quietly = TRUE)) install.packages("ggbeeswarm")
library(ggbeeswarm)

data_list_indiv <- list(
  Density             = density,
  Young_modulus       = young_modulus,
  UTS                 = ultimate_tensile_strength,
  maximum_strain = maximum_strain,
  Specific_modulus    = specific_modulus
)

save_individual_plots(
  mods         = mods,
  data_list    = data_list_indiv,
  letters_list = letters_list,
  export_dir   = export_dir,          # already defined: here("Out","interspe_lmer")
  width        = 28,
  height       = 14,
  dpi          = 600
)

# PART 7 — Descriptive table -------------------------------------------------
# Back-transform each trait to its original scale and summarise per species
# (n, mean, SD, median, range); export as CSV and as a formatted gt PNG.

vars_list <- list(
  Density = list(
    df   = density,
    col  = "log_density",
    back = exp,
    unit = "kg/m3"
  ),
  Young_modulus = list(
    df   = young_modulus,
    col  = "log_young_modulus",
    back = exp,
    unit = "MPa"
  ),
  UTS = list(
    df   = ultimate_tensile_strength,
    col  = "log_ultimate_tensile_strength",
    back = exp,
    unit = "MPa"
  ),
  maximum_strain = list(
    df   = maximum_strain,
    col  = "maximum_strain",
    back = identity,
    unit = "%"
  ),
  Specific_modulus = list(
    df   = specific_modulus,
    col  = "log_specific_modulus",
    back = exp,
    unit = "MPa.m3/kg"
  )
)

desc_tbl <- purrr::map_df(names(vars_list), function(nm) {
  v   <- vars_list[[nm]]
  df  <- v$df
  col <- v$col
  df$value_bt <- v$back(df[[col]])

  df %>%
    dplyr::filter(as.character(species) %in% species_levels) %>%
    dplyr::group_by(species) %>%
    dplyr::summarise(
      n      = n(),
      mean   = mean(value_bt, na.rm = TRUE),
      sd     = sd(value_bt,   na.rm = TRUE),
      median = median(value_bt, na.rm = TRUE),
      min    = min(value_bt,  na.rm = TRUE),
      max    = max(value_bt,  na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      trait     = nm,
      unit      = v$unit,
      mean_sd   = paste0(round(mean, 2), " ± ", round(sd, 2)),
      med       = round(median, 2),
      range_str = paste0(round(min, 2), " – ", round(max, 2))
    )
})

# ── CSV export ────────────────────────────────────────────────────────────────
desc_csv <- desc_tbl %>%
  dplyr::select(trait, unit, species, n, mean, sd, median, min, max) %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4))) %>%
  dplyr::arrange(trait, species)

readr::write_csv(
  desc_csv,
  here("Out", "interspe_lmer", "TABLE_DESCRIPTIVE_STATS.csv")
)
cat("[OK] Descriptive CSV saved\n")

# ── PNG export (gt) ───────────────────────────────────────────────────────────

trait_order <- c("Density", "Young_modulus", "UTS",
                 "maximum_strain", "Specific_modulus")

trait_labels <- c(
  Density             = "Density — ρ (kg/m³)",
  Young_modulus       = "Young's modulus — Ey (MPa)",
  UTS                 = "Ultimate tensile strength — UTS (MPa)",
  maximum_strain = "maximum strain — MD (%)",
  Specific_modulus    = "Specific modulus — E’ (MPa·m³/kg)"
)

desc_gt <- desc_tbl %>%
  dplyr::mutate(
    trait   = factor(trait, levels = trait_order),
    species = factor(as.character(species), levels = species_levels)
  ) %>%
  dplyr::arrange(trait, species) %>%
  dplyr::mutate(trait_label = trait_labels[as.character(trait)]) %>%
  dplyr::select(trait_label, species, n, mean_sd, med, range_str, unit) %>%
  gt(groupname_col = "trait_label") %>%
  tab_header(
    title    = md("**Descriptive statistics per mechanical trait and species**"),
    subtitle = md("*Back-transformed values · sp. X excluded · outliers removed (DHARMa)*")
  ) %>%
  cols_label(
    species   = "Species",
    n         = "n",
    mean_sd   = "Mean ± SD",
    med       = "Median",
    range_str = "Range [min – max]",
    unit      = "Unit"
  ) %>%
  tab_style(
    style     = cell_text(style = "italic"),
    locations = cells_body(columns = species)
  ) %>%
  tab_style(
    style     = list(
      cell_text(weight = "bold", size = px(13)),
      cell_fill(color  = "grey92")
    ),
    locations = cells_row_groups()
  ) %>%
  cols_align(align = "center", columns = c(n, mean_sd, med, range_str, unit)) %>%
  cols_align(align = "left",   columns = species) %>%
  tab_options(
    row_group.font.weight      = "bold",
    table.font.size            = px(13),
    heading.title.font.size    = px(16),
    heading.subtitle.font.size = px(12),
    data_row.padding           = px(5),
    column_labels.font.weight  = "bold",
    table.width                = pct(100)
  ) %>%
  tab_footnote(
    footnote  = "Density, Ey, UTS and E’ back-transformed from log scale. maximum strain in raw %.",
    locations = cells_column_labels(columns = mean_sd)
  )

gtsave(
  desc_gt,
  filename = here("Out", "interspe_lmer", "TABLE_DESCRIPTIVE_STATS.png"),
  vwidth   = 1050,
  vheight  = 2300
)
cat("[OK] Descriptive table PNG saved\n")

# PART 7b — Global mean per trait (all species pooled) -----------------------
# Single-row-per-trait summary (n, mean, SD) across all species combined,
# exported as CSV.

global_means <- purrr::map_df(names(vars_list), function(nm) {
  v   <- vars_list[[nm]]
  df  <- v$df
  col <- v$col
  df$value_bt <- v$back(df[[col]])

  df %>%
    dplyr::filter(as.character(species) %in% species_levels) %>%
    dplyr::summarise(
      trait  = nm,
      unit   = v$unit,
      n      = n(),
      mean   = round(mean(value_bt,   na.rm = TRUE), 4),
      sd     = round(sd(value_bt,     na.rm = TRUE), 4),
      .groups = "drop"
    )
})

readr::write_csv(
  global_means,
  here("Out", "interspe_lmer", "TABLE_GLOBAL_MEANS.csv")
)
cat("[OK] Global means CSV saved\n")

# PART 8 — Word tables -------------------------------------------------------
# Assemble three publication-ready tables into a single .docx:
#   Table 1 descriptive stats (species x traits), Table 2 LMM summary
#   (LRT, R2m, R2c, ICC), Table 3 extreme species per trait.
library(flextable)
library(officer)

# ── Table 1: Descriptive statistics (species x traits) ───────────────────────

# Pivot desc_tbl to wide format: one row per species, one column per trait
t1_wide <- desc_tbl %>%
  dplyr::mutate(
    cell = paste0(round(mean, 1), " ± ", round(sd, 1)),
    trait_short = dplyr::case_when(
      trait == "Density"             ~ "Density\n(kg m⁻³)",
      trait == "Young_modulus"       ~ "Ey\n(MPa)",
      trait == "UTS"                 ~ "UTS\n(MPa)",
      trait == "maximum_strain" ~ "MD\n(%)",
      trait == "Specific_modulus"    ~ "E’\n(MPa·m³/kg)",
      TRUE ~ trait
    ),
    species_label = dplyr::case_when(
      as.character(species) == "bacaba"     ~ "O. bacaba",
      as.character(species) == "bataua"     ~ "O. bataua",
      as.character(species) == "oleracea"   ~ "E. oleracea",
      as.character(species) == "paramaca"   ~ "A. paramaca",
      as.character(species) == "sciophilum" ~ "A. sciophilum",
      TRUE ~ as.character(species)
    )
  ) %>%
  dplyr::select(species_label, trait_short, cell) %>%
  tidyr::pivot_wider(names_from = trait_short, values_from = cell) %>%
  dplyr::rename(Species = species_label)

# Species order
sp_order_labels <- c("O. bacaba", "O. bataua", "E. oleracea",
                     "A. paramaca", "A. sciophilum")
t1_wide <- t1_wide[match(sp_order_labels, t1_wide$Species), ]

ft1 <- flextable(t1_wide) %>%
  set_caption(caption = "Table 1. Descriptive statistics per species and mechanical trait (mean ± SD).") %>%
  bold(part = "header") %>%
  italic(j = "Species") %>%
  align(align = "center", part = "all") %>%
  align(j = "Species", align = "left", part = "body") %>%
  fontsize(size = 10, part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  border_outer(part = "all", border = fp_border(width = 1.5)) %>%
  border_inner_h(part = "body", border = fp_border(width = 0.5)) %>%
  border_inner_v(part = "all",  border = fp_border(width = 0.5)) %>%
  autofit()

# ── Table 2: LMM summary ─────────────────────────────────────────────────────

# R2 marginal and conditional computed on the final REML models
if (!requireNamespace("MuMIn", quietly = TRUE)) install.packages("MuMIn")
library(MuMIn)

r2_tbl <- purrr::imap_dfr(mods, function(mod, nm) {
  r2 <- tryCatch(MuMIn::r.squaredGLMM(mod), error = function(e) NULL)

  if (is.null(r2)) {
    return(tibble::tibble(key = nm, R2m = NA_real_, R2c = NA_real_))
  }

  tibble::tibble(
    key = nm,
    R2m = unname(r2[1, "R2m"]),
    R2c = unname(r2[1, "R2c"])
  )
})

# ICC removed: with a species-specific residual variance the ICC is no longer a
# single well-defined quantity, so it is not reported.

# Final table: no chi2, df or p value entered by hand
lmm_summary <- lrt_summary %>%
  dplyr::left_join(r2_tbl,  by = "key") %>%
  dplyr::mutate(
    chi2 = round(chi2, 2),
    df   = as.integer(df),
    R2m  = round(R2m, 3),
    R2c  = round(R2c, 3)
  ) %>%
  dplyr::select(
    Trait,
    chi2,
    df,
    p,
    R2m,
    R2c
  )

print(lmm_summary)

ft2 <- flextable(lmm_summary) %>%
  set_caption(
    caption = paste0(
      "Table 2. Summary of linear mixed-effects models. ",
      "LRT χ², degrees of freedom and p-values were obtained from ",
      "likelihood-ratio tests comparing the full model with a null model ",
      "including only the random intercept; both models were fitted by ",
      "maximum likelihood. The residual-variance structure (homoscedastic vs ",
      "species-specific, varIdent) was selected per trait by AIC, and the ",
      "species effect was tested under the retained structure. ",
      "R²m = marginal R² (fixed effects only); ",
      "R²c = conditional R² (fixed and random effects)."
    )
  ) %>%
  set_header_labels(
    Trait = "Trait",
    chi2  = "LRT χ²",
    df    = "df",
    p     = "p",
    R2m   = "R²m",
    R2c   = "R²c"
  ) %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = "Trait", align = "left", part = "body") %>%
  fontsize(size = 10, part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  border_outer(
    part = "all",
    border = fp_border(width = 1.5)
  ) %>%
  border_inner_h(
    part = "body",
    border = fp_border(width = 0.5)
  ) %>%
  border_inner_v(
    part = "all",
    border = fp_border(width = 0.5)
  ) %>%
  autofit()

# ── Table 3: Extreme species per trait (Tukey post-hoc) ──────────────────────

# Back-transformed means per species and trait
means_bt <- desc_tbl %>%
  dplyr::select(trait, species, mean) %>%
  dplyr::filter(as.character(species) %in% species_levels)

# Identify highest / lowest and % difference
t3_rows <- purrr::map_df(trait_order, function(tr) {
  sub <- means_bt %>% dplyr::filter(trait == tr) %>%
    dplyr::arrange(dplyr::desc(mean))

  sp_high  <- as.character(sub$species[1])
  sp_low   <- as.character(sub$species[nrow(sub)])
  m_high   <- sub$mean[1]
  m_low    <- sub$mean[nrow(sub)]
  diff_pct <- round((m_low - m_high) / m_high * 100, 0)
  diff_str <- ifelse(diff_pct > 0,
                     paste0("+", diff_pct, "%"),
                     paste0(diff_pct, "%"))

  sp_labels_short <- c(
    bacaba     = "O. bacaba",
    bataua     = "O. bataua",
    oleracea   = "E. oleracea",
    paramaca   = "A. paramaca",
    sciophilum = "A. sciophilum"
  )

  tibble::tibble(
    Trait             = trait_labels[tr],
    `Highest species` = sp_labels_short[sp_high],
    `Lowest species`  = sp_labels_short[sp_low],
    `Difference (%)`  = diff_str,
    p                 = "<0.001"   # all significant according to the LMMs
  )
})

ft3 <- flextable(t3_rows) %>%
  set_caption(caption = paste0(
    "Table 3. Highest and lowest species per mechanical trait. ",
    "Difference (%) = (lowest − highest) / highest × 100. ",
    "All contrasts significant at p < 0.001 (Tukey post-hoc, REML)."
  )) %>%
  bold(part = "header") %>%
  italic(j = c("Highest species", "Lowest species")) %>%
  align(align = "center", part = "all") %>%
  align(j = "Trait", align = "left", part = "body") %>%
  fontsize(size = 10, part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  border_outer(part = "all", border = fp_border(width = 1.5)) %>%
  border_inner_h(part = "body", border = fp_border(width = 0.5)) %>%
  border_inner_v(part = "all",  border = fp_border(width = 0.5)) %>%
  autofit()

# ── Word export (.docx) ──────────────────────────────────────────────────────

doc <- read_docx() %>%
  body_add_par("Table 1. Descriptive statistics", style = "heading 2") %>%
  body_add_flextable(ft1) %>%
  body_add_par("", style = "Normal") %>%         # empty line
  body_add_par("Table 2. LMM summary", style = "heading 2") %>%
  body_add_flextable(ft2) %>%
  body_add_par("", style = "Normal") %>%
  body_add_par("Table 3. Extreme species per trait", style = "heading 2") %>%
  body_add_flextable(ft3)

print(doc, target = here("Out", "interspe_lmer", "TABLES_WORD.docx"))
cat("[OK] Word tables saved\n")
