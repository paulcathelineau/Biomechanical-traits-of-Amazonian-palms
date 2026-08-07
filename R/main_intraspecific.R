# ============================================================================
# INTRASPECIFIC BIOMECHANICAL ANALYSIS — main script
# ----------------------------------------------------------------------------
# Author  : Paul Cathelineau
# Date    : 09-12-2025
# ----------------------------------------------------------------------------
# AIM
#   Within each palm species, test whether biomechanical traits vary with SITE
#   and ONTOGENY, using linear mixed-effects models (individual palm as random
#   intercept). Select the best model per species x trait by AICc, quantify the
#   site/ontogeny effects (partial LRTs, Nakagawa R2), run Tukey post-hoc
#   contrasts between sites, and export figures and editable tables.
#
# TRAITS ANALYSED
#   density, Young's modulus (Ey), ultimate tensile strength (UTS),
#   maximum strain (strain at rupture), specific modulus (Ey / density).
#
# REQUIRED SOURCE FILES  (sourced below, in R/intraspecific/)
#   prep_data_intraspecific.R        import, clean, split by species, add_ont
#   diagnostic_intraspecific.R       data-driven transform + DHARMa diagnostics
#   intraspecific_models_analysis.R  AICc model selection + R2 + partial LRTs
#   intraspecific_figures.R          post-hoc contrasts + model figures
#   export_recap_intraspecific.R     recap tables + editable Word export
#
# REQUIRED INPUT DATA
#   Data/2026-02-10 Biomechanics data.xlsx  (sheet 1 = morpho, sheet 2 = biomech)
#
# REQUIRED PACKAGES
#   tidyverse, readxl, janitor, lme4, lmerTest, DHARMa, influence.ME, glmmTMB,
#   car, sjPlot, emmeans, multcomp, multcompView, MuMIn, performance, ggeffects,
#   ggplot2, cowplot, gridExtra, lattice, gt, scales, flextable, officer, here
#
# OUTPUTS
#   Out/intraspe_lmer/model_tests/    model tables, R2 tables, contrasts, Word
#   Out/intraspe_lmer/model_tests/... BOXPLOTS_SITE, PLOTS_ONT, PLOTS_FULL
#   Data/intraspe_lmer_diagnostics/   per-species diagnostics + clean-data .rds
#
# WORKFLOW
#   PART 1  Data import & preparation (per-species datasets, clean .rds)
#   PART 2  Per-trait diagnostics + transformation choice + outlier recap
#   PART 3  Model selection (AICc, R2, LRT) + summary tables
#   PART 4  Post-hoc contrasts (CLD, Tukey) + per-site boxplots
#   PART 5  Ontogeny- and full-model figures
#   PART 6  Editable Word export
# ============================================================================

# ----------------------------------------------------------------------------
# PART 1 — DATA IMPORT & PREPARATION
# ----------------------------------------------------------------------------
# Read the Excel data, split it into one dataset per species, and save a clean
# data-only .rds (no models, no diagnostics).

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
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(cowplot)
library(tidyr)
library(purrr)
library(MuMIn)
library(lattice)
library(gridExtra)
library(performance)
library(tibble)
library(gt)
library(scales)
library(ggeffects)
library(here)

source(here("R", "intraspecific", "prep_data_intraspecific.R"))
source(here("R", "intraspecific", "diagnostic_intraspecific.R"))
source(here("R", "intraspecific", "intraspecific_models_analysis.R"))
source(here("R", "intraspecific", "intraspecific_figures.R"))
source(here("R", "intraspecific", "export_recap_intraspecific.R"))

# Paths and folders
xls_file       <- here("Data", "2026-02-10 Biomechanics data.xlsx")
diag_out_dir   <- here("Data", "intraspe_lmer_diagnostics")
diag_model_dir <- here("Out", "intraspe_lmer", "model_tests")

dir.create(diag_out_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(diag_model_dir, recursive = TRUE, showWarnings = FALSE)

# Import and reshape the data. prepare_intraspecific() applies the same
# identified exclusions as main_interspecific.R PART 1 (undetermined
# individuals dropped; the 2 truncated-tensile-test coupons NA'd on their
# tensile-derived traits only) -- see prep_data_intraspecific.R step 1b.
prep <- prepare_intraspecific(xls_file)

df      <- prep$df
my_list <- prep$my_list
counts  <- prep$counts
list2env(my_list, envir = .GlobalEnv)

# Clean data-only object (no models, no diagnostics)
final_data <- list(
  df_global = df,        # full merged data frame
  my_list   = my_list    # one data frame per species
)

rds_out <- file.path(diag_out_dir, "data_intraspe_clean.rds")
saveRDS(final_data, rds_out)
cat("\n[OK] Clean data object saved to: ", rds_out, "\n")

# Quick check
obj <- readRDS(rds_out)
str(obj, max.level = 2)

# ----------------------------------------------------------------------------
# PART 2 — DIAGNOSTICS + TRANSFORMATIONS + OUTLIER RECAP
# ----------------------------------------------------------------------------
# For every species x trait, run the data-driven diagnostic (transform choice
# + conditional DHARMa outlier removal), summarise it, and export the recap.

responses <- c(
  "ultimate_tensile_strength",
  "maximum_strain",
  "young_modulus",
  "density",
  "specific_modulus"
)

diag_list <- purrr::imap(
  my_list,
  function(df_sub, sp_name) {

    species_results <- purrr::map(
      responses,
      function(resp) {
        tryCatch(
          diagnostic_intra(
            df_sp = df_sub,
            response = resp,
            sp_name = sp_name,
            verbose = TRUE
          ),
          error = function(e) {
            message("[DIAG SKIP] ", resp, " [", sp_name, "] -> ", e$message)
            NULL
          }
        )
      }
    )

    names(species_results) <- responses
    purrr::compact(species_results)
  }
)

# Cleaned-data sizes per species x trait
clean_data_list <- purrr::imap(
  diag_list,
  function(species_diagnostics, sp_name) {
    purrr::imap(
      species_diagnostics,
      function(diagnostic_result, response_name) {
        diagnostic_result$df_clean
      }
    )
  }
)

purrr::imap(
  clean_data_list,
  function(x, sp) {
    tibble::tibble(
      species = sp,
      response = names(x),
      n_clean = purrr::map_int(x, nrow)
    )
  }
) %>%
  dplyr::bind_rows()

# Diagnostic summary table
diagnostic_summary <- purrr::imap_dfr(
  diag_list,
  function(species_diagnostics, sp_name) {
    purrr::imap_dfr(
      species_diagnostics,
      function(result, response_name) {
        tibble::tibble(
          species = sp_name,
          response = response_name,
          response_model = result$response_model,
          transformation_chosen = result$transformation_chosen,
          transformation_reason = result$transformation_reason,
          outliers_removed = result$outliers_removed,
          n_initial = nrow(result$df_initial),
          n_excluded = nrow(result$excluded),
          n_clean = nrow(result$df_clean),
          percentage_excluded = 100 *
            nrow(result$excluded) /
            nrow(result$df_initial)
        )
      }
    )
  }
)

readr::write_csv(
  diagnostic_summary,
  file.path(diag_out_dir, "SUMMARY_INTRASPECIFIC_DIAGNOSTICS.csv")
)

print(diagnostic_summary)

# Full outlier recap (per-observation detail + summary table + PNG)
outliers_recap <- build_outliers_recap(
  diag_list = diag_list,
  out_dir   = diag_out_dir
)

# ----------------------------------------------------------------------------
# PART 3 — MODEL SELECTION (AICc, R2, LRT) + SUMMARY TABLES
# ----------------------------------------------------------------------------

# Site palette
site_colors <- c(
  "NOUR" = "#1b9e77",   # green
  "GALB" = "#d95f02",   # orange
  "MC87" = "#7570b3"    # purple
)

# LMM + AICc + R2 + LRT p-values, per species x trait
results_list <- purrr::imap(diag_list, function(species_diagnostics, sp_name) {
  purrr::imap(species_diagnostics, function(diag_result, resp_name) {
    analyze_model(
      df_sp         = diag_result$df_clean,
      sp_name       = sp_name,
      varname_raw   = resp_name,
      varname_model = diag_result$response_model,
      verbose = TRUE
    )
  }) |> purrr::keep(~ inherits(.x, "data.frame")) |> bind_rows()
})

# ----- One model-summary PNG per species -----
results_by_species <- bind_rows(results_list) %>%
  filter(!is.na(variable))

for (sp in unique(results_by_species$species)) {

  tab_sp <- results_by_species %>% filter(species == sp)

  # Combine all model tables
  model_tables <- tab_sp %>%
    dplyr::select(variable, model_table) %>%
    unnest(cols = c(model_table))

  # Structure the table (per-variable header + models)
  formatted_table <- model_tables %>%
    add_variable_sections(var_col = "variable", model_col = "model")

  # gt table
  gt_table <- gt(formatted_table) %>%
    fmt_markdown(columns = model) %>%
    fmt_missing(columns = everything(), missing_text = "") %>%
    tab_style(
      style = list(cell_text(weight = "bold"), cell_fill(color = "grey90")),
      locations = cells_body(rows = is.na(K) & grepl("\\*\\*", model))
    ) %>%
    fmt_number(columns = "K", decimals = 0) %>%
    fmt_number(columns = c(L, AIC, delta_AIC, w, R2m, R2c), decimals = 2) %>%
    cols_label(P_LRT_star = "p (LRT)") %>%
    tab_header(title = md(paste0("**Mixed models — species: ", sp, "**")))

  gtsave(
    gt_table,
    filename = file.path(diag_model_dir, paste0("MODEL_SUMMARY_", sp, ".png"))
  )

  message("[OK] PNG produced for species: ", sp)
}

# Final results table
results <- bind_rows(results_list) |>
  filter(!is.na(variable))

write_csv(
  results,
  file.path(diag_model_dir, "SUMMARY_pvalues_models.csv")
)

write_csv(
  results |> dplyr::select(species, variable, best_AICc_model, R2m_best, R2c_best, p_model_best),
  file.path(diag_model_dir, "SUMMARY_R2_MODELS.csv")
)

message("[OK] Per-model p-value and R2 tables saved.")

# Site (and ontogeny) effect p-value summary -> completes the
# "Site effects were significant in ... (p ...)" sentence in the manuscript.
site_effects_summary <- build_site_effects_summary(
  results = results,
  out_dir = diag_model_dir
)

# Best-model R2 table (formatted p-values with stars)
df_tab <- results %>%
  dplyr::select(species, variable, best_AICc_model,
                R2m_best, R2c_best, p_model_best) %>%
  arrange(species, variable) %>%
  mutate(
    R2m_best     = round(R2m_best, 3),
    R2c_best     = round(R2c_best, 3),
    p_model_best = ifelse(
      is.na(p_model_best),
      NA_character_,
      paste0(signif(p_model_best, 3), " ", sapply(p_model_best, add_significance))
    )
  )

# Helper: render the best-model R2 table as gt (optionally dropping "null")
make_r2_gt_table <- function(df_tab, title, drop_null = FALSE) {
  if (drop_null) df_tab <- df_tab %>% filter(best_AICc_model != "null")
  df_tab %>%
    gt() %>%
    tab_header(title = md(title)) %>%
    cols_label(
      species         = "Species",
      variable        = "Variable",
      best_AICc_model = "Best model",
      R2m_best        = "Marginal R²",
      R2c_best        = "Conditional R²",
      p_model_best    = "p (LRT)"
    )
}

table_R2 <- make_r2_gt_table(
  df_tab, "**Marginal & conditional R² — best AICc model**"
)
gtsave(table_R2, filename = file.path(diag_model_dir, "TABLE_R2_BESTMODELS.png"))

table_R3 <- make_r2_gt_table(
  df_tab, "**Marginal & conditional R² — best AICc model (excluding null)**",
  drop_null = TRUE
)
gtsave(table_R3, filename = file.path(diag_model_dir, "TABLE_R2_BESTMODELS_WO_NULL.png"))

# ----------------------------------------------------------------------------
# PART 4 — POST-HOC CONTRASTS (CLD, TUKEY) + PER-SITE BOXPLOTS
# ----------------------------------------------------------------------------
df <- final_data$df_global

species_vec <- sort(unique(df$species))
list_df <- lapply(species_vec, function(sp) df %>% dplyr::filter(species == sp))
names(list_df) <- species_vec
df_all_species <- bind_rows(list_df)

species_labels <- c(
  "sciophilum" = "Astrocaryum sciophilum",
  "paramaca"   = "Astrocaryum paramaca",
  "oleracea"   = "Euterpe oleracea",
  "bacaba"     = "Oenocarpus bacaba",
  "bataua"     = "Oenocarpus bataua"
)

# Check: every species present in the data must be in species_labels, otherwise
# apply_species_labels() below would silently turn it into NA and distort the
# figures/tables.
unmapped_species <- setdiff(unique(df_all_species$species), names(species_labels))
if (length(unmapped_species) > 0) {
  warning(
    "Species present in the data but missing from species_labels: ",
    paste(unmapped_species, collapse = ", "),
    " -> either exclude them (filter) or add them to species_labels before continuing."
  )
}

# Helper: apply the species labels
apply_species_labels <- function(df) {
  df %>%
    mutate(
      species = factor(species, levels = names(species_labels), labels = species_labels)
    )
}

# Adjusted means (CLD) + pairwise Tukey contrasts + min/max summary
out <- run_cld_contrasts(
  df_all_species = df_all_species,
  responses = responses,
  results = results,
  species_labels = species_labels,
  diag_model_dir = diag_model_dir,
  diag_list = diag_list
)

cld_final      <- out$cld
contrast_final <- out$contrasts

# Min/max table from run_cld_contrasts(); fall back to the CSV if the loaded
# version of the function does not return it yet.
minmax_final <- out$minmax
if (is.null(minmax_final)) {
  minmax_path <- file.path(diag_model_dir, "SITE_MIN_MAX_ALLVARS.csv")
  if (file.exists(minmax_path)) {
    minmax_final <- readr::read_csv(minmax_path, show_col_types = FALSE)
  } else {
    stop(
      "SITE_MIN_MAX_ALLVARS.csv not found and out$minmax is NULL. ",
      "Re-run run_cld_contrasts() with the version that produces the min-max table."
    )
  }
}

write_csv(cld_final, file.path(diag_model_dir, "CLD_ALLVARS.csv"))
write_csv(contrast_final, file.path(diag_model_dir, "CONTRASTS_ALLVARS.csv"))
message("\n[OK] CLD letters and contrasts saved.\n")

# Contrast tables (all contrasts, then significant ones only)
contrast_table_df <- format_contrasts_table(contrast_final)
make_gt_contrast_table(contrast_table_df, diag_model_dir, "TABLE_PAIRWISE_CONTRASTS.png")

contrast_table_df_filtered <- contrast_table_df %>%
  mutate(
    p.value_num = case_when(
      grepl("^<", p.value) ~ as.numeric(sub("^<", "", p.value)),
      TRUE                 ~ suppressWarnings(as.numeric(p.value))
    )
  ) %>%
  filter(p.value_num < 0.05)   # keep only significant rows

contrast_table_df_filtered <- format_contrasts_table(contrast_table_df_filtered)

if (nrow(contrast_table_df_filtered) == 0) {
  message("No significant comparison (p < 0.05) to display.")
} else {
  make_gt_contrast_table(contrast_table_df_filtered, diag_model_dir, "TABLE_PAIRWISE_CONTRASTS_p_LT_0.05.png")
}

# Per-site boxplots (species whose best model is "site")
model_map <- results %>%
  dplyr::select(species, variable, best_AICc_model)
plot_boxplots_site(df_all_species, responses, model_map, cld_final, species_labels, diag_model_dir)

# ----------------------------------------------------------------------------
# PART 5 — ONTOGENY- AND FULL-MODEL FIGURES
# ----------------------------------------------------------------------------

# Ontogeny model (single slope)
plot_ontogeny(
  results        = results,
  responses      = responses,
  species_labels = species_labels,
  diag_model_dir = diag_model_dir,
  diag_list      = diag_list,
  site_colors    = site_colors
)

# Full model (additive effects: site + ontogeny) -> parallel lines
plot_full(
  results        = results,
  responses      = responses,
  species_labels = species_labels,
  diag_model_dir = diag_model_dir,
  diag_list      = diag_list,
  site_colors    = site_colors
)

# ----------------------------------------------------------------------------
# PART 6 — EDITABLE WORD EXPORT
# ----------------------------------------------------------------------------
# Table 1: model selection + site/ontogeny effects; Table 2: R2;
# Table 3: post-hoc contrasts.

if (!requireNamespace("officer", quietly = TRUE) ||
    !requireNamespace("flextable", quietly = TRUE)) {
  install.packages(c("officer", "flextable"))
}
library(officer)
library(flextable)

word_out_path <- file.path(diag_model_dir, "TABLES_INTRASPECIFIC_SUMMARY.docx")

export_tables_word(
  site_effects_tab  = site_effects_summary$by_trait,
  r2_bestmodels_tab = df_tab,
  contrasts_tab     = contrast_final,
  minmax_tab        = minmax_final,
  out_path          = word_out_path,
  title             = "Intraspecific biomechanical models — summary tables"
)
