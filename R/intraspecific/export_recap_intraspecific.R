# ============================================================================
# export_recap_intraspecific.R
# ----------------------------------------------------------------------------
# ROLE   : Recap tables and editable Word export for the intraspecific results.
#          Library sourced by main_intraspecific.R (PARTS 2 and 6).
# PROVIDES
#   build_outliers_recap()        detailed + summary tables of excluded outliers
#   build_site_effects_summary()  partial-LRT p-values for site / ontogeny
#   build_master_summary_table()  merge model selection + effects into one table
#   export_tables_word()          write Tables 1-3 to an editable .docx
#   format_p_for_text(), format_variable_name(), format_species_name()  helpers
#
# NOTES
#   Column labels disambiguate ML vs REML and partial vs global effects:
#     p (site | ontogeny)  = full vs ontogeny (LRT, ML)
#     p (ontogeny | site)  = full vs site     (LRT, ML)
#     p (model vs null)    = best model vs null (LRT, ML)
#   R2 (marginal/conditional) come from the REML refit of the selected model.
# REQUIRES : dplyr, purrr, readr, gt, tibble, stringr, officer, flextable.
# ============================================================================

library(dplyr)
library(purrr)
library(readr)
library(gt)
library(tibble)
library(stringr)

# ------------------------------------------------------------------------------
# Format a p-value ready to paste into text: "< 0.001" or "= 0.023"
# ------------------------------------------------------------------------------
format_p_for_text <- function(p, digits = 3) {
  dplyr::case_when(
    is.na(p)      ~ NA_character_,
    p < 0.001     ~ "< 0.001",
    TRUE          ~ paste0("= ", formatC(signif(p, digits), format = "g", digits = digits))
  )
}

# ------------------------------------------------------------------------------
# Map variable names -> symbols used in the manuscript
# ------------------------------------------------------------------------------
format_variable_name <- function(x){

  dplyr::recode(
    x,

    density                    = "ρ",
    young_modulus              = "Ey",
    specific_modulus           = "E’",
    ultimate_tensile_strength  = "UTS",
    maximum_strain             = "εmax",

    .default = x
  )

}

# ------------------------------------------------------------------------------
# Normalise a species name -> "G. epithet"
# Accepts "Oenocarpus bacaba", "O. bacaba", "O.bacaba", "o bacaba", etc.
# Returns the input unchanged (with a warning) if the format is unexpected,
# rather than silently mis-splitting the string.
# ------------------------------------------------------------------------------
format_species_name <- function(sp) {
  sp <- trimws(sp)
  m <- regmatches(sp, regexec("^([A-Za-z]+)\\.?\\s*([a-zA-Z]+)$", sp))
  vapply(seq_along(sp), function(i) {
    mi <- m[[i]]
    if (length(mi) == 3) {
      paste0(toupper(substr(mi[2], 1, 1)), ". ", tolower(mi[3]))
    } else {
      warning("format_species_name(): unexpected format for '", sp[i], "' -> left as is.")
      sp[i]
    }
  }, character(1))
}

# ------------------------------------------------------------------------------
# 1) OUTLIER RECAP
# ------------------------------------------------------------------------------
build_outliers_recap <- function(diag_list, out_dir, save = TRUE) {

  detailed <- purrr::imap_dfr(diag_list, function(species_diagnostics, sp_name) {
    purrr::imap_dfr(species_diagnostics, function(diag_result, resp_name) {
      if (is.null(diag_result) || is.null(diag_result$excluded) ||
          nrow(diag_result$excluded) == 0) {
        return(NULL)
      }
      diag_result$excluded %>%
        dplyr::mutate(
          species_analysis = sp_name,
          response          = resp_name,
          response_model    = diag_result$response_model,
          .before = 1
        )
    })
  })

  summary_tab <- purrr::imap_dfr(diag_list, function(species_diagnostics, sp_name) {
    purrr::imap_dfr(species_diagnostics, function(diag_result, resp_name) {
      if (is.null(diag_result)) return(NULL)
      tibble::tibble(
        species              = sp_name,
        variable             = resp_name,
        response_model       = diag_result$response_model,
        transformation       = diag_result$transformation_chosen,
        outliers_removed     = diag_result$outliers_removed,
        n_initial            = diag_result$n_initial,
        n_excluded           = diag_result$n_excluded,
        n_clean              = diag_result$n_clean,
        pct_excluded         = round(100 * diag_result$n_excluded / diag_result$n_initial, 2),
        removal_reason       = diag_result$outlier_removal_reason
      )
    })
  }) %>%
    dplyr::arrange(variable, species)

  if (save) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(detailed, file.path(out_dir, "OUTLIERS_RECAP_DETAILED.csv"))
    readr::write_csv(summary_tab, file.path(out_dir, "OUTLIERS_RECAP_SUMMARY.csv"))

    gt_tab <- summary_tab %>%
      dplyr::select(species, variable, transformation, n_initial, n_excluded,
                    pct_excluded, outliers_removed) %>%
      gt::gt() %>%
      gt::tab_header(title = gt::md("**Recap of excluded outliers (DHARMa tests)**")) %>%
      gt::cols_label(
        species          = "Species",
        variable         = "Variable",
        transformation   = "Selected transformation",
        n_initial        = "N initial",
        n_excluded       = "N excluded",
        pct_excluded     = "% excluded",
        outliers_removed = "Exclusion applied"
      ) %>%
      gt::fmt_number(columns = pct_excluded, decimals = 2) %>%
      gt::tab_style(
        style = gt::cell_fill(color = "#fde0dc"),
        locations = gt::cells_body(rows = outliers_removed == TRUE)
      )

    gt::gtsave(gt_tab, filename = file.path(out_dir, "TABLE_OUTLIERS_RECAP.png"))
    message("[OK] Outlier recap exported to: ", out_dir)
  }

  list(detailed = detailed, summary = summary_tab)
}

# ------------------------------------------------------------------------------
# 2) SITE (AND ONTOGENY) EFFECT p-VALUE SUMMARY
#    Partial LRTs (ML); only the labels differ from the raw results.
# ------------------------------------------------------------------------------
build_site_effects_summary <- function(results, out_dir, save = TRUE) {

  stopifnot(all(c("p_site_effect", "p_ontogeny_effect") %in% names(results)))

  tab <- results %>%
    dplyr::select(
      species, variable, best_AICc_model,
      p_site_effect, p_site_effect_test,
      p_ontogeny_effect, p_ontogeny_effect_test
    ) %>%
    dplyr::mutate(
      site_sig        = sapply(p_site_effect, add_significance),
      ontogeny_sig    = sapply(p_ontogeny_effect, add_significance),
      p_site_text     = format_p_for_text(p_site_effect),
      p_ontogeny_text = format_p_for_text(p_ontogeny_effect)
    ) %>%
    dplyr::arrange(variable, species)

  # Descriptive "significant traits / species" summary (do NOT use as a single
  # per-species p-value -> cherry-picking).
  species_summary <- tab %>%
    dplyr::group_by(species) %>%
    dplyr::summarise(
      n_traits_tested      = sum(!is.na(p_site_effect)),
      n_traits_significant  = sum(p_site_effect < 0.05, na.rm = TRUE),
      traits_significant    = paste(variable[p_site_effect < 0.05 & !is.na(p_site_effect)], collapse = ", "),
      .groups = "drop"
    )

  if (save) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(tab, file.path(out_dir, "SUMMARY_SITE_EFFECTS.csv"))
    readr::write_csv(species_summary, file.path(out_dir, "SUMMARY_SITE_EFFECTS_BY_SPECIES.csv"))
    message("[OK] Site-effect p-value summary exported to: ", out_dir)
  }

  list(by_trait = tab, by_species = species_summary)
}

# ------------------------------------------------------------------------------
# 3) Merged master table (replaces the former Table 1 + Table 2)
# ------------------------------------------------------------------------------
# For each (species, variable) it combines:
#   - the selected model (AICc)
#   - the global "model vs null" test (LRT, ML) -> whether the selected model
#     adds anything over the null
#   - the partial effects "site | ontogeny" and "ontogeny | site" (LRT, ML)
#     -> which term (site and/or ontogeny) carries the effect
#   - marginal/conditional R2 (REML) of the selected model
#
# Keeping everything on one row prevents citing a global model-vs-null p-value
# as evidence of a specific site effect when the selected model is "full".
# ------------------------------------------------------------------------------
build_master_summary_table <- function(site_effects_tab, r2_bestmodels_tab) {

  r2_bestmodels_tab %>%
    dplyr::select(species, variable, best_AICc_model,
                  R2m_best, R2c_best, p_model_best) %>%
    dplyr::left_join(
      site_effects_tab %>%
        dplyr::select(species, variable, p_site_text, site_sig,
                      p_ontogeny_text, ontogeny_sig),
      by = c("species", "variable")
    ) %>%
    dplyr::arrange(variable, species)
}

# ------------------------------------------------------------------------------
# 4) WORD EXPORT (editable tables)
# ------------------------------------------------------------------------------
library(officer)
library(flextable)

.ft_style <- function(ft, species_col = NULL) {
  ft <- ft %>%
    flextable::autofit() %>%
    flextable::theme_vanilla() %>%
    flextable::fontsize(size = 11, part = "all") %>%
    flextable::bold(part = "header") %>%
    flextable::bg(bg = "#f2f2f2", part = "header") %>%
    flextable::align(align = "center", part = "header")

  if (!is.null(species_col)) {
    ft <- flextable::italic(ft, j = species_col, part = "body")
  }
  ft
}

# Common method note, identical wherever an LRT/REML p-value appears.
.method_note <- paste(
  "All likelihood-ratio tests (model vs null, and site | ontogeny /",
  "ontogeny | site partial effects) are computed on models fitted by ML.",
  "R2 (marginal/conditional) are computed on a REML refit of the selected",
  "model. When the selected model is \"full\", a significant model-vs-null",
  "test does not by itself indicate which term (site and/or ontogeny)",
  "drives the effect -- see the site | ontogeny and ontogeny | site",
  "columns for that."
)

export_tables_word <- function(
    site_effects_tab,
    r2_bestmodels_tab,
    contrasts_tab,
    adjusted_means_tab = NULL,
    minmax_tab = NULL,
    out_path,
    title = "Intraspecific biomechanical models — summary tables"
) {

  # ---- Table 1 (MERGED): selected model, R2, global test, partial effects
  master <- build_master_summary_table(site_effects_tab, r2_bestmodels_tab) %>%
    dplyr::mutate(species = format_species_name(species), variable = format_variable_name(variable)) %>%
    dplyr::rename(
      Species                 = species,
      Variable                = variable,
      `Best model (AICc)`     = best_AICc_model,
      `R2 marginal`           = R2m_best,
      `R2 conditional`        = R2c_best,
      `p (model vs null)`     = p_model_best,
      `p (site | ontogeny)`   = p_site_text,
      `p (ontogeny | site)`   = p_ontogeny_text
    ) %>%
    dplyr::select(-dplyr::any_of(c("site_sig", "ontogeny_sig")))

  t1 <- master %>% flextable::flextable() %>% .ft_style(species_col = "Species")

  # ---- Table 2: post-hoc contrasts (Tukey) ------------------------------
  t2_df <- contrasts_tab %>%
    dplyr::mutate(
      p.value_num = dplyr::case_when(
        grepl("^<", p.value) ~ as.numeric(sub("^<", "", p.value)),
        TRUE                 ~ suppressWarnings(as.numeric(p.value))
      ),
      p.value_star = ifelse(
        is.na(p.value_num), NA_character_,
        paste0(signif(p.value_num, 3), " ", sapply(p.value_num, add_significance))
      ),
      species = format_species_name(species),
      variable = format_variable_name(variable)
    ) %>%
    dplyr::select(species, variable, contrast, estimate, SE, df, t.ratio,
                  p.value_star, best_model) %>%
    dplyr::rename(
      Species                    = species,
      Variable                   = variable,
      `Contrast (site1 - site2)` = contrast,
      Estimate                   = estimate,
      SE                         = SE,
      df                         = df,
      `t-ratio`                  = t.ratio,
      `p (Tukey)`                = p.value_star,
      `Best model`               = best_model
    )

  t2 <- t2_df %>% flextable::flextable() %>% .ft_style(species_col = "Species")

  # ---- Table 3: minimum vs maximum comparison + Tukey test -----------------
  # One row per species x trait. SE, t-ratio and p (Tukey) refer to the
  # contrast between the minimum and maximum sites.
  t3 <- NULL
  if (!is.null(minmax_tab) && nrow(minmax_tab) > 0) {

    # Prepare the raw contrasts and split the two sites of each contrast
    contrast_lookup <- contrasts_tab %>%
      dplyr::mutate(
        p.value_num = dplyr::case_when(
          is.numeric(p.value) ~ as.numeric(p.value),
          grepl("^<", as.character(p.value)) ~
            as.numeric(sub("^<", "", as.character(p.value))),
          TRUE ~ suppressWarnings(as.numeric(as.character(p.value)))
        ),
        site1 = trimws(sub("\\s*-\\s*.*$", "", contrast)),
        site2 = trimws(sub("^.*?\\s*-\\s*", "", contrast))
      ) %>%
      dplyr::select(
        species, variable, site1, site2,
        SE, t.ratio, p.value_num, best_model
      )

    # Match each min-max row to the corresponding Tukey contrast, regardless of
    # the contrast orientation returned by emmeans.
    t3_df <- minmax_tab %>%
      dplyr::left_join(
        contrast_lookup,
        by = c("species", "variable"),
        relationship = "many-to-many"
      ) %>%
      dplyr::filter(
        (site1 == site_min & site2 == site_max) |
          (site1 == site_max & site2 == site_min)
      ) %>%
      dplyr::mutate(
        # Standardise the t-ratio in the minimum - maximum direction.
        # It should therefore generally be negative.
        t_ratio_min_max = dplyr::if_else(
          site1 == site_min & site2 == site_max,
          t.ratio,
          -t.ratio
        ),
        p_tukey = dplyr::if_else(
          is.na(p.value_num),
          NA_character_,
          paste0(
            format_p_for_text(p.value_num), " ",
            vapply(p.value_num, add_significance, character(1))
          )
        ),
        species = format_species_name(species),
        variable = format_variable_name(variable),
        Minimum = paste0(
          formatC(value_min, format = "fg", digits = 4),
          " (", site_min, ")"
        ),
        Maximum = paste0(
          formatC(value_max, format = "fg", digits = 4),
          " (", site_max, ")"
        ),
        best_model_final = dplyr::coalesce(best_model.x, best_model.y)
      ) %>%
      dplyr::select(
        species, variable, Minimum, Maximum,
        SE, t_ratio_min_max, p_tukey, best_model_final
      ) %>%
      dplyr::rename(
        Species = species,
        Variable = variable,
        `t-ratio` = t_ratio_min_max,
        `p (Tukey)` = p_tukey,
        `Best model` = best_model_final
      ) %>%
      dplyr::arrange(Variable, Species)

    t3 <- t3_df %>%
      flextable::flextable() %>%
      flextable::colformat_num(
        j = c("SE", "t-ratio"),
        digits = 3,
        na_str = "–"
      ) %>%
      flextable::set_header_labels(
        Minimum = "Minimum adjusted mean (site)",
        Maximum = "Maximum adjusted mean (site)"
      ) %>%
      flextable::align(
        j = c("Minimum", "Maximum"),
        align = "center",
        part = "all"
      ) %>%
      .ft_style(species_col = "Species")
  }

  # ---- Build the document -------------------------------------------------
  doc <- officer::read_docx() %>%
    officer::body_add_par(title, style = "heading 1") %>%
    officer::body_add_par("", style = "Normal") %>%

    officer::body_add_par(
      "Table 1. Model selection, effect sizes and site/ontogeny effects per species x trait",
      style = "heading 2"
    ) %>%
    officer::body_add_par(.method_note, style = "Normal") %>%
    flextable::body_add_flextable(t1) %>%
    officer::body_add_break() %>%

    officer::body_add_par(
      "Table 2. Pairwise post-hoc contrasts between sites (Tukey, REML)",
      style = "heading 2"
    ) %>%
    flextable::body_add_flextable(t2)

  if (!is.null(t3)) {
    doc <- doc %>%
      officer::body_add_break() %>%
      officer::body_add_par(
        "Table 3. Minimum-to-maximum adjusted site comparisons with Tukey post-hoc tests",
        style = "heading 2"
      ) %>%
      officer::body_add_par(
        paste(
          "Minimum and maximum are adjusted marginal means on the original response scale.",
          "SE, t-ratio and Tukey-adjusted p-values refer to the minimum-minus-maximum site contrast.",
          "For log-transformed responses, inferential statistics remain on the fitted model scale."
        ),
        style = "Normal"
      ) %>%
      flextable::body_add_flextable(t3)
  }

  print(doc, target = out_path)
  message("[OK] Word document (editable tables) exported: ", out_path)
  invisible(out_path)
}
