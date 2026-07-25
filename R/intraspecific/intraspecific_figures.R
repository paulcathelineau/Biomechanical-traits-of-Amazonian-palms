# ============================================================================
# intraspecific_figures.R
# ----------------------------------------------------------------------------
# ROLE   : Post-hoc contrasts and model figures for the intraspecific analysis.
#          Library sourced by main_intraspecific.R (PARTS 4 and 5).
# PROVIDES
#   run_cld_contrasts()       adjusted means + Tukey CLD + pairwise contrasts
#                              + per-site min/max summary (writes 3 CSVs)
#   format_contrasts_table()  tidy/format the contrast table
#   make_gt_contrast_table()  render the contrast table as a gt PNG
#   plot_boxplots_site()      per-site boxplots (species with best model "site")
#   plot_ontogeny()           ontogeny-model fits (single slope)
#   plot_full()               full-model fits (site + ontogeny, parallel slopes)
#
# NOTES
#   Models are fitted on response_model (e.g. "log_density"); display is on the
#   raw scale. emmeans back-transforms automatically for log responses; for
#   ggpredict() the back-transformation (exp) is applied manually because it
#   does not know that "log_density" is log("density").
# REQUIRES : ggplot2, emmeans, multcomp, gt, ggeffects, cowplot, tidyr, dplyr,
#            readr, tibble, scales.
# ============================================================================

# ----------------------------------------------------------------------
# 1 : Adjusted means (CLD) + pairwise contrasts + min/max summary
# ----------------------------------------------------------------------
run_cld_contrasts <- function(df_all_species, responses, results,
                              species_labels, diag_model_dir, diag_list) {

  cld_all      <- list()
  contrast_all <- list()
  minmax_all   <- list()

  # The transformations used here are pre-computed log_<trait> columns. Because
  # the formula contains log_density directly (not log(density)), emmeans cannot
  # detect the transformation automatically, so the back-transformation is done
  # explicitly below.
  is_log_response <- function(varname, resp_model) {
    !identical(varname, resp_model) && grepl("^log_", resp_model)
  }

  for (varname in responses) {

    for (sp_code in names(diag_list)) {

      diag_entry <- diag_list[[sp_code]][[varname]]
      if (is.null(diag_entry)) next

      df_sp      <- diag_entry$df_clean
      resp_model <- diag_entry$response_model

      if (nrow(df_sp) < 10) next

      res_row <- results %>%
        dplyr::filter(species == sp_code, variable == varname)

      if (nrow(res_row) == 0) next

      best_mod <- res_row$best_AICc_model[1]
      p_global <- res_row$p_model_best[1]

      if (!(best_mod %in% c("site", "full"))) next

      f_use <- switch(
        best_mod,
        site = stats::as.formula(paste0(resp_model, " ~ site + (1|base_id)")),
        full = stats::as.formula(paste0(resp_model, " ~ site + ont + (1|base_id)"))
      )

      m <- tryCatch(
        lme4::lmer(f_use, data = df_sp, REML = TRUE),
        error = function(e) NULL
      )
      if (is.null(m)) {
        message("Model failed for species ", sp_code, " and variable ", varname)
        next
      }

      # Always compute the EMMs on the scale actually modelled.
      em_link <- tryCatch(
        emmeans::emmeans(m, ~ site),
        error = function(e) NULL
      )
      if (is.null(em_link)) {
        message("emmeans failed for species ", sp_code, " and variable ", varname)
        next
      }

      log_transformed <- is_log_response(varname, resp_model)

      # ------------------------------------------------------------------
      # 1) ADJUSTED MEANS + CLD
      # ------------------------------------------------------------------
      em_link_df <- as.data.frame(
        summary(em_link, infer = c(TRUE, TRUE))
      )

      cld_letters <- as.data.frame(
        multcomp::cld(em_link, Letters = letters, adjust = "tukey")
      ) %>%
        dplyr::select(site, .group)

      cld_df <- em_link_df %>%
        dplyr::left_join(cld_letters, by = "site") %>%
        dplyr::mutate(.group = gsub(" ", "", .group))

      # Keep both the model scale and the original scale explicitly.
      cld_df <- cld_df %>%
        dplyr::rename(
          emmean_model = emmean,
          SE_model     = SE,
          lower_model  = lower.CL,
          upper_model  = upper.CL
        ) %>%
        dplyr::mutate(
          adjusted_mean = if (log_transformed) exp(emmean_model) else emmean_model,
          adjusted_SE   = if (log_transformed) exp(emmean_model) * SE_model else SE_model,
          lower_response = if (log_transformed) exp(lower_model) else lower_model,
          upper_response = if (log_transformed) exp(upper_model) else upper_model,
          species_code   = sp_code,
          variable       = varname,
          variable_model = resp_model,
          transformation = if (log_transformed) "log" else "none",
          response_scale = "original scale",
          p_global_LRT    = p_global,
          best_model      = best_mod
        )

      cld_all[[length(cld_all) + 1]] <- cld_df

      # ------------------------------------------------------------------
      # 2) TUKEY CONTRASTS, enriched with both original-scale means
      # ------------------------------------------------------------------
      cont_link <- emmeans::contrast(
        em_link,
        method = "pairwise",
        adjust = "tukey"
      )
      cont_df <- as.data.frame(summary(cont_link, infer = c(TRUE, TRUE))) %>%
        tidyr::separate(
          contrast,
          into = c("site1", "site2"),
          sep = " - ",
          remove = FALSE
        )

      means_lookup <- cld_df %>%
        dplyr::select(site, adjusted_mean, adjusted_SE,
                      lower_response, upper_response)

      cont_df <- cont_df %>%
        dplyr::left_join(
          means_lookup %>%
            dplyr::rename(
              site1 = site,
              mean_site1 = adjusted_mean,
              SE_site1 = adjusted_SE,
              lower_site1 = lower_response,
              upper_site1 = upper_response
            ),
          by = "site1"
        ) %>%
        dplyr::left_join(
          means_lookup %>%
            dplyr::rename(
              site2 = site,
              mean_site2 = adjusted_mean,
              SE_site2 = adjusted_SE,
              lower_site2 = lower_response,
              upper_site2 = upper_response
            ),
          by = "site2"
        ) %>%
        dplyr::mutate(
          # estimate always stays on the model scale:
          # a difference for a raw response, a log-ratio for a log response.
          estimate_model = estimate,
          contrast_response = mean_site1 - mean_site2,
          ratio_site1_site2 = if (log_transformed) exp(estimate_model) else NA_real_,
          percent_site1_vs_site2 = if (log_transformed) {
            100 * (ratio_site1_site2 - 1)
          } else {
            100 * (mean_site1 - mean_site2) / mean_site2
          },
          min_site = dplyr::if_else(mean_site1 <= mean_site2, site1, site2),
          max_site = dplyr::if_else(mean_site1 >= mean_site2, site1, site2),
          min_value = pmin(mean_site1, mean_site2),
          max_value = pmax(mean_site1, mean_site2),
          max_minus_min = max_value - min_value,
          percent_max_vs_min = 100 * (max_value - min_value) / min_value,
          direction = paste0(max_site, " > ", min_site),
          species_code = sp_code,
          variable = varname,
          variable_model = resp_model,
          transformation = if (log_transformed) "log" else "none",
          contrast_scale = if (log_transformed) {
            "log-ratio on model scale; paired means on original scale"
          } else {
            "difference on original scale"
          },
          p_global_LRT = p_global,
          best_model = best_mod
        ) %>%
        dplyr::select(-estimate) %>%
        dplyr::rename(estimate = estimate_model)

      contrast_all[[length(contrast_all) + 1]] <- cont_df

      # ------------------------------------------------------------------
      # 3) MINIMUM-MAXIMUM SUMMARY ACROSS ALL AVAILABLE SITES
      # ------------------------------------------------------------------
      mm <- cld_df %>%
        dplyr::arrange(adjusted_mean) %>%
        dplyr::summarise(
          site_min = site[1],
          value_min = adjusted_mean[1],
          site_max = site[dplyr::n()],
          value_max = adjusted_mean[dplyr::n()],
          max_minus_min = value_max - value_min,
          percent_max_vs_min = 100 * (value_max - value_min) / value_min,
          n_sites = dplyr::n()
        ) %>%
        dplyr::mutate(
          species_code = sp_code,
          variable = varname,
          variable_model = resp_model,
          transformation = if (log_transformed) "log" else "none",
          best_model = best_mod,
          p_global_LRT = p_global,
          .before = 1
        )

      # Add the GALB / MC87 / NOUR values on a single row.
      means_wide <- cld_df %>%
        dplyr::select(site, adjusted_mean) %>%
        tidyr::pivot_wider(names_from = site, values_from = adjusted_mean)

      mm <- dplyr::bind_cols(mm, means_wide)
      minmax_all[[length(minmax_all) + 1]] <- mm
    }
  }

  cld_final      <- dplyr::bind_rows(cld_all)
  contrast_final <- dplyr::bind_rows(contrast_all)
  minmax_final   <- dplyr::bind_rows(minmax_all)

  species_map <- tibble::tibble(
    species_code = names(species_labels),
    species = species_labels
  )

  cld_final <- cld_final %>%
    dplyr::left_join(species_map, by = "species_code") %>%
    dplyr::relocate(species, .after = species_code)

  contrast_final <- contrast_final %>%
    dplyr::left_join(species_map, by = "species_code") %>%
    dplyr::relocate(species, .after = species_code)

  minmax_final <- minmax_final %>%
    dplyr::left_join(species_map, by = "species_code") %>%
    dplyr::relocate(species, .after = species_code)

  out_dir <- file.path(diag_model_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  readr::write_csv(cld_final,
                   file.path(out_dir, "CLD_ALLVARS.csv"))
  readr::write_csv(contrast_final,
                   file.path(out_dir, "CONTRASTS_ALLVARS.csv"))
  readr::write_csv(minmax_final,
                   file.path(out_dir, "SITE_MIN_MAX_ALLVARS.csv"))

  message(
    "\nPost-hoc outputs saved:\n",
    "  - CLD_ALLVARS.csv: adjusted means + CI on the original scale\n",
    "  - CONTRASTS_ALLVARS.csv: contrasts + both site means\n",
    "  - SITE_MIN_MAX_ALLVARS.csv: minimum and maximum across sites\n"
  )

  return(list(
    cld = cld_final,
    contrasts = contrast_final,
    minmax = minmax_final
  ))
}

# ----------------------------------------------------------------------
# 2 : Clean and format the contrast table
# ----------------------------------------------------------------------
format_contrasts_table <- function(contrast_final) {

  contrast_final %>%
    mutate(
      p.value      = ifelse(p.value < 1e-4, "<1e-4",
                            formatC(p.value, format="e", digits=2)),
      p_global_LRT = ifelse(p_global_LRT < 1e-4, "<1e-4",
                            formatC(p_global_LRT, format="e", digits=2)),
      estimate     = round(estimate, 3),
      SE           = round(SE, 3),
      t.ratio      = round(t.ratio, 3)
    ) %>%
    arrange(species, variable, contrast)
}

# ----------------------------------------------------------------------
# 3 : Build the gt contrast table (with significance stars)
# ----------------------------------------------------------------------
make_gt_contrast_table <- function(df, diag_model_dir, name) {

  # --- Convert p-values and add stars ---
  df <- df %>%
    mutate(
      p.value_raw = p.value,  # keep the raw value
      p.value_num = case_when(
        grepl("^<", p.value) ~ as.numeric(sub("^<", "", p.value)),
        TRUE                 ~ suppressWarnings(as.numeric(p.value))
      ),
      p.value_star = ifelse(
        is.na(p.value_num),
        NA_character_,
        paste0(signif(p.value_num, 3), " ", sapply(p.value_num, add_significance))
      )
    ) %>%
    dplyr::select(
      species,
      variable,
      contrast,
      estimate,
      SE,
      df,
      t.ratio,
      p.value_star,   # column used in gt
      best_model
    )

  # --- Build the gt table ---
  table_gt <- df %>%
    gt() %>%
    tab_header(
      title = md("**Post-hoc contrasts (Tukey) between sites — mixed models (REML)**")
    ) %>%
    cols_label(
      species      = "Species",
      variable     = "Variable",
      contrast     = "Contrast (site1 - site2)",
      estimate     = "Estimate",
      SE           = "SE",
      df           = "df",
      t.ratio      = "t-ratio",
      p.value_star = "p (Tukey)",
      best_model   = "Best model"
    ) %>%
    tab_options(
      table.font.size = 14,
      heading.title.font.size = 18,
      column_labels.font.weight = "bold",
      data_row.padding = px(3)
    ) %>%
    cols_align(
      align = "left",
      columns = c(species, variable, contrast, best_model)
    ) %>%
    cols_align(
      align = "right",
      columns = c(estimate, SE, df, t.ratio)
    )

  # --- Export PNG ---
  out_path <- file.path(diag_model_dir, name)
  gtsave(table_gt, out_path)
  message("[OK] Contrast table saved: ", out_path)

  return(table_gt)
}

# ----------------------------------------------------------------------
# 4 : Per-site boxplot for each variable
# ----------------------------------------------------------------------
# NB: kept on df_all_species (raw scale, un-cleaned data) because a raw
# descriptive boxplot is defensible even if the underlying model ran on
# cleaned/transformed data. To reflect outlier removal too, rebuild df_sel
# from diag_list[[sp]][[varname]]$df_clean instead of df_all_species.
plot_boxplots_site <- function(df_all_species, responses, model_map,
                               cld_final, species_labels, diag_model_dir) {

  dir_site <- file.path(diag_model_dir, "BOXPLOTS_SITE")
  dir.create(dir_site, recursive = TRUE, showWarnings = FALSE)

  for (varname in responses) {

    df_var <- df_all_species %>%
      filter(!is.na(.data[[varname]])) %>%
      apply_species_labels()

    sp_sel <- model_map %>%
      filter(variable == varname, best_AICc_model == "site") %>%
      pull(species)

    df_sel <- df_var %>% filter(species %in% species_labels[sp_sel])
    if (nrow(df_sel) == 0) next

    cld_df <- cld_final %>%
      filter(variable == varname,
             species %in% species_labels[sp_sel])

    max_df <- df_sel %>%
      group_by(species) %>%
      summarise(y_top = max(.data[[varname]], na.rm = TRUE) * 1.05)

    cld_df <- cld_df %>% left_join(max_df, by = "species")

    p <- ggplot(df_sel, aes(x = site, y = .data[[varname]])) +
      geom_boxplot(fill = "grey85", color = "black", outlier.shape = NA) +
      geom_jitter(width = .15, size = 1.3, alpha = .6) +
      facet_wrap(~species, scales = "fixed") +
      geom_text(
        data = cld_df,
        aes(x = site, y = y_top, label = .group),
        vjust = -0.3, fontface = "bold"
      ) +
      theme_bw(base_size = 22) +
      theme(
        strip.text = element_text(face = "italic", size = 28),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 26),
        axis.text.y = element_text(size = 26)
      ) +
      labs(
        title = paste("BOXPLOT — SITE model —", varname),
        x = "Site",
        y = varname
      )

    ggsave(
      file.path(dir_site, paste0("BOXPLOT_SITE_", varname, ".png")),
      p, width = 22, height = 14, dpi = 300
    )
  }
}

# ----------------------------------------------------------------------
# 5 : Ontogeny-model figure (single slope)
# ----------------------------------------------------------------------
# Fitted on the transformed variable, displayed on the raw scale.
plot_ontogeny <- function(results, responses, species_labels,
                          diag_model_dir, diag_list, site_colors) {

  dir_ont_plot <- file.path(diag_model_dir, "PLOTS_ONT")
  dir.create(dir_ont_plot, recursive = TRUE, showWarnings = FALSE)

  for (varname in responses) {

    sp_sel <- results %>%
      filter(variable == varname, best_AICc_model == "ontogeny") %>%
      pull(species) %>%
      unique()

    if (length(sp_sel) == 0) {
      message("No ONTOGENY species for: ", varname)
      next
    }

    message("\nONTOGENY plot: ", varname, " — species: ", paste(sp_sel, collapse = ", "))

    plot_list <- list()

    for (sp_code in sp_sel) {

      diag_entry <- diag_list[[sp_code]][[varname]]
      if (is.null(diag_entry)) {
        message("Diagnostic not found for ", sp_code, " / ", varname)
        next
      }

      df_sp2     <- diag_entry$df_clean
      resp_model <- diag_entry$response_model

      if (nrow(df_sp2) < 10) {
        message("Too few ONTOGENY data for ", sp_code)
        next
      }

      # LMM on the transformed variable
      f_use <- as.formula(paste0(resp_model, " ~ ont + (1|base_id)"))
      m <- tryCatch(lmer(f_use, df_sp2, REML = TRUE), error = function(e) NULL)
      if (is.null(m)) {
        message("LMM failed for ", sp_code)
        next
      }

      # Predictions on the model scale
      pred <- ggpredict(m, terms = "ont")
      df_pred <- as.data.frame(pred)

      # Manual back-transformation if a log transformation was used
      # (ggpredict does not know the log_x -> x relationship)
      back_transform <- resp_model != varname
      if (back_transform) {
        df_pred <- df_pred %>%
          mutate(across(c(predicted, conf.low, conf.high), exp))
      }

      # Observed points: always on the raw scale (varname), from the cleaned
      # data (df_sp2 still holds the raw column varname)
      df_pts <- df_sp2 %>% mutate(response = .data[[varname]])

      sites_used <- unique(df_pts$site)
      site_col_used <- site_colors[names(site_colors) %in% sites_used]

      p <- ggplot() +
        geom_point(data = df_pts,
                   aes(x = ont, y = response, color = site),
                   alpha = 0.6, size = 2.8) +
        geom_ribbon(data = df_pred,
                    aes(x = x, ymin = conf.low, ymax = conf.high),
                    fill = "#1B9E77", alpha = 0.15) +
        geom_line(data = df_pred,
                  aes(x = x, y = predicted),
                  color = "#1B9E77", linewidth = 1.5) +
        scale_color_manual(values = site_col_used, drop = TRUE) +
        theme_bw(base_size = 22) +
        labs(
          title = species_labels[sp_code],
          subtitle = paste0(
            varname, " — ONTOGENY model (single slope)",
            if (back_transform) paste0(" [fitted on ", resp_model, ", shown on raw scale]") else ""
          ),
          x = "Ontogeny",
          y = varname,
          color = "Site"
        )

      plot_list[[length(plot_list) + 1]] <- p
    }

    if (length(plot_list) == 0) {
      message("No ONTOGENY plot produced for ", varname)
      next
    }

    ggsave(
      filename = file.path(dir_ont_plot, paste0("PLOT_ONT_", varname, ".png")),
      plot = cowplot::plot_grid(plotlist = plot_list, ncol = 2),
      width = 22, height = 14, dpi = 300
    )

    message("[OK] ONTOGENY plot saved for: ", varname)
  }
}

# ----------------------------------------------------------------------
# 6 : Full-model figure (site + ontogeny)
# ----------------------------------------------------------------------
plot_full <- function(results, responses, species_labels,
                      diag_model_dir, diag_list, site_colors) {

  dir_full_plot <- file.path(diag_model_dir, "PLOTS_FULL")
  dir.create(dir_full_plot, recursive = TRUE, showWarnings = FALSE)

  for (varname in responses) {

    sp_sel <- results %>%
      filter(variable == varname, best_AICc_model == "full") %>%
      pull(species) %>%
      unique()

    if (length(sp_sel) == 0) {
      message("No FULL species for: ", varname)
      next
    }

    message("\nFULL plot: ", varname, " — species: ", paste(sp_sel, collapse = ", "))

    plot_list <- list()

    for (sp_code in sp_sel) {

      diag_entry <- diag_list[[sp_code]][[varname]]
      if (is.null(diag_entry)) {
        message("Diagnostic not found for ", sp_code, " / ", varname)
        next
      }

      df_sp2     <- diag_entry$df_clean
      resp_model <- diag_entry$response_model

      if (nrow(df_sp2) < 10) {
        message("Too few FULL data for ", sp_code)
        next
      }

      # Full model on the transformed variable
      f_use <- as.formula(paste0(resp_model, " ~ site + ont + (1|base_id)"))
      m <- tryCatch(lmer(f_use, df_sp2, REML = TRUE), error = function(e) NULL)
      if (is.null(m)) {
        message("LMM failed for ", sp_code)
        next
      }

      pred <- ggpredict(m, terms = c("ont", "site"))
      df_pred <- as.data.frame(pred)

      back_transform <- resp_model != varname
      if (back_transform) {
        df_pred <- df_pred %>%
          mutate(across(c(predicted, conf.low, conf.high), exp))
      }

      df_pts <- df_sp2 %>% mutate(response = .data[[varname]])

      sites_used <- unique(df_pts$site)
      site_col_used <- site_colors[names(site_colors) %in% sites_used]

      p <- ggplot() +
        geom_point(
          data = df_pts,
          aes(x = ont, y = response, color = site),
          alpha = 0.6, size = 3.5
        ) +
        geom_line(
          data = df_pred,
          aes(x = x, y = predicted, color = group),
          linewidth = 1.4
        ) +
        geom_ribbon(
          data = df_pred,
          aes(x = x, ymin = conf.low, ymax = conf.high, fill = group),
          alpha = 0.15
        ) +
        facet_wrap(~ group) +
        scale_color_manual(values = site_col_used, drop = TRUE) +
        scale_fill_manual(values = site_col_used, drop = TRUE) +
        theme_bw(base_size = 22) +
        labs(
          title = species_labels[sp_code],
          subtitle = paste0(
            varname, " — FULL model (additive effects)",
            if (back_transform) paste0(" [fitted on ", resp_model, ", shown on raw scale]") else ""
          ),
          x = "Ontogeny",
          y = varname,
          color = "Site",
          fill  = "Site"
        )

      plot_list[[length(plot_list) + 1]] <- p
    }

    if (length(plot_list) == 0) {
      message("No FULL plot produced for ", varname)
      next
    }

    ggsave(
      filename = file.path(dir_full_plot, paste0("PLOT_FULL_", varname, ".png")),
      plot = cowplot::plot_grid(plotlist = plot_list, ncol = 2),
      width = 22, height = 14, dpi = 300
    )

    message("[OK] FULL plot saved for: ", varname)
  }
}
