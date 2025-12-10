# utils_analyse.R ---------------------------------------------------------------


# 5 : CLD + CONTRASTS
run_cld_contrasts <- function(df_all_species, variables, results, add_ont, species_labels, diag_out) {
  
  cld_all <- list()
  contrast_all <- list()
  
  for (varname in variables) {
    
    df_var <- df_all_species %>%
      filter(!is.na(.data[[varname]]))
    
    if (nrow(df_var) == 0) next
    
    for (sp_code in unique(df_var$species)) {
      
      # Données pour cette espèce
      df_sp_raw <- df_var %>% filter(species == sp_code)
      
      df_sp <- add_ont(df_sp_raw, sp_code) %>%
        filter(!is.na(.data[[varname]]), !is.na(ont))
      
      if (nrow(df_sp) < 10) next
      
      # Meilleur modèle AICc
      res_row <- results %>%
        filter(species == sp_code, variable == varname)
      
      if (nrow(res_row) == 0) next
      
      best_mod <- res_row$best_AICc_model[1]
      p_global <- res_row$p_model_best[1]
      
      # Post hoc uniquement si effet site
      if (!(best_mod %in% c("site", "both", "full"))) next
      
      # Formule REML
      f_use <- switch(
        best_mod,
        site = as.formula(paste0(varname, " ~ site + (1|base_id)")),
        both = as.formula(paste0(varname, " ~ site + ont + (1|base_id)")),
        full = as.formula(paste0(varname, " ~ site * ont + (1|base_id)"))
      )
      
      # Fit modèle
      m <- tryCatch(lmer(f_use, df_sp, REML = TRUE), error = function(e) NULL)
      if (is.null(m)) {
        message("Échec du modèle pour l'espèce ", sp_code, " et la variable ", varname)
        next
      }
      
      # EMMeans
      em <- tryCatch(emmeans(m, ~ site), error = function(e) NULL)
      if (is.null(em)) {
        message("Échec du modèle pour l'espèce ", sp_code, " et la variable ", varname)
        next
      }
      
      # -----------------------------
      # CLD
      # -----------------------------
      cld_df <- as.data.frame(cld(em, Letters = letters))
      cld_df$.group <- gsub(" ", "", cld_df$.group)
      cld_df$species_code <- sp_code
      cld_df$variable     <- varname
      cld_df$p_global_LRT <- p_global
      cld_df$best_model   <- best_mod
      cat("cld_df : ", paste(names(cld_df), collapse = ", "), "\n")
      
      cld_all[[length(cld_all) + 1]] <- cld_df
      cat("cld_all : ", paste(names(cld_all), collapse = ", "), "\n")
      
      
      # -----------------------------
      # CONTRASTS
      # -----------------------------
      cont <- contrast(em, method = "pairwise", adjust = "tukey")
      cont_df <- as.data.frame(cont)
      
      cont_df$species_code <- sp_code
      cont_df$variable     <- varname
      cont_df$p_global_LRT <- p_global
      cont_df$best_model   <- best_mod
      cat("cont_df : ", paste(names(cont_df), collapse = ", "), "\n")
      
      contrast_all[[length(contrast_all) + 1]] <- cont_df
      cat("contrast_all : ", paste(names(contrast_all), collapse = ", "), "\n")
      
    }
  }
  
  # Fusion
  cld_final <- bind_rows(cld_all)
  contrast_final <- bind_rows(contrast_all)
  
  # Ajouter labels
  species_map <- tibble(
    species_code = names(species_labels),
    species = species_labels
  )
  
  # Correction pour species.x / species.y ---
  cld_final <- left_join(cld_final, species_map, by = "species_code")
  contrast_final <- left_join(contrast_final, species_map, by = "species_code")

  
  # Sauvegardes
  out_dir <- file.path(diag_out, "model_tests")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  write_csv(cld_final, file.path(out_dir, "CLD_ALLVARS.csv"))
  write_csv(contrast_final, file.path(out_dir, "CONTRASTS_ALLVARS.csv"))
  
  message("\n📄 Lettres CLD et contrastes enregistrés.\n")
  
  return(list(cld = cld_final, contrasts = contrast_final))
}

# 6 : Nettoyer et formater la table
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

# 7 : Construire le tableau GT
make_gt_contrast_table <- function(df, diag_out) {
  
  table_gt <- df %>%
    gt() %>%
    tab_header(
      title = md("**Contrastes post-hoc (Tukey) entre sites — Modèles mixtes (REML)**")
    ) %>%
    cols_label(
      species      = "Espèce",
      variable     = "Variable",
      contrast     = "Contraste (site1 – site2)",
      estimate     = "Estimate",
      SE           = "SE",
      df           = "df",
      t.ratio      = "t-ratio",
      p.value      = "p (Tukey)",
      p_global_LRT = "p globale (LRT)",
      best_model   = "Modèle retenu"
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
      columns = c(estimate, SE, df, t.ratio, p.value, p_global_LRT)
    ) %>%
    # Mise en rouge des p-values < 0.05
    tab_style(
      style = list(
        cell_text(color = "red", weight = "bold")
      ),
      locations = cells_body(
        columns = p.value,
        rows = as.numeric(gsub("<1e-4", "0.00001", p.value)) < 0.05
      )
    )
  
  # Export
  out_path <- file.path(diag_out, "model_tests", "TABLE_PAIRWISE_CONTRASTS.png")
  gtsave(table_gt, out_path)
  
  message("✅ Table de contrastes enregistrée : ", out_path)
  
  return(table_gt)
}


# 7 : Boxplot pour chaque variable
plot_boxplots_site <- function(df_all_species, variables, model_map,
                               cld_final, species_labels, diag_out) {
  
  dir_site <- file.path(diag_out, "model_tests", "BOXPLOTS_SITE")
  dir.create(dir_site, recursive = TRUE, showWarnings = FALSE)
  
  for (varname in variables) {
    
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
      facet_wrap(~species, scales = "free_y") +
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
        title = paste("BOXPLOT — modèle SITE —", varname),
        x = "Site",
        y = varname
      )
    
    ggsave(
      file.path(dir_site, paste0("BOXPLOT_SITE_", varname, ".png")),
      p, width = 22, height = 14, dpi = 300
    )
  }
}


