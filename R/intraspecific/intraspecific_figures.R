# intraspecific_figures.R ---------------------------------------------------------------

# ----------------------------------------------------------------------
# 7 : CLD + CONTRASTS
# ----------------------------------------------------------------------
run_cld_contrasts <- function(df_all_species, responses, results, add_ont, species_labels, diag_model_dir) {
  
  cld_all <- list()
  contrast_all <- list()
  
  for (varname in responses) {
    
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
        full = as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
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
  out_dir <- file.path(diag_model_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  write_csv(cld_final, file.path(out_dir, "CLD_ALLVARS.csv"))
  write_csv(contrast_final, file.path(out_dir, "CONTRASTS_ALLVARS.csv"))
  
  message("\n📄 Lettres CLD et contrastes enregistrés.\n")
  
  return(list(cld = cld_final, contrasts = contrast_final))
}

# Nettoyer et formater la table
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
# 8 : Construire le tableau GT avec étoiles
# ----------------------------------------------------------------------
make_gt_contrast_table <- function(df, diag_model_dir, name) {
  
  # --- Conversion p-values et ajout étoiles ---
  df <- df %>%
    mutate(
      p.value_raw = p.value,  # sauvegarde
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
      p.value_star,   # On utilise cette colonne dans GT
      best_model
    )
  
  # --- Construction GT ---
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
      p.value_star = "p (Tukey)",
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
      columns = c(estimate, SE, df, t.ratio)
    )
  
  # --- Export PNG ---
  out_path <- file.path(diag_model_dir, name)
  gtsave(table_gt, out_path)
  message("✅ Table de contrastes enregistrée : ", out_path)
  
  return(table_gt)
}

# ----------------------------------------------------------------------
# 8 : Boxplot pour chaque variable
# ----------------------------------------------------------------------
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

# ----------------------------------------------------------------------
# 9 : Graphique modèle ontogeny
# ----------------------------------------------------------------------

# 1 — MODELE ONTOGENY (pente unique)

plot_ontogeny <- function(results, responses, species_labels,
                          diag_model_dir, my_list, site_colors) {
  
  dir_ont_plot <- file.path(diag_model_dir, "PLOTS_ONT")
  dir.create(dir_ont_plot, recursive = TRUE, showWarnings = FALSE)
  
  for (varname in responses) {
    
    # Sélectionner les espèces pour lesquelles le "best model" est ontogeny
    sp_sel <- results %>%
      filter(variable == varname, best_AICc_model == "ontogeny") %>%
      pull(species) %>%
      unique()
    
    if (length(sp_sel) == 0) {
      message("⛔ Aucune espèce ONTOGENY pour : ", varname)
      next
    }
    
    message("\n📌 Tracé ONTOGENY : ", varname, " — Espèces : ", paste(sp_sel, collapse = ", "))
    
    plot_list <- list()
    
    for (sp_code in sp_sel) {
      
      # Vérifier que les données existent
      if (!sp_code %in% names(my_list)) {
        message("⚠ Données introuvables pour espèce : ", sp_code)
        next
      }
      
      # Ajouter la colonne ontogeny
      df_sp2 <- tryCatch(add_ont(my_list[[sp_code]], sp_code), error = function(e) NULL)
      if (is.null(df_sp2)) {
        message("⚠ Erreur add_ont() pour ", sp_code); next
      }
      
      df_sp2 <- df_sp2 %>% filter(!is.na(.data[[varname]]), !is.na(ont))
      if (nrow(df_sp2) < 10) {
        message("⚠ Trop peu de données ONTOGENY pour ", sp_code)
        next
      }
      
      # Modèle LMM
      f_use <- as.formula(paste0(varname, " ~ ont + (1|base_id)"))
      m <- tryCatch(lmer(f_use, df_sp2, REML = TRUE), error = function(e) NULL)
      if (is.null(m)) {
        message("⚠ Modèle LMM échoué pour ", sp_code)
        next
      }
      
      # Prédictions
      pred <- ggpredict(m, terms = "ont")
      df_pred <- as.data.frame(pred)
      df_pts  <- df_sp2 %>% mutate(response = .data[[varname]])
      
      # Palette de sites utilisée réellement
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
          subtitle = paste(varname, "— Modèle ONTOGENY (pente unique)"),
          x = "Ontogénie",
          y = varname,
          color = "Site"
        )
      
      plot_list[[length(plot_list) + 1]] <- p
    }
    
    # Si aucun plot généré → on passe
    if (length(plot_list) == 0) {
      message("⛔ Aucun graphique ONTOGENY généré pour ", varname)
      next
    }
    
    # Sauvegarde
    ggsave(
      filename = file.path(dir_ont_plot, paste0("PLOT_ONT_", varname, ".png")),
      plot = cowplot::plot_grid(plotlist = plot_list, ncol = 2),
      width = 22, height = 14, dpi = 300
    )
    
    message("✅ Graphique ONTOGENY enregistré pour : ", varname)
  }
}

# ----------------------------------------------------------------------
# 10 : Graphique modèle full
# ----------------------------------------------------------------------

plot_full <- function(results, responses, species_labels,
                      diag_model_dir, my_list, site_colors) {
  
  dir_full_plot <- file.path(diag_model_dir, "PLOTS_FULL")
  dir.create(dir_full_plot, recursive = TRUE, showWarnings = FALSE)
  
  for (varname in responses) {
    
    # Espèces où le meilleur modèle = BOTH (site + ontogénie additifs)
    sp_sel <- results %>%
      filter(variable == varname, best_AICc_model == "full") %>%
      pull(species) %>%
      unique()
    
    if (length(sp_sel) == 0) {
      message("⛔ Aucune espèce  FULL pour : ", varname)
      next
    }
    
    message("\n📌 Tracé FULL  : ", varname, " — Espèces : ", paste(sp_sel, collapse = ", "))
    
    plot_list <- list()
    
    for (sp_code in sp_sel) {
      
      # Vérification des données
      if (!sp_code %in% names(my_list)) {
        message("⚠ Données introuvables pour espèce : ", sp_code)
        next
      }
      
      # Ajouter la colonne ontogeny
      df_sp2 <- tryCatch(add_ont(my_list[[sp_code]], sp_code), error = function(e) NULL)
      if (is.null(df_sp2)) {
        message("⚠ Erreur add_ont() pour ", sp_code)
        next
      }
      
      df_sp2 <- df_sp2 %>% 
        filter(!is.na(.data[[varname]]), !is.na(ont)) %>% 
        droplevels()
      
      if (nrow(df_sp2) < 10) {
        message("⚠ Trop peu de données Full pour ", sp_code)
        next
      }
      
      # Modèle Full
      f_use <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
      m <- tryCatch(lmer(f_use, df_sp2, REML = TRUE), error = function(e) NULL)
      if (is.null(m)) {
        message("⚠ Modèle LMM échoué pour ", sp_code)
        next
      }
      
      # Prédictions
      pred <- ggpredict(m, terms = c("ont", "site"))
      df_pred <- as.data.frame(pred)
      df_pts  <- df_sp2 %>% mutate(response = .data[[varname]])
      
      # Palette : garder seulement les sites réellement présents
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
          subtitle = paste(varname, "— Modèle FULL (effets additifs)"),
          x = "Ontogénie",
          y = varname,
          color = "Site",
          fill  = "Site"
        )
      
      plot_list[[length(plot_list) + 1]] <- p
    }
    
    # Vérifier qu'au moins un graphique est produit
    if (length(plot_list) == 0) {
      message("⛔ Aucun graphique BOTH généré pour ", varname)
      next
    }
    
    # Export PNG
    ggsave(
      filename = file.path(dir_full_plot, paste0("PLOT_FULL_", varname, ".png")),
      plot = cowplot::plot_grid(plotlist = plot_list, ncol = 2),
      width = 22, height = 14, dpi = 300
    )
    
    message("✅ Graphique FULL enregistré pour : ", varname)
  }
}

# # ----------------------------------------------------------------------
# # 11 : Graphique modèle full
# # ----------------------------------------------------------------------
# 
# plot_full <- function(results, responses, species_labels,
#                       diag_model_dir, my_list, site_colors) {
#   
#   dir_full_plot <- file.path(diag_model_dir, "PLOTS_FULL")
#   dir.create(dir_full_plot, recursive = TRUE, showWarnings = FALSE)
#   
#   for (varname in responses) {
#     
#     # Sélectionner les espèces dont le meilleur modèle = FULL (interaction site × ont)
#     sp_sel <- results %>%
#       filter(variable == varname, best_AICc_model == "full") %>%
#       pull(species) %>%
#       unique()
#     
#     if (length(sp_sel) == 0) {
#       message("⛔ Aucune espèce FULL pour : ", varname)
#       next
#     }
#     
#     message("\n📌 Tracé FULL : ", varname, 
#             " — Espèces : ", paste(sp_sel, collapse = ", "))
#     
#     plot_list <- list()
#     
#     for (sp_code in sp_sel) {
#       
#       # Vérifier la présence des données de l'espèce
#       if (!sp_code %in% names(my_list)) {
#         message("⚠ Données introuvables pour espèce : ", sp_code)
#         next
#       }
#       
#       # Ajouter colonne ontogeny
#       df_sp2 <- tryCatch(add_ont(my_list[[sp_code]], sp_code), error = function(e) NULL)
#       if (is.null(df_sp2)) {
#         message("⚠ Erreur add_ont() pour ", sp_code)
#         next
#       }
#       
#       df_sp2 <- df_sp2 %>%
#         filter(!is.na(.data[[varname]]), !is.na(ont)) %>%
#         droplevels()
#       
#       if (nrow(df_sp2) < 10) {
#         message("⚠ Trop peu de données FULL pour ", sp_code)
#         next
#       }
#       
#       # Modèle FULL : interaction site × ontogeny
#       f_use <- as.formula(paste0(varname, " ~ site * ont + (1|base_id)"))
#       m <- tryCatch(lmer(f_use, df_sp2, REML = TRUE), error = function(e) NULL)
#       if (is.null(m)) {
#         message("⚠ Modèle FULL échoué pour ", sp_code)
#         next
#       }
#       
#       # Prédictions
#       pred <- tryCatch(ggpredict(m, terms = c("ont", "site")), error = function(e) NULL)
#       if (is.null(pred)) {
#         message("⚠ Prédiction ggpredict() impossible pour ", sp_code)
#         next
#       }
#       
#       df_pred <- as.data.frame(pred)
#       df_pts  <- df_sp2 %>% mutate(response = .data[[varname]])
#       
#       # Ajuster la palette aux sites réellement observés
#       sites_used <- unique(df_pts$site)
#       site_col_used <- site_colors[names(site_colors) %in% sites_used]
#       
#       # === PLOT FULL (sans facet) ===
#       p <- ggplot() +
#         
#         # POINTS AVEC JITTER
#         geom_point(
#           data = df_pts,
#           aes(x = ont, y = response, color = site),
#           alpha = 0.6, size = 3.7,
#           position = position_jitter(width = 0.05, height = 0)
#         ) +
#         
#         # LIGNES DE PRÉDICTION (couleurs par groupe/site)
#         geom_line(
#           data = df_pred,
#           aes(x = x, y = predicted, color = group),
#           linewidth = 1.4
#         ) +
#         
#         # BANDES DE CONFIANCE
#         geom_ribbon(
#           data = df_pred,
#           aes(x = x, ymin = conf.low, ymax = conf.high, fill = group),
#           alpha = 0.15
#         ) +
#         
#         scale_color_manual(values = site_col_used, drop = TRUE) +
#         scale_fill_manual(values = site_col_used, drop = TRUE) +
#         
#         theme_bw(base_size = 22) +
#         theme(
#           legend.position = "bottom"
#         ) +
#         
#         labs(
#           title = species_labels[sp_code],
#           subtitle = paste(varname, "— Modèle FULL (interaction site × ont)"),
#           x = "Ontogénie",
#           y = varname,
#           color = "Site",
#           fill  = "Site"
#         )
#       
#       plot_list[[length(plot_list) + 1]] <- p
#     }
#     
#     # Vérifier si au moins un graphique a été produit
#     if (length(plot_list) == 0) {
#       message("⛔ Aucun graphique FULL généré pour ", varname)
#       next
#     }
#     
#     # Export PNG
#     ggsave(
#       filename = file.path(dir_full_plot, paste0("PLOT_FULL_", varname, ".png")),
#       plot = cowplot::plot_grid(plotlist = plot_list, ncol = 2),
#       width = 22, height = 14, dpi = 300
#     )
#     
#     message("✅ Graphique FULL enregistré pour : ", varname)
#   }
#   
#   message("\n🎉 Graphiques FULL (interaction complète) générés avec succès.\n")
# }
