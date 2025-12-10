# utils_analyse.R ---------------------------------------------------------------

# Modèle interspécifique --------------------------------------------------

# 1 : Récupération des datas .rds et filtre des outliers
prepare_from_global_model <- function(mod, response_name, transform = c("log", "none"),
                                      alpha = 0.005) {
  transform <- match.arg(transform)
  lower <- alpha / 2
  upper <- 1 - alpha / 2
  
  df_y <- stats::model.frame(mod)
  
  if (!response_name %in% names(df_y)) {
    stop("Variable ", response_name, " introuvable dans le model.frame.")
  }
  
  if (transform == "log") {
    n0 <- nrow(df_y)
    df_y <- df_y |>
      dplyr::filter(is.finite(.data[[response_name]]),
                    .data[[response_name]] > 0)
    n1 <- nrow(df_y)
    message("[", response_name, "] log-transform: ",
            n1, "/", n0, " lignes conservées (", n0 - n1, " exclues).")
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
  
  lower <- alpha / 2
  upper <- 1 - alpha / 2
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
  
  message("[", response_name, "] Nombre d'outliers DHARMa : ", length(out_ids))
  
  if (length(out_ids) > 0) {
    # On retire les lignes correspondant à ces outliers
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

# 2 : Annotation avec lettres de la significativité

make_letters_df <- function(model, factor_name = "species") {
  emm <- emmeans::emmeans(model, reformulate(factor_name))
  levs <- as.character(as.data.frame(emm)[[factor_name]])
  pw <- as.data.frame(pairs(emm, adjust = "tukey"))
  pw$A <- trimws(sub("\\s*-\\s*.*", "", pw$contrast))
  pw$B <- trimws(sub(".*-\\s*",     "", pw$contrast))
  pw <- subset(pw, A %in% levs & B %in% levs & !is.na(p.value))
  if (!nrow(pw)) {
    lc <- setNames(rep("a", length(levs)), levs)
  } else {
    pvec <- setNames(pw$p.value, paste0(pw$A, "-", pw$B))
    lc <- multcompView::multcompLetters(pvec, threshold = 0.05)$Letters
    lc <- lc[levs]; names(lc) <- levs
  }
  data.frame(species = factor(levs, levels = levs, ordered = TRUE),
             letters = unname(lc), stringsAsFactors = FALSE)
}

# 3 : Création des graphiques boxplots
make_plot <- function(nm, model, raw_df, letters_df, show_x_text = FALSE, show_y_text = TRUE) {
  raw_df <- switch(
    nm,
    "Density"             = transform(raw_df, response = exp(log_density)),
    "Young_modulus"       = transform(raw_df, response = exp(log_young_modulus)),
    "UTS"                 = transform(raw_df, response = exp(log_ultimate_tensile_strength)),
    "Maximal_deformation" = transform(raw_df, response = maximal_deformation / 100),
    raw_df
  )
  raw_df$species <- factor(as.character(raw_df$species),
                           levels = species_levels, ordered = TRUE)
  
  ymax_by_species <- tapply(raw_df$response, raw_df$species, max, na.rm = TRUE)
  rng  <- diff(range(raw_df$response, na.rm = TRUE))
  step <- if (is.finite(rng) && rng > 0) 0.06 * rng else 0.06 * max(raw_df$response, na.rm = TRUE)
  
  myletters_df <- letters_df
  myletters_df$species <- factor(as.character(myletters_df$species),
                                 levels = species_levels, ordered = TRUE)
  myletters_df$y <- ymax_by_species[as.character(myletters_df$species)] + step
  top_cap <- max(myletters_df$y, na.rm = TRUE) + 0.5 * step
  
  ggplot(raw_df, aes(x = species, y = response)) +
    geom_boxplot(width = 0.40, colour = "black", fill = NA,
                 outlier.shape = 16, linewidth = 0.6) +
    stat_summary(fun = mean, colour = "black", geom = "point",
                 shape = 18, size = 8) +
    geom_text(data = myletters_df, aes(x = species, y = y, label = letters),
              inherit.aes = FALSE, colour = "black", size = 12,
              fontface = "bold", vjust = 0) +
    labs(x = NULL, y = var_labels[[nm]]) +
    scale_x_discrete(
      limits = species_levels, drop = FALSE,
      labels = function(x) parse(text = species_labels_chr[x]),
      expand = expansion(add = 0.35)
    ) +
    scale_y_continuous(limits = c(0, top_cap), expand = expansion(mult = c(0.02, 0.12))) +
    coord_cartesian(ylim = c(NA, top_cap), clip = "off") +
    theme_classic(base_size = 30) +
    theme(
      legend.position = "none",
      axis.text.x  = if (show_x_text)
        element_text(size = 30, angle = 15, hjust = 0.5, vjust = 0.5)
      else
        element_blank(),
      axis.ticks.x = if (show_x_text) element_line() else element_blank(),
      axis.title.x = element_blank(),
      axis.text.y  = if (show_y_text)
        element_text(size = 35, family = "Courier")
      else
        element_blank(),
      axis.title.y = element_text(
        size   = 35,
        vjust  = 0.5,
        hjust  = 0.5,
        margin = margin(r = 50)
      ),
      plot.margin  = margin(t = 10, r = 50, b = 0, l = 20),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6)
    )
}
# Modèle intraspécifique --------------------------------------------------

# 1 : Formatage écriture scientifique
sci <- function(x) ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 2))


# 2 : Création de la variable ont (Ontogénie)
add_ont <- function(df_sp, sp_name) {
  
  if (sp_name == "paramaca") {
    
    df_sp %>%
      filter(!length_of_the_longest_rachis_m %in% c("NA", "NACC", "", " ")) %>%
      mutate(
        length_of_the_longest_rachis_m = case_when(
          length_of_the_longest_rachis_m == "NAP" ~ "0",
          TRUE ~ as.character(length_of_the_longest_rachis_m)
        ),
        length_of_the_longest_rachis_m = as.numeric(length_of_the_longest_rachis_m),
        ont = length_of_the_longest_rachis_m
      )
    
  } else {
    
    df_sp %>%
      filter(!height %in% c("NA", "NACC", "", " ")) %>%
      mutate(
        height = case_when(
          height == "NAP" ~ "0",
          TRUE ~ as.character(height)
        ),
        height = as.numeric(height),
        ont = height
      )
  }
}


# 3 : Appel et gestion des erreurs lmer et R² Nakagawa
safe_lmer <- function(formula, data, REML = FALSE, contrasts = NULL) {
  tryCatch(
    lmer(formula, data = data, REML = REML, contrasts = contrasts), # Code à exécuter
    error = function(e) NULL                                        # Code à exécuter si une erreur survient
  )
}

safe_r2 <- function(mod) {
  tryCatch({
    r2 <- performance::r2_nakagawa(mod)
    c(
      R2_marginal    = unname(r2$R2_marginal[1]),
      R2_conditional = unname(r2$R2_conditional[1])
    )
  }, error = function(e) c(R2_marginal = NA_real_, R2_conditional = NA_real_))
}


# 4 : Sélection des modèles via AIC + P-value + R² Nakagawa + table
analyze_model <- function(df_sp, sp_name, varname) {
  
  # ---- TEMPLATE STANDARD (ligne vide) ----
  empty_row <- tibble(
    species          = sp_name,
    variable         = varname,
    p_model_best     = NA_real_,
    AICc_null        = NA_real_,
    AICc_ontogeny    = NA_real_,
    AICc_site        = NA_real_,
    AICc_both        = NA_real_,
    AICc_full        = NA_real_,
    delta_null        = NA_real_,
    delta_ontogeny    = NA_real_,
    delta_site        = NA_real_,
    delta_both        = NA_real_,
    delta_full        = NA_real_,
    best_AICc_model  = NA_character_,
    modeled          = FALSE,
    R2m_best         = NA_real_,
    R2c_best         = NA_real_
  )
  
  if (!(varname %in% names(df_sp))) return(empty_row)
  
  df2 <- add_ont(df_sp, sp_name)
  if (nrow(df2) < 10) return(empty_row)
  
  # ---- Définition des modèles ----
  f_null     <- as.formula(paste0(varname, " ~ 1 + (1|base_id)"))
  f_ontogeny <- as.formula(paste0(varname, " ~ ont + (1|base_id)"))
  f_site     <- as.formula(paste0(varname, " ~ site + (1|base_id)"))
  f_both     <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
  f_full     <- as.formula(paste0(varname, " ~ site * ont + (1|base_id)"))
  
  # ---- Fit ML (AICc) ----
  m_null_ML     <- safe_lmer(f_null,     df2, REML = FALSE)
  m_ontogeny_ML <- safe_lmer(f_ontogeny, df2, REML = FALSE)
  m_site_ML     <- safe_lmer(f_site,     df2, REML = FALSE)
  m_both_ML     <- safe_lmer(f_both,     df2, REML = FALSE)
  m_full_ML     <- safe_lmer(f_full,     df2, REML = FALSE)
  
  mods <- list(
    null     = m_null_ML,
    ontogeny = m_ontogeny_ML,
    site     = m_site_ML,
    both     = m_both_ML,
    full     = m_full_ML
  )
  
  valid <- !vapply(mods, is.null, logical(1))
  aic_vec <- sapply(mods[valid], MuMIn::AICc)
  
  best_name <- names(which.min(aic_vec))
  delta_vec <- aic_vec - min(aic_vec)
  
  cat(sp_name, "-", varname)
  print(best_name)
  print(aic_vec)
  
  
  # ---- p-value du meilleur modèle (LRT) ----
  best_mod <- mods[[best_name]]
  
  ref_model <- switch(best_name,
                      "null"     = NULL,
                      "ontogeny" = m_null_ML,
                      "site"     = m_null_ML,
                      "both"     = m_null_ML,
                      "full"     = m_both_ML
  )
  
  p_model_best <- tryCatch({
    if (is.null(ref_model)) return(NA_real_)
    an <- anova(ref_model, best_mod, test = "Chisq")
    an$`Pr(>Chisq)`[2]
  }, error = function(e) NA_real_)
  
  # ---- R² du meilleur modèle ----
  r2_best <- safe_r2(best_mod)
  
  # ---- Diagnostics DHARMa ----
  if (!is.null(best_mod)) {
    res_dh <- tryCatch(simulateResiduals(best_mod, n = 1000), error = function(e) NULL)
    
    if (!is.null(res_dh)) {
      diag_txt <- capture.output({
        cat("Diagnostics DHARMa pour", sp_name, "-", varname,
            "| modèle sélectionné :", best_name, "\n\n")
        print(summary(best_mod))
        cat("\n--- Tests DHARMa ---\n")
        print(testDispersion(res_dh))
        print(testUniformity(res_dh))
        print(testResiduals(res_dh))
      })
      
      writeLines(
        diag_txt,
        file.path(diag_model_dir,
                  paste0("DHARMa_", sp_name, "_", varname, "_", best_name, ".txt"))
      )
    }
  }
  
  # ---- Tibble ----
  tibble(
    species          = sp_name,
    variable         = varname,
    p_model_best     = p_model_best,
    
    AICc_null        = if ("null"     %in% names(aic_vec)) aic_vec["null"]     else NA_real_,
    AICc_ontogeny    = if ("ontogeny" %in% names(aic_vec)) aic_vec["ontogeny"] else NA_real_,
    AICc_site        = if ("site"     %in% names(aic_vec)) aic_vec["site"]     else NA_real_,
    AICc_both        = if ("both"     %in% names(aic_vec)) aic_vec["both"]     else NA_real_,
    AICc_full        = if ("full"     %in% names(aic_vec)) aic_vec["full"]     else NA_real_,
    
    delta_null       = if ("null"     %in% names(delta_vec)) delta_vec["null"]     else NA_real_,
    delta_ontogeny   = if ("ontogeny" %in% names(delta_vec)) delta_vec["ontogeny"] else NA_real_,
    delta_site       = if ("site"     %in% names(delta_vec)) delta_vec["site"]     else NA_real_,
    delta_both       = if ("both"     %in% names(delta_vec)) delta_vec["both"]     else NA_real_,
    delta_full       = if ("full"     %in% names(delta_vec)) delta_vec["full"]     else NA_real_,
    
    best_AICc_model  = best_name,
    modeled          = TRUE,
    R2m_best         = r2_best["R2_marginal"],
    R2c_best         = r2_best["R2_conditional"]
  )
  
}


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


