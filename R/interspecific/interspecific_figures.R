# interspecific_figures.R ---------------------------------------------------------------

# ----------------------------------------------------------------------
# 4 : Annotation avec lettres de la significativité
# ----------------------------------------------------------------------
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

# ----------------------------------------------------------------------
# 4 : Création des graphiques boxplots
# ----------------------------------------------------------------------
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


# ----------------------------------------------------------------------
# 5: Tableau post-hoc (Tukey) sous forme d'objet gt
# ----------------------------------------------------------------------

make_posthoc_table <- function(mods) {
  
  # 1) Extraction + concaténation post-hoc pour chaque modèle
  posthoc_tbl <- do.call(rbind, lapply(names(mods), function(nm) {
    
    emm <- emmeans::emmeans(mods[[nm]], ~ species)
    pw  <- as.data.frame(pairs(emm, adjust = "tukey"))
    
    pw$var <- nm
    pw$sig <- pw$p.value < 0.05
    
    pw[, c("var", "contrast", "estimate", "SE", "df",
           "t.ratio", "p.value", "sig")]
  }))
  
  # 2) Mise en forme
  posthoc_tbl <- posthoc_tbl %>%
    mutate(
      estimate = round(estimate, 3),
      SE       = round(SE, 3),
      t.ratio  = round(t.ratio, 3),
      p.value  = signif(p.value, 3)
    )
  
  # 3) Création tableau GT final
  posthoc_gt <- posthoc_tbl %>%
    gt() %>%
    tab_header(
      title = md("**Contrastes post-hoc (Tukey)**"),
      subtitle = md("*Comparaisons entre espèces — modèles mixtes (REML)*")
    ) %>%
    cols_label(
      var      = "Variable",
      contrast = "Contraste",
      estimate = "Estimate",
      SE       = "SE",
      df       = "df",
      t.ratio  = "t-ratio",
      p.value  = "p (Tukey)",
      sig      = "Sig."
    ) %>%
    # p-values significatives en gras
    tab_style(
      style = cell_text(weight = "bold"),
      locations = cells_body(
        columns = p.value,
        rows = sig == TRUE
      )
    ) %>%
    # cacher la colonne interne "sig"
    cols_hide(columns = sig) %>%
    tab_options(
      table.font.size = px(14),
      heading.title.font.size = px(20),
      heading.subtitle.font.size = px(14),
      table.width = pct(100),
      column_labels.font.weight = "bold",
      data_row.padding = px(4)
    )
  
  return(posthoc_gt)
}
