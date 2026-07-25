# ============================================================================
# interspecific_figures.R
# ----------------------------------------------------------------------------
# Author : Paul Cathelineau
# ROLE   : Figure & table helper functions.
#          Library sourced by main_interspecific.R (PARTS 4 to 8).
# PROVIDES
#   make_letters_df()                 Tukey compact-letter groupings (emmeans)
#   make_plot()                       stacked boxplot panel per trait
#   make_posthoc_table()              pairwise Tukey contrasts (gt table)
#   make_global_density_plot()        pooled distribution of the 4 traits
#   make_species_ridgeline_plot_v2()  per-species ridgelines + custom legend
#   make_pca_plot() / make_lda_plot() PCA biplot / LDA scores + confusion matrix
#   save_individual_plots()           one standalone PNG per trait
#   Also defines the shared species palette, labels and levels.
# CONVENTIONS : English (British), density in kg/m3, sp. X excluded throughout.
# REQUIRES : ggplot2, emmeans, multcompView, gt, ggridges, ggrepel, cowplot,
#            scales, purrr, dplyr, tibble.
# ============================================================================

# ── Species palette & labels (5 species, sp. X excluded) ─────────────────────

species_pal <- c(
  bataua     = "#FFD84D",
  bacaba     = "#3CB371",
  oleracea   = "#66B2FF",
  paramaca   = "orange",
  sciophilum = "purple"
)

species_labels_chr <- c(
  bataua     = "italic(Oenocarpus)~italic(bataua)",
  bacaba     = "italic(Oenocarpus)~italic(bacaba)",
  oleracea   = "italic(Euterpe)~italic(oleracea)",
  paramaca   = "italic(Astrocaryum)~italic(paramaca)",
  sciophilum = "italic(Astrocaryum)~italic(sciophilum)"
)

species_levels <- names(species_labels_chr)

var_labels <- c(
  Young_modulus       = "Ey (MPa)",
  UTS                 = "UTS (MPa)",
  maximum_strain = "MD (%)",
  Density             = expression(paste("Density (kg m"^{-3}, ")")),
  Specific_modulus    = expression(paste(E[sp], " (MPa·m"^3, " kg"^{-1}, ")"))
)

# ------------------------------------------------------------------------------
# 1 : Tukey significance letters (emmeans)
# ------------------------------------------------------------------------------

make_letters_df <- function(model, factor_name = "species") {
  emm  <- emmeans::emmeans(model, reformulate(factor_name))
  levs <- as.character(as.data.frame(emm)[[factor_name]])
  levs <- levs[levs %in% species_levels]

  pw <- as.data.frame(pairs(emm, adjust = "tukey"))
  pw$A <- trimws(sub("\\s*-\\s*.*", "", pw$contrast))
  pw$B <- trimws(sub(".*-\\s*",     "", pw$contrast))
  pw   <- subset(pw, A %in% levs & B %in% levs & !is.na(p.value))

  if (!nrow(pw)) {
    lc <- setNames(rep("a", length(levs)), levs)
  } else {
    pvec <- setNames(pw$p.value, paste0(pw$A, "-", pw$B))
    lc   <- multcompView::multcompLetters(pvec, threshold = 0.05)$Letters
    lc   <- lc[levs]; names(lc) <- levs
  }

  data.frame(
    species = factor(levs, levels = species_levels, ordered = TRUE),
    letters = unname(lc),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------------------
# 2 : Stacked boxplots (one panel per variable, shared x-axis)
# ------------------------------------------------------------------------------

make_plot <- function(nm, model, raw_df, letters_df,
                      show_x_text = FALSE, show_y_text = TRUE) {

  raw_df <- switch(
    nm,
    "Density"             = transform(raw_df, response = exp(log_density)),
    "Young_modulus"       = transform(raw_df, response = exp(log_young_modulus)),
    "UTS"                 = transform(raw_df, response = exp(log_ultimate_tensile_strength)),
    "maximum_strain" = transform(raw_df, response = maximum_strain / 100),
    "Specific_modulus"    = transform(raw_df, response = specific_modulus),
    raw_df
  )

  raw_df <- raw_df[as.character(raw_df$species) %in% species_levels, ]
  raw_df$species <- factor(as.character(raw_df$species),
                           levels = species_levels, ordered = TRUE)

  ymax_by_species <- tapply(raw_df$response, raw_df$species, max, na.rm = TRUE)
  rng  <- diff(range(raw_df$response, na.rm = TRUE))
  step <- if (is.finite(rng) && rng > 0) 0.06 * rng
  else 0.06 * max(raw_df$response, na.rm = TRUE)

  myletters_df <- letters_df
  myletters_df$species <- factor(as.character(myletters_df$species),
                                 levels = species_levels, ordered = TRUE)
  myletters_df$y <- ymax_by_species[as.character(myletters_df$species)] + step
  top_cap <- max(myletters_df$y, na.rm = TRUE) + 0.5 * step

  ggplot(raw_df, aes(x = species, y = response, colour = species, fill = species)) +

    geom_boxplot(width = 0.40, fill = NA, outlier.shape = 16, linewidth = 0.6) +

    stat_summary(fun = mean, geom = "point", shape = 18,
                 size = 8, colour = "black") +

    geom_text(
      data        = myletters_df,
      aes(x = species, y = y, label = letters, colour = species),
      inherit.aes = FALSE, size = 12, fontface = "bold", vjust = 0
    ) +

    scale_colour_manual(values = species_pal, breaks = species_levels) +
    scale_fill_manual(  values = species_pal, breaks = species_levels) +

    labs(x = NULL, y = var_labels[[nm]]) +

    scale_x_discrete(
      limits = species_levels, drop = FALSE,
      labels = function(x) parse(text = species_labels_chr[x]),
      expand = expansion(add = 0.35)
    ) +
    scale_y_continuous(
      limits = c(0, top_cap),
      expand = expansion(mult = c(0.02, 0.12))
    ) +
    coord_cartesian(ylim = c(NA, top_cap), clip = "off") +

    theme_classic(base_size = 30) +
    theme(
      legend.position = "none",
      axis.text.x  = if (show_x_text)
        element_text(size = 30, angle = 15, hjust = 0.5, vjust = 0.5)
      else element_blank(),
      axis.ticks.x = if (show_x_text) element_line() else element_blank(),
      axis.title.x = element_blank(),
      axis.text.y  = if (show_y_text)
        element_text(size = 35, family = "Courier") else element_blank(),
      axis.title.y = element_text(size = 35, vjust = 0.5, hjust = 0.5,
                                  margin = margin(r = 50)),
      plot.margin  = margin(t = 10, r = 50, b = 0, l = 20),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6)
    )
}

# ------------------------------------------------------------------------------
# 3 : Post-hoc Tukey table (gt object)
# ------------------------------------------------------------------------------

make_posthoc_table <- function(mods) {

  emm_opts_backup <- emmeans::get_emm_option("pbkrtest.limit")
  emmeans::emm_options(pbkrtest.limit = 1e6, lmerTest.limit = 1e6)
  on.exit(emmeans::emm_options(pbkrtest.limit = emm_opts_backup), add = TRUE)

  posthoc_tbl <- do.call(rbind, lapply(names(mods), function(nm) {

    emm <- emmeans::emmeans(mods[[nm]], ~ species)
    pw  <- as.data.frame(pairs(emm, adjust = "tukey"))

    pw <- pw[!grepl("sp\\. X|sp\\.X|rodriguesii", pw$contrast, ignore.case = TRUE), ]

    pw$var <- nm
    pw$sig <- pw$p.value < 0.05

    if ("df" %in% names(pw)) {
      pw <- pw[, c("var", "contrast", "estimate", "SE", "df", "t.ratio", "p.value", "sig")]
    } else {
      pw$df <- NA_real_
      pw    <- pw[, c("var", "contrast", "estimate", "SE", "df", "t.ratio", "p.value", "sig")]
    }
    pw
  }))

  posthoc_tbl <- posthoc_tbl %>%
    mutate(
      estimate = round(estimate, 3),
      SE       = round(SE, 3),
      df       = ifelse(is.na(df), "—", as.character(round(df, 1))),
      t.ratio  = round(t.ratio, 3),
      p.value  = signif(p.value, 3)
    )

  posthoc_tbl %>%
    gt() %>%
    tab_header(
      title    = md("**Post-hoc contrasts (Tukey)**"),
      subtitle = md("*Pairwise comparisons between species — linear mixed models (REML)*")
    ) %>%
    cols_label(
      var      = "Variable",
      contrast = "Contrast",
      estimate = "Estimate",
      SE       = "SE",
      df       = "df",
      t.ratio  = "t-ratio",
      p.value  = "p (Tukey)",
      sig      = "Sig."
    ) %>%
    tab_style(
      style     = cell_text(weight = "bold"),
      locations = cells_body(columns = p.value, rows = sig == TRUE)
    ) %>%
    cols_hide(columns = sig) %>%
    tab_options(
      table.font.size            = px(14),
      heading.title.font.size    = px(20),
      heading.subtitle.font.size = px(14),
      table.width                = pct(100),
      column_labels.font.weight  = "bold",
      data_row.padding           = px(4)
    )
}

# ------------------------------------------------------------------------------
# 4 : Global distribution plot (all species pooled)
# ------------------------------------------------------------------------------

make_global_density_plot <- function(df) {

  df_plot <- df

  plot_vars <- list(
    list(var = "young_modulus",              label = "Young's modulus — Ey (MPa)"),
    list(var = "ultimate_tensile_strength",  label = "Ultimate tensile strength — UTS (MPa)"),
    list(var = "maximum_strain",        label = "maximum strain — MD (%)"),
    list(var = "density",                    label = "Density (kg m⁻³)")
  )

  long_df <- purrr::map_df(plot_vars, function(v) {
    vals <- df_plot[[v$var]]
    vals <- vals[is.finite(vals)]
    if (length(vals) < 3) return(NULL)
    data.frame(variable = v$label, value = vals, stringsAsFactors = FALSE)
  })

  long_df$variable <- factor(long_df$variable,
                             levels = purrr::map_chr(plot_vars, "label"))

  stats_df <- long_df %>%
    group_by(variable) %>%
    summarise(
      mean_val   = mean(value,   na.rm = TRUE),
      median_val = median(value, na.rm = TRUE),
      sd_val     = sd(value,     na.rm = TRUE),
      n          = n(), .groups = "drop"
    )

  ggplot(long_df, aes(x = value)) +
    geom_density(aes(y = after_stat(density)),
                 fill = "#4A90D9", colour = "#1A5FA8",
                 alpha = 0.35, linewidth = 1.2, bw = "nrd0") +
    geom_rug(colour = "#1A5FA8", alpha = 0.4, linewidth = 0.4,
             length = unit(0.03, "npc")) +
    geom_vline(data = stats_df, aes(xintercept = median_val),
               colour = "#E85D24", linetype = "dashed", linewidth = 1.0) +
    geom_vline(data = stats_df, aes(xintercept = mean_val),
               colour = "#2ECC71", linetype = "dotdash", linewidth = 1.0) +
    geom_text(
      data = stats_df,
      aes(x = Inf, y = Inf,
          label = paste0("n = ", n, "\nMean = ", round(mean_val, 2),
                         "\nSD  = ", round(sd_val, 2))),
      hjust = 1.05, vjust = 1.1, size = 5,
      family = "Courier", colour = "grey30", inherit.aes = FALSE
    ) +
    facet_wrap(~ variable, scales = "free", ncol = 2) +
    labs(x = NULL, y = "Probability density",
         title    = "Distribution of mechanical properties",
         subtitle = "All species pooled — dashed red line = median, green = mean",
         caption  = "Kernel density estimate (bw = nrd0)") +
    theme_classic(base_size = 22) +
    theme(
      strip.text       = element_text(size = 18, face = "bold"),
      strip.background = element_rect(fill = "grey95", colour = "grey70"),
      axis.title.y     = element_text(size = 20, margin = margin(r = 15)),
      axis.text        = element_text(size = 16, family = "Courier"),
      plot.title       = element_text(size = 24, face = "bold"),
      plot.subtitle    = element_text(size = 16, colour = "grey40"),
      plot.caption     = element_text(size = 13, colour = "grey50", hjust = 0),
      panel.border     = element_rect(colour = "grey60", fill = NA, linewidth = 0.5),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
      plot.margin      = margin(t = 10, r = 20, b = 10, l = 10)
    )
}

# ------------------------------------------------------------------------------
# 5 : Per-species ridgeline plot (5 panels + custom legend in the empty cell)
#
#   - one independent ggplot panel per variable, assembled with cowplot
#     (2 columns x 3 rows) so the 6th cell can be controlled precisely
#   - y-axis (species names) removed on every panel: redundant with the
#     colour legend
#   - legend (species colours + red line = global mean) built by hand and
#     placed in the empty bottom-right cell
#   - Tukey letters enlarged, with a white halo to stay readable on the
#     coloured ridges
#
# Requires: ggridges, ggrepel, cowplot
# Reuses  : species_pal, species_labels_chr, species_levels
# ------------------------------------------------------------------------------

library(ggridges)
library(cowplot)

make_species_ridgeline_plot_v2 <- function(df, letters_list,
                                           quantile_letter = 0.90,
                                           letter_size = 14) {

  # ── 1. Prepare the variables -------------------------------------------------

  df_plot <- df

  plot_vars <- list(
    list(var = "young_modulus",              label_x = "Ey (MPa)",
         title = "Young's modulus — Ey (MPa)",            model = "Young_modulus"),
    list(var = "ultimate_tensile_strength",  label_x = "UTS (MPa)",
         title = "Ultimate tensile strength — UTS (MPa)", model = "UTS"),
    list(var = "maximum_strain",        label_x = "εmax (%)",
         title = "Maximum strain — εmax (%)", model = "maximum_strain"),
    list(var = "density",                    label_x = "Density (kg m⁻³)",
         title = "Density — ρ (kg m⁻³)",       model = "Density"),
    list(var = "specific_modulus",           label_x = "E’ (MPa·m³ kg⁻¹)",
         title = "Specific modulus — E’ (MPa·m³ kg⁻¹)", model = "Specific_modulus")
  )

  species_order <- rev(species_levels)   # bataua at the top of the ridge

  # ── 2. Tukey letters: shared lookup ------------------------------------------

  variable_lookup <- tibble::tibble(
    model_name = purrr::map_chr(plot_vars, "model"),
    variable   = purrr::map_chr(plot_vars, "title")
  )

  letters_all <- purrr::imap_dfr(letters_list, function(x, nm) {
    x %>% dplyr::mutate(model_name = nm)
  }) %>%
    dplyr::mutate(species = factor(as.character(species), levels = species_order)) %>%
    dplyr::left_join(variable_lookup, by = "model_name") %>%
    dplyr::filter(!is.na(variable), !is.na(species), !is.na(letters))

  # ── 3. Build one panel per variable ------------------------------------------

  panels <- purrr::map(plot_vars, function(v) {

    if (!v$var %in% names(df_plot)) {
      warning("Variable missing from the dataset: ", v$var)
      return(NULL)
    }

    sub <- df_plot[, c("species", v$var), drop = FALSE]
    names(sub)[2] <- "value"
    sub$value <- as.numeric(sub$value)
    sub <- sub[is.finite(sub$value) & !is.na(sub$species) &
                 as.character(sub$species) %in% species_levels, , drop = FALSE]
    sub$species <- factor(as.character(sub$species), levels = species_order)

    mean_val <- mean(sub$value, na.rm = TRUE)

    quant_df <- sub %>%
      dplyr::group_by(species) %>%
      dplyr::summarise(x_letter = stats::quantile(value, probs = quantile_letter, na.rm = TRUE),
                       .groups = "drop")

    ldf <- letters_all %>%
      dplyr::filter(variable == v$title) %>%
      dplyr::left_join(quant_df, by = "species")

    ggplot(sub, aes(x = value, y = species, fill = species, colour = species)) +

      ggridges::geom_density_ridges(
        alpha = 0.55, scale = 1.6, rel_min_height = 0.01,
        linewidth = 0.9, colour = "grey20"
      ) +

      geom_vline(xintercept = mean_val, colour = "red",
                 linetype = "dashed", linewidth = 0.9) +

      ggrepel::geom_text_repel(
        data = ldf,
        aes(x = x_letter, y = species, label = letters, colour = species),
        inherit.aes = FALSE, size = letter_size, fontface = "bold",
        nudge_y = 0.55, direction = "y", segment.size = 0.3,
        min.segment.length = 0, show.legend = FALSE,
        bg.color = "white", bg.r = 0.18   # white halo -> readable on coloured fill
      ) +

      scale_fill_manual(values = species_pal, breaks = species_levels) +
      scale_colour_manual(values = species_pal, breaks = species_levels) +

      labs(x = NULL, y = NULL, title = v$title) +

      theme_ridges(font_size = 22, grid = TRUE, center_axis_labels = TRUE) +
      theme(
        legend.position   = "none",
        plot.title        = element_text(size = 40, face = "bold", hjust = 0),
        axis.text.y       = element_blank(),   # y-axis removed everywhere
        axis.ticks.y      = element_blank(),
        axis.title.y      = element_blank(),
        axis.text.x       = element_text(size = 30),
        axis.title.x      = element_text(size = 30),
        panel.border      = element_rect(colour = "grey60", fill = NA, linewidth = 0.5),
        plot.margin       = margin(t = 8, r = 15, b = 8, l = 8)
      )
  })

  # ── 4. Custom legend (species colours + red line) ----------------------------

  n_by_species <- df_plot %>%
    dplyr::filter(as.character(species) %in% species_levels) %>%
    dplyr::count(species) %>%
    tibble::deframe()

  legend_df <- tibble::tibble(
    species = factor(species_levels, levels = species_levels),
    label = purrr::map_chr(species_levels, function(sp) {
      n_val <- if (sp %in% names(n_by_species)) n_by_species[[sp]] else 0
      paste0(species_labels_chr[sp], "~~(n==", n_val, ")")
    })
  ) %>%
    dplyr::mutate(y = rev(seq_along(species_levels)))

  y_mean_line <- 0   # "global mean" line below the species

  legend_panel <- ggplot() +

    # colour squares + species names (italic, with n=)
    geom_point(data = legend_df, aes(x = 0.08, y = y, colour = species),
               shape = 15, size = 11, show.legend = FALSE) +
    geom_text(data = legend_df, aes(x = 0.18, y = y, label = label),
              parse = TRUE, hjust = 0, size = 12, colour = "grey15") +
    scale_colour_manual(values = species_pal, breaks = species_levels) +

    # red line = global mean
    geom_segment(aes(x = 0.03, xend = 0.13, y = y_mean_line, yend = y_mean_line),
                 colour = "red", linetype = "dashed", linewidth = 1.1) +
    geom_text(aes(x = 0.18, y = y_mean_line, label = "Global mean"),
              hjust = 0, size = 12, colour = "grey15", fontface = "italic") +

    xlim(0, 1) +
    ylim(y_mean_line - 0.8, max(legend_df$y) + 0.8) +
    theme_void() +
    theme(plot.margin = margin(t = 20, r = 10, b = 20, l = 10))

  # ── 5. Final assembly: 2 columns x 3 rows ------------------------------------

  cowplot::plot_grid(
    plotlist = c(panels, list(legend_panel)),
    ncol = 2,
    align = "hv",
    axis = "tblr"
  )
}

# ------------------------------------------------------------------------------
# 6 : PCA biplot
# ------------------------------------------------------------------------------

make_pca_plot <- function(pca_res) {

  scores_df   <- pca_res$scores_df
  loadings_df <- pca_res$loadings_df
  var_exp     <- pca_res$var_exp

  xlab <- paste0("PC1 (", round(var_exp["Proportion of Variance", "PC1"] * 100, 1), "%)")
  ylab <- paste0("PC2 (", round(var_exp["Proportion of Variance", "PC2"] * 100, 1), "%)")

  scale_factor <- min(
    max(abs(scores_df$PC1)) / max(abs(loadings_df$PC1)),
    max(abs(scores_df$PC2)) / max(abs(loadings_df$PC2))
  ) * 0.75

  loadings_scaled     <- loadings_df
  loadings_scaled$PC1 <- loadings_df$PC1 * scale_factor
  loadings_scaled$PC2 <- loadings_df$PC2 * scale_factor

  var_labels_pca <- c(
    density                   = "Density",
    young_modulus             = "Ey",
    ultimate_tensile_strength = "UTS",
    maximum_strain       = "MD",
    specific_modulus          = "Esp"
  )
  loadings_scaled$label <- var_labels_pca[loadings_scaled$variable]

  ggplot(scores_df, aes(x = PC1, y = PC2, colour = species, fill = species)) +
    stat_ellipse(geom = "polygon", alpha = 0.08, level = 0.95, type = "t", linewidth = 0.5) +
    stat_ellipse(level = 0.95, type = "t", linewidth = 0.8, fill = NA) +
    geom_point(size = 3, alpha = 0.75, shape = 16) +
    geom_segment(
      data = loadings_scaled,
      aes(x = 0, y = 0, xend = PC1, yend = PC2),
      arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
      colour = "grey20", linewidth = 0.8, inherit.aes = FALSE
    ) +
    ggrepel::geom_text_repel(
      data = loadings_scaled,
      aes(x = PC1 * 1.12, y = PC2 * 1.12, label = label),
      colour = "grey20", size = 6, fontface = "bold",
      inherit.aes = FALSE, max.overlaps = 20
    ) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey60") +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey60") +
    scale_colour_manual(values = species_pal, name = "Species",
                        labels = function(x) parse(text = species_labels_chr[x])) +
    scale_fill_manual(  values = species_pal, name = "Species",
                        labels = function(x) parse(text = species_labels_chr[x])) +
    labs(x = xlab, y = ylab,
         title    = "PCA — Mechanical variables",
         subtitle = "95% confidence ellipses per species · arrows = loadings") +
    theme_classic(base_size = 22) +
    theme(
      legend.position = "right",
      legend.text     = element_text(size = 18, face = "italic"),
      legend.title    = element_text(size = 20, face = "bold"),
      axis.title      = element_text(size = 22, face = "bold"),
      axis.text       = element_text(size = 18, family = "Courier"),
      plot.title      = element_text(size = 26, face = "bold"),
      plot.subtitle   = element_text(size = 16, colour = "grey40"),
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      plot.margin     = margin(t = 10, r = 20, b = 10, l = 10)
    ) +
    guides(
      colour = guide_legend(override.aes = list(size = 4, alpha = 1)),
      fill   = "none"
    )
}

# ------------------------------------------------------------------------------
# 7 : LDA scores + confusion matrix
# ------------------------------------------------------------------------------

make_lda_plot <- function(lda_res) {

  scores_lda  <- lda_res$scores_lda
  prop_trace  <- lda_res$prop_trace
  taux_global <- lda_res$taux_global
  conf_mat    <- lda_res$conf_mat

  n_ld    <- ncol(scores_lda) - 3
  has_ld2 <- n_ld >= 2

  xlab <- paste0("LD1 (", round(prop_trace[1] * 100, 1), "%)")
  ylab <- if (has_ld2) paste0("LD2 (", round(prop_trace[2] * 100, 1), "%)") else "LD2"

  p_scores <- ggplot(
    scores_lda,
    aes(x = LD1, y = if (has_ld2) LD2 else 0,
        colour = species, fill = species)
  ) +
    stat_ellipse(geom = "polygon", alpha = 0.08, level = 0.95, type = "t", linewidth = 0.5) +
    stat_ellipse(level = 0.95, type = "t", linewidth = 0.8, fill = NA) +
    geom_point(size = 3.5, alpha = 0.80, shape = 16) +
    stat_summary(fun.x = mean, fun.y = mean, geom = "point",
                 shape = 18, size = 7, colour = "black", alpha = 0.9) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey60") +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey60") +
    annotate("text", x = Inf, y = Inf,
             label = paste0("LOO-CV reclassification: ",
                            round(taux_global * 100, 1), "%"),
             hjust = 1.05, vjust = 1.5, size = 6,
             colour = "grey30", fontface = "bold", family = "Courier") +
    scale_colour_manual(values = species_pal, name = "Species",
                        labels = function(x) parse(text = species_labels_chr[x])) +
    scale_fill_manual(  values = species_pal, name = "Species",
                        labels = function(x) parse(text = species_labels_chr[x])) +
    labs(x = xlab, y = ylab,
         title    = "LDA — Linear Discriminant Analysis",
         subtitle = "95% ellipses per species · diamond = centroid") +
    theme_classic(base_size = 22) +
    theme(
      legend.position = "right",
      legend.text     = element_text(size = 18, face = "italic"),
      legend.title    = element_text(size = 20, face = "bold"),
      axis.title      = element_text(size = 22, face = "bold"),
      axis.text       = element_text(size = 18, family = "Courier"),
      plot.title      = element_text(size = 26, face = "bold"),
      plot.subtitle   = element_text(size = 16, colour = "grey40"),
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      plot.margin     = margin(t = 10, r = 20, b = 10, l = 10)
    ) +
    guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1)), fill = "none")

  conf_df <- as.data.frame(conf_mat)
  names(conf_df) <- c("Observed", "Predicted", "Freq")
  conf_df <- conf_df %>%
    group_by(Observed) %>%
    mutate(Prop = Freq / sum(Freq)) %>%
    ungroup()

  p_conf <- ggplot(conf_df, aes(x = Predicted, y = Observed, fill = Prop)) +
    geom_tile(colour = "white", linewidth = 0.8) +
    geom_text(aes(label = paste0(Freq, "\n(", round(Prop * 100), "%)")),
              size = 5.5, colour = "grey10", family = "Courier") +
    scale_fill_gradient(low = "white", high = "#2E86AB",
                        name = "Proportion\nper species", labels = scales::percent) +
    scale_x_discrete(labels = function(x) parse(text = species_labels_chr[as.character(x)])) +
    scale_y_discrete( labels = function(x) parse(text = species_labels_chr[as.character(x)])) +
    labs(x = "Predicted species", y = "Observed species",
         title    = "Confusion matrix — LOO-CV",
         subtitle = paste0("Overall accuracy: ", round(taux_global * 100, 1), "%")) +
    theme_classic(base_size = 20) +
    theme(
      axis.text.x   = element_text(angle = 20, hjust = 0.5, face = "italic", size = 16),
      axis.text.y   = element_text(face = "italic", size = 16),
      axis.title    = element_text(size = 20, face = "bold"),
      plot.title    = element_text(size = 22, face = "bold"),
      plot.subtitle = element_text(size = 14, colour = "grey40"),
      legend.text   = element_text(size = 14),
      panel.border  = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      plot.margin   = margin(t = 10, r = 20, b = 10, l = 10)
    )

  list(p_scores = p_scores, p_conf = p_conf)
}

# ------------------------------------------------------------------------------
# 8 : Individual export — one PNG per mechanical variable
# ------------------------------------------------------------------------------

save_individual_plots <- function(mods, data_list, letters_list, export_dir,
                                  width = 20, height = 14, dpi = 300) {

  var_meta <- list(
    list(
      nm     = "Density",
      raw_df = data_list$Density,
      back   = function(d) transform(d, response = exp(d$log_density)),
      ylab   = expression(paste("Density — ρ (kg m"^{-3}, ")")),
      file   = "PLOT_Density.png"
    ),
    list(
      nm     = "Young_modulus",
      raw_df = data_list$Young_modulus,
      back   = function(d) transform(d, response = exp(d$log_young_modulus)),
      ylab   = "Young's modulus — Ey (MPa)",
      file   = "PLOT_Young_modulus.png"
    ),
    list(
      nm     = "UTS",
      raw_df = data_list$UTS,
      back   = function(d) transform(d, response = exp(d$log_ultimate_tensile_strength)),
      ylab   = "Ultimate tensile strength — UTS (MPa)",
      file   = "PLOT_UTS.png"
    ),
    list(
      nm     = "maximum_strain",
      raw_df = data_list$maximum_strain,
      back   = function(d) transform(d, response = d$maximum_strain / 100),
      ylab   = "maximum strain — MD (%)",
      file   = "PLOT_maximum_strain.png"
    ),
    list(
      nm     = "Specific_modulus",
      raw_df = data_list$Specific_modulus,
      back   = function(d) transform(d, response = d$specific_modulus),
      ylab   = expression(paste("Specific modulus — E'",
                                " (MPa·m"^3, " kg"^{-1}, ")")),
      file   = "PLOT_Specific_modulus.png"
    )
  )

  purrr::walk(var_meta, function(v) {

    raw <- v$back(v$raw_df)
    raw <- raw[as.character(raw$species) %in% species_levels, ]
    raw$species <- factor(as.character(raw$species),
                          levels = species_levels, ordered = TRUE)

    # ── Tukey letters ────────────────────────────────────────────────────────
    ldf <- letters_list[[v$nm]]
    ldf$species <- factor(as.character(ldf$species),
                          levels = species_levels, ordered = TRUE)

    ymax_by_sp <- tapply(raw$response, raw$species, max, na.rm = TRUE)
    rng  <- diff(range(raw$response, na.rm = TRUE))
    step <- if (is.finite(rng) && rng > 0) 0.06 * rng
    else 0.06 * max(raw$response, na.rm = TRUE)
    ldf$y   <- ymax_by_sp[as.character(ldf$species)] + step
    top_cap <- max(ldf$y, na.rm = TRUE) + 0.5 * step

    # ── Legend labels: italic + n= ──────────────────────────────────────────
    n_by_sp <- table(raw$species)
    legend_labels <- setNames(
      purrr::map_chr(species_levels, function(sp) {
        n_val <- if (sp %in% names(n_by_sp)) n_by_sp[[sp]] else 0
        paste0(species_labels_chr[sp], "~~(n==", n_val, ")")
      }),
      species_levels
    )

    p <- ggplot(raw, aes(x = species, y = response,
                         colour = species, fill = species)) +

      # ── Boxplot: outline only, no fill, no outliers ─────────────────────
      geom_boxplot(
        width         = 0.45,
        fill          = NA,
        outlier.shape = NA,   # outliers hidden -> covered by the points
        linewidth     = 0.9
      ) +

      # ── Individual points: simple jitter, large and transparent ─────────
      geom_jitter(
        width  = 0.12,
        size   = 4,
        alpha  = 0.35,
        shape  = 16
      ) +

      # ── Mean: black diamond ──────────────────────────────────────────────
      stat_summary(
        fun   = mean,
        geom  = "point",
        shape = 18,
        size  = 9,
        colour = "black"
      ) +

      # ── Tukey letters ────────────────────────────────────────────────────
      geom_text(
        data        = ldf,
        aes(x = species, y = y, label = letters, colour = "black"),
        inherit.aes = FALSE,
        size        = 16,
        fontface    = "bold",
        vjust       = 0
      ) +

      scale_colour_manual(
        values = species_pal,
        breaks = species_levels,
        name   = NULL,
        labels = function(x) parse(text = legend_labels[x])
      ) +
      scale_fill_manual(
        values = species_pal,
        breaks = species_levels,
        name   = NULL,
        labels = function(x) parse(text = legend_labels[x])
      ) +

      labs(x = NULL, y = v$ylab) +

      scale_x_discrete(
        limits = species_levels,
        drop   = FALSE,
        labels = function(x) parse(text = species_labels_chr[x]),
        expand = expansion(add = 0.5)
      ) +
      scale_y_continuous(
        expand = expansion(mult = c(0.05, 0.10))
      ) +
      coord_cartesian(ylim = c(NA, top_cap), clip = "off") +

      theme_classic(base_size = 34) +
      theme(
        # ── Legend on the right ──────────────────────────────────────────
        legend.position   = "right",
        legend.direction  = "vertical",
        legend.text       = element_text(size = 34),
        legend.key.width  = unit(1.2, "cm"),
        legend.key.height = unit(1.0, "cm"),
        legend.spacing.y  = unit(0.3, "cm"),
        legend.margin     = margin(l = 10),
        legend.background = element_rect(fill = NA),

        # ── X-axis: names removed, shown in the legend ───────────────────
        axis.text.x  = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),

        axis.text.y  = element_text(size = 34, family = "Courier"),
        axis.title.y = element_text(size = 34, vjust = 0.5, hjust = 0.5,
                                    margin = margin(r = 20)),
        plot.margin  = margin(t = 10, r = 10, b = 10, l = 20),
        panel.border = element_rect(colour = "black", fill = NA,
                                    linewidth = 0.8)
      ) +
      guides(
        colour = guide_legend(
          override.aes = list(
            shape    = 15,   # filled square for the legend -> readable
            size     = 10,
            alpha    = 1
          ),
          byrow = TRUE
        ),
        fill = "none"
      )

    out_path <- file.path(export_dir, v$file)
    ggplot2::ggsave(
      filename = out_path,
      plot     = p,
      width    = width,
      height   = height,
      dpi      = dpi
    )
    cat("Saved:", out_path, "\n")
  })
}
