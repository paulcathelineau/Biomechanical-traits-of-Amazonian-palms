# --- Ajoute si besoin ---
# install.packages(c("multcomp","multcompView"))  # une fois pour toutes

library(grid)
library(emmeans)
library(multcomp)

# utilitaire (si tu gardes l'option accolades ailleurs)
p_stars <- function(p){
  ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
}

# Plot : show_x_text = afficher les labels X ?
make_plot <- function(nm, emm_obj, contr_obj, raw_df, show_x_text = FALSE) {
  emm_df <- as.data.frame(emm_obj)
  
  
  # ordre des niveaux = ordre emmeans (garanti identique partout)
  levs <- as.character(emm_df$species)

  # données réponse pour le boxplot
  raw_df <- switch(nm,
    "Density"             = transform(raw_df, response = exp(log_density)),
    "Young_modulus"       = transform(raw_df, response = exp(log_young_modulus)),
    "UTS"                 = transform(raw_df, response = exp(log_ultimate_tensile_strength)),
    "Maximal_deformation" = transform(raw_df, response = maximal_deformation),
    raw_df
  )
  raw_df$species <- as.character(raw_df$species)

  # --- Lettres de Tukey (compact letters display) ---
  # NB: CLD() -> MAJUSCULE, nécessite multcomp/multcompView installés
  cld_df <- suppressMessages(cld(emm_obj, adjust = "tukey", Letters = letters))
  cld_df$species <- as.character(cld_df$species)
  cld_df$cld <- trimws(gsub("\\s+", "", cld_df$.group))  # "a b" -> "ab"

  # position verticale : max par espèce + marge
  ymax_by_species <- tapply(raw_df$response, raw_df$species, max, na.rm = TRUE)
  rng  <- diff(range(raw_df$response, na.rm = TRUE))
  step <- if (is.finite(rng) && rng > 0) 0.06 * rng else 0.06 * max(raw_df$response, na.rm = TRUE)
  cld_df$ypos <- ymax_by_species[cld_df$species] + step

  ggpubr::ggboxplot(
    raw_df, x = "species", y = "response",
    color = "black", fill = NA,
    width = 0.22,              # <- encore plus resserré
    outlier.shape = 16, lwd = 0.5
  ) +
    # Lettres au-dessus des boîtes
    geom_text(
      data = cld_df, aes(x = species, y = ypos, label = cld),
      inherit.aes = FALSE, size = 4, fontface = "bold", vjust = 0
    ) +
    labs(x = NULL, y = nm) +
    scale_x_discrete(expand = c(0.01, 0.01)) +  # espace latéral mini
    coord_cartesian(clip = "off") +             # ne pas couper les lettres
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      panel.grid = element_blank(),
      axis.title.y = element_text(size = 11, face = "bold"),
      axis.text.y  = element_text(size = 10),
      axis.text.x  = if (show_x_text) element_text(size = 10) else element_blank(),
      axis.ticks.x = if (show_x_text) element_line()          else element_blank(),
      plot.margin  = margin(t = 5, r = 5, b = if (show_x_text) 12 else 2, l = 5),
      panel.background = element_rect(fill = NA, colour = NA),
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.6)  # <- pas 'size'
    )
}

# --- Exemple : X visible seulement sur le dernier panel ---
plots <- list(
  make_plot("Density",             emmeans_results$Density$emm,             emmeans_results$Density$contrasts,             density,                show_x_text = FALSE),
  make_plot("Maximal_deformation", emmeans_results$Maximal_deformation$emm, emmeans_results$Maximal_deformation$contrasts, maximal_deformation,    show_x_text = FALSE),
  make_plot("Young_modulus",       emmeans_results$Young_modulus$emm,       emmeans_results$Young_modulus$contrasts,       young_modulus,          show_x_text = FALSE),
  make_plot("UTS",                 emmeans_results$UTS$emm,                 emmeans_results$UTS$contrasts,                 ultimate_tensile_strength, show_x_text = TRUE)
)

combined <- cowplot::plot_grid(plotlist = plots, ncol = 1, labels = "AUTO", align = "v")

# Étiquette X commune en bas
final <- cowplot::ggdraw(
  cowplot::add_sub(combined, "Espèce", x = 0.5, y = 0, vjust = 1,
                   fontface = "bold", vpadding = grid::unit(1, "lines"))
)
print(final)
