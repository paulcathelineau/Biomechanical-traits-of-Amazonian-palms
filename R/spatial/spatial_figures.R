# spatial_figures.R ---------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(sjPlot)

plot_moran_summary <- function(moran_df,
                               p_col = "P_mc",
                               alpha = 0.05) {
  
  stopifnot(all(c("Matrix", "Moran_I", p_col, "site", "response") %in% names(moran_df)))
  
  df_plot <- moran_df |>
    mutate(
      Matrix_group = case_when(
        Matrix == "connectivity" ~ "Connectivité",
        Matrix %in% c("inv_dist", "inv_dist2") ~ "Distance globale",
        Matrix %in% c("inv_dist_thr", "inv_dist2_thr") ~ "Distance avec seuil MC",
        TRUE ~ "Autres"
      ),
      Signif = .data[[p_col]] < alpha
    )
  
  ggplot(df_plot,
         aes(x = Matrix,
             y = Moran_I)) +
    geom_boxplot(aes(fill = Signif),
                 outlier.shape = NA,
                 alpha = 0.8) +
    geom_jitter(aes(color = Signif),
                width = 0.15,
                alpha = 0.6,
                size = 1.5) +
    facet_grid(site + response ~ Matrix_group, scales = "free_x", space = "free_x") +
    scale_fill_manual(
      values = c("TRUE" = "#D55E00", "FALSE" = "grey70"),
      labels = c("FALSE" = "ns", "TRUE" = "p < 0.05")
    ) +
    scale_color_manual(
      values = c("TRUE" = "#D55E00", "FALSE" = "grey40"),
      guide = "none"
    ) +
    labs(
      x = "Structure spatiale",
      y = "I de Moran",
      fill = "Significativité",
      title = "Autocorrélation spatiale des traits biomécaniques",
      subtitle = "Test de permutation Monte-Carlo (999 permutations)"
    ) +
    theme_sjplot() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "top",
      strip.text = element_text(face = "bold")
    )
  
}

plot_moran_lollipop <- function(moran_df,
                                site = NULL,
                                response = NULL,
                                p_col = "P_mc",
                                alpha = 0.05) {
  
  df_plot <- moran_df |>
    dplyr::mutate(
      Category = dplyr::case_when(
        Matrix == "connectivity" ~ "Connectivité (MC)",
        Matrix %in% c("inv_dist", "inv_dist2") ~ "Distance globale",
        Matrix %in% c("inv_dist_thr", "inv_dist2_thr") ~ "Distance avec seuil MC",
        TRUE ~ "Autres"
      ),
      Signif = .data[[p_col]] < alpha
    )
  
  # Filtres optionnels
  if (!is.null(site)) {
    df_plot <- df_plot |> dplyr::filter(site == !!site)
  }
  if (!is.null(response)) {
    df_plot <- df_plot |> dplyr::filter(response == !!response)
  }
  
  # Sécurité
  if (nrow(df_plot) == 0) return(NULL)
  
  # Ordre des matrices par Moran I (SANS doublons)
  order_levels <- df_plot |>
    dplyr::arrange(Moran_I) |>
    dplyr::pull(Matrix) |>
    unique()
  
  df_plot <- df_plot |>
    dplyr::mutate(
      Matrix = factor(Matrix, levels = order_levels)
    )
  
  ggplot(df_plot, aes(x = Matrix, y = Moran_I)) +
    geom_segment(
      aes(xend = Matrix, y = 0, yend = Moran_I, colour = Category),
      linewidth = 0.9
    ) +
    geom_point(
      aes(fill = Signif),
      shape = 21,
      size = 4,
      colour = "black"
    ) +
    scale_fill_manual(
      values = c("TRUE" = "#D55E00", "FALSE" = "grey80"),
      labels = c("FALSE" = "ns", "TRUE" = "p < 0.05")
    ) +
    coord_flip() +
    facet_wrap(~ Category, scales = "free_y", ncol = 1) +
    labs(
      x = "Matrice de pondération spatiale",
      y = "I de Moran",
      fill = "Significativité",
      colour = "Catégorie spatiale",
      title = paste(
        "Autocorrélation spatiale",
        if (!is.null(site)) paste("— Site:", site) else "",
        if (!is.null(response)) paste("— Variable:", response) else ""
      )
    ) +
    theme_sjplot() +
    theme(
      legend.position = "top",
      strip.text = element_text(face = "bold")
    )
}


table_moran_by_category <- function(moran_df,
                                    p_col = "P_mc",
                                    alpha = 0.05,
                                    digits = 3) {
  
  stopifnot(is.data.frame(moran_df))
  stopifnot(all(c("Matrix", "Moran_I", "site", "response", p_col) %in% names(moran_df)))
  
  df_tab <- moran_df |>
    dplyr::mutate(
      Category = dplyr::case_when(
        Matrix == "connectivity" ~ "Connectivité (MC)",
        Matrix %in% c("inv_dist", "inv_dist2") ~ "Distance globale",
        Matrix %in% c("inv_dist_thr", "inv_dist2_thr") ~ "Distance avec seuil MC",
        TRUE ~ "Autres"
      ),
      Signif = ifelse(.data[[p_col]] < alpha, "✓", "")
    ) |>
    dplyr::select(
      site,
      response,
      Category,
      Matrix,
      Moran_I,
      P_norm,
      P_rand,
      P_mc,
      Signif
    ) |>
    dplyr::arrange(Category, response, site, Matrix)
  
  sjPlot::tab_df(
    df_tab,
    title = "Autocorrélation spatiale (I de Moran) — par catégorie",
    digits = digits,
    show.rownames = FALSE,
    alternate.rows = TRUE,
    collapse.cells = TRUE
  )
}