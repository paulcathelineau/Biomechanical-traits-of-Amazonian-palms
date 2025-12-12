# data_visualisation_spatial.R ---------------------------------------------------------------


# ----------------------------------------------------------------------
# 4 : Fonction de krigeage
# ----------------------------------------------------------------------

# krigeage sur grille + OPTION "snap" sur les points observés
krig_surface <- function(df_s, nx = 200, ny = 200, snap_points = TRUE) {
  
  # Objet spatial pour automap
  df_sp <- df_s
  sp::coordinates(df_sp) <- ~ X_m + Y_m
  
  # Grille régulière sur l'emprise du site
  x_seq <- seq(min(df_s$X_m), max(df_s$X_m), length.out = nx)
  y_seq <- seq(min(df_s$Y_m), max(df_s$Y_m), length.out = ny)
  
  grid <- expand.grid(X = x_seq, Y = y_seq)
  sp::coordinates(grid) <- ~ X + Y
  sp::gridded(grid) <- TRUE
  
  # Krigeage automatique
  kr <- automap::autoKrige(elevation ~ 1, df_sp, grid)
  
  # Passage en matrice (ordre cohérent avec x_seq, y_seq)
  Z <- matrix(kr$krige_output$var1.pred, nrow = ny, ncol = nx, byrow = TRUE)
  # (rows = y, cols = x)
  
  # Option : forcer la surface à passer exactement par les points observés
  if (snap_points) {
    for (i in seq_len(nrow(df_s))) {
      ix <- which.min(abs(x_seq - df_s$X_m[i]))
      iy <- which.min(abs(y_seq - df_s$Y_m[i]))
      Z[iy, ix] <- df_s$elevation[i]
    }
  }
  
  list(x = x_seq, y = y_seq, z = Z)
}


# ----------------------------------------------------------------------
# 5 : Fonction de plot 3D
# ----------------------------------------------------------------------
plot_topography_3d <- function(df,
                               centers_m,
                               sites,
                               elev_col = "elevation",
                               dist_col = "distance_rd",
                               id_col = "base_id",
                               species_col = "species") {
  
  # Bornes globales (UNE SEULE FOIS)
  dist_min <- min(df[[dist_col]], na.rm = TRUE)
  dist_max <- max(df[[dist_col]], na.rm = TRUE)
  
  for (s in sites) {
    
    data_s <- df |> dplyr::filter(site == s)
    
    cx <- centers_m$X_m[centers_m$site == s]
    cy <- centers_m$Y_m[centers_m$site == s]
    cz <- centers_m$altitude_m[centers_m$site == s]
    
    p <- plotly::plot_ly(
      data_s,
      x = ~X_m,
      y = ~Y_m,
      z = as.formula(paste0("~", elev_col)),
      type = "scatter3d",
      mode = "markers",
      text = ~paste(
        "<b>ID :</b>", .data[[id_col]],
        "<br><b>Espèce :</b>", .data[[species_col]],
        "<br><b>Altitude :</b>", round(.data[[elev_col]], 1), "m",
        "<br><b>Distance centre :</b>", round(.data[[dist_col]], 1), "m"
      ),
      hovertemplate = "%{text}<extra></extra>",
      marker = list(
        size = 6,
        color = ~distance_rd,
        coloraxis = "coloraxis"   # 🔑 CLEF
      ),
      showlegend = FALSE
    ) |>
      plotly::add_trace(
        x = cx, y = cy, z = cz,
        type = "scatter3d",
        mode = "markers",
        marker = list(
          symbol = "cross",
          size = 14,
          color = "red",
          line = list(width = 4)
        ),
        name = "Centre",
        hoverinfo = "skip",
        showlegend = TRUE
      ) |>
      plotly::layout(
        title = paste("Site", s, "— Topographie 3D"),
        scene = list(
          xaxis = list(title = "X (m)"),
          yaxis = list(title = "Y (m)"),
          zaxis = list(title = "Altitude (m)")
        ),
        coloraxis = list(
          colorscale = "Viridis",
          cmin = dist_min,
          cmax = dist_max,
          colorbar = list(
            title = "Distance (m)",
            x = 1.05,
            y = 0.5,
            len = 0.75
          )
        ),
        legend = list(
          x = 0.02,
          y = 0.98
        )
      )
    
    print(p)
  }
}
