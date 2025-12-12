# interspecific_models_analysis.R ---------------------------------------------------------------

# ----------------------------------------------------------------------
# 3 : Récupération des datas .rds et filtre des outliers
# ----------------------------------------------------------------------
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

