# ============================================================================
# test_mem_spectral.R  —  EXPERIMENTAL / SET ASIDE (not sourced by main_spatial.R)
# ----------------------------------------------------------------------------
# MEM (Moran's Eigenvector Maps) spectral decomposition, kept out of the main
# spatial pipeline (exploratory only — no model uses it). Moved here from
# spatial_model.R / spatial_figures.R so the sourced files stay lean.
#
#   run_mem_spectral()  : per species x site, MEM eigenvalue spectrum + Blanchet
#                         (2008) selection of the broad/fine MEMs per trait.
#   plot_mem_spectrum() : eigenvalue barplot, retained MEMs outlined.
#
# REQUIRES spatial_model.R sourced (uses .parse_key, .permutation_test) and,
# to run, main_spatial.R objects (df, valid_keys, responses, the active SWM) +
# adespatial, ggplot2, stringr. Typical use:
#   source(here::here("R","spatial","test_mem_spectral.R"), encoding = "UTF-8")
#   mem_spectral <- run_mem_spectral(df, valid_keys, responses,
#                                    listw_by_key = SWM, nsim = 999)
#   plot_mem_spectrum(mem_spectral, export_dir = paths$mem_selection)
# ============================================================================

# ------------------------------------------------------------------------------
# run_mem_spectral — Moran's Eigenvector Maps (MEM) spectral decomposition.
#
# For each species x site combination, builds the MEMs of the ACTIVE spatial
# weight matrix and returns their eigenvalue spectrum (each eigenvalue equals
# the Moran's I of the corresponding eigenvector: large positive = broad-scale
# positive autocorrelation, near zero = no structure, negative = fine-scale
# negative autocorrelation). For each response trait, the MEMs retained at
# broad (positive) and fine (negative) scales are selected with the Blanchet
# et al. (2008) procedure (global test gate + forward selection with the
# adjusted-R2 double stopping criterion) -> at which spatial scales the trait's
# variance is structured, without over-selection.
#
# @return long data.frame: species, site, key, response, mem_id, mem_rank,
#   eigenvalue, retained (logical).
# ------------------------------------------------------------------------------
run_mem_spectral <- function(df, valid_keys, responses, listw_by_key,
                             nsim = 999, alpha = 0.05) {

  if (!requireNamespace("adespatial", quietly = TRUE))
    stop("Package 'adespatial' required for run_mem_spectral().")

  # Blanchet et al. (2008) procedure on a MEM subset (as in the Bauman SWM/MEM
  # selection): (1) global permutation test of the full-subset R2; if not
  # significant -> NO MEM retained. (2) Otherwise forward selection with the
  # DOUBLE stopping criterion: nominal alpha AND R2thresh = adjusted R2 of the
  # global subset model. This prevents the over-selection that a plain
  # alpha-only forward selection produces on dozens of candidate MEMs.
  .select_mems <- function(y, mem_sub) {
    if (ncol(mem_sub) == 0) return(character(0))
    X       <- as.data.frame(mem_sub)
    lm_full <- tryCatch(lm(y ~ ., data = X), error = function(e) NULL)
    if (is.null(lm_full)) return(character(0))
    r2_obs <- summary(lm_full)$r.squared
    r2_adj <- summary(lm_full)$adj.r.squared
    if (!is.finite(r2_obs) || r2_obs <= 0) return(character(0))
    perm <- .permutation_test(
      nsim        = nsim,
      generate_fn = function(i) sample(y),
      stat_fn     = function(y_p) summary(lm(y_p ~ ., data = X))$r.squared,
      observed    = r2_obs,
      alternative = "greater"
    )
    if (is.na(perm$p_value) || perm$p_value >= alpha) return(character(0))  # global gate
    fwd <- tryCatch(
      adespatial::forward.sel(Y = y, X = X, alpha = alpha, nperm = nsim,
                              R2thresh = max(0, r2_adj)),
      error = function(e) NULL
    )
    if (is.null(fwd) || nrow(fwd) == 0) return(character(0))
    fwd$variables
  }

  out <- list()

  for (key in valid_keys) {

    parsed <- .parse_key(key)
    sp <- parsed$species; st <- parsed$site

    lw <- listw_by_key[[key]]
    if (is.null(lw)) { warning("Missing SWM for: ", key); next }

    df_ss <- df |> dplyr::filter(species == sp, site == st)
    if (nrow(df_ss) < 10) next

    mem_obj <- tryCatch(adespatial::mem(lw, MEM.autocor = "all"),
                        error = function(e) NULL)
    if (is.null(mem_obj)) { warning("MEM failed for: ", key); next }

    ev        <- as.numeric(attr(mem_obj, "values"))   # eigenvalues = Moran's I
    mem_names <- colnames(mem_obj)
    n_mem     <- length(mem_names)
    mem_df    <- as.data.frame(mem_obj)
    pos_idx   <- which(ev > 0)   # broad-scale MEMs
    neg_idx   <- which(ev < 0)   # fine-scale MEMs

    for (resp in responses) {

      y_all <- df_ss[[resp]]
      keep  <- is.finite(y_all)
      if (sum(keep) < 10) next
      y <- as.numeric(scale(y_all[keep]))

      # Blanchet selection run SEPARATELY on broad (positive) and fine
      # (negative) MEMs, so each spatial-structure hypothesis is gated by its
      # own global test.
      ret_pos <- if (length(pos_idx))
        .select_mems(y, mem_df[keep, pos_idx, drop = FALSE]) else character(0)
      ret_neg <- if (length(neg_idx))
        .select_mems(y, mem_df[keep, neg_idx, drop = FALSE]) else character(0)
      retained_names <- c(ret_pos, ret_neg)

      out[[length(out) + 1]] <- data.frame(
        species    = sp, site = st, key = key, response = resp,
        mem_id     = mem_names,
        mem_rank   = seq_len(n_mem),
        eigenvalue = ev,
        retained   = mem_names %in% retained_names,
        stringsAsFactors = FALSE
      )
    }

    cat(sprintf("[OK] MEM spectrum: %-20s | %d MEMs\n", key, n_mem))
  }

  dplyr::bind_rows(out)
}

# ============================================================================
# plot_mem_spectrum — MEM eigenvalue spectrum, one panel per response trait.
# Bars = MEM eigenvalues (= Moran's I), coloured by sign (broad vs fine scale);
# red outline = MEMs retained by the forward selection for that trait.
# Input: the long data.frame returned by run_mem_spectral().
# ============================================================================
plot_mem_spectrum <- function(mem_spectral, export_dir = NULL, dpi = 300) {

  if (is.null(mem_spectral) || nrow(mem_spectral) == 0) {
    warning("Empty mem_spectral — nothing to plot."); return(invisible(NULL))
  }
  if (!is.null(export_dir))
    dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)

  plots <- list()

  for (k in unique(mem_spectral$key)) {

    d  <- mem_spectral |> dplyr::filter(key == k)
    sp <- d$species[1]; st <- d$site[1]

    d <- d |>
      dplyr::mutate(
        sign     = ifelse(eigenvalue >= 0, "Positive (broad scale)",
                          "Negative (fine scale)"),
        mem_rank = factor(mem_rank, levels = sort(unique(mem_rank)))
      )

    p <- ggplot2::ggplot(d, ggplot2::aes(x = mem_rank, y = eigenvalue)) +
      ggplot2::geom_col(ggplot2::aes(fill = sign, alpha = retained),
                        colour = "grey30", linewidth = 0.15) +
      # red outline on the retained MEMs
      ggplot2::geom_col(data = dplyr::filter(d, retained),
                        fill = NA, colour = "red", linewidth = 0.6) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
      ggplot2::facet_wrap(~ response, ncol = 2) +
      ggplot2::scale_fill_manual(
        values = c("Positive (broad scale)" = "#B2182B",
                   "Negative (fine scale)"  = "#2166AC"), name = NULL) +
      ggplot2::scale_alpha_manual(
        values = c(`TRUE` = 1, `FALSE` = 0.35),
        breaks = c(TRUE, FALSE), labels = c("retained", "not retained"),
        name = NULL) +
      ggplot2::labs(
        title    = paste0(stringr::str_to_title(sp), "  ·  ", st,
                          "  —  MEM eigenvalue spectrum"),
        subtitle = "Bars = MEM eigenvalues (= Moran's I) ; red outline = retained (forward selection) per trait",
        x = "MEM (ordered by eigenvalue)", y = "Eigenvalue (= Moran's I)") +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::theme(
        legend.position = "top",
        axis.text.x     = ggplot2::element_text(size = 6, angle = 90, vjust = 0.5),
        strip.text      = ggplot2::element_text(face = "bold"))

    plots[[k]] <- p

    if (!is.null(export_dir)) {
      ggplot2::ggsave(
        file.path(export_dir, paste0("MEM_spectrum_", k, ".png")),
        plot = p, width = 11, height = 8, dpi = dpi, bg = "white")
      cat("[OK] MEM spectrum saved:", k, "\n")
    }
  }

  invisible(plots)
}
