# ======================================================================
# Auteur : Paul Cathelineau
# Date   : 29-10-2025
# Objet  : Préparation données + LMM intra-espèces + visualisation effets
# ======================================================================


# Libraries ---------------------------------------------------------------

library(lmerTest)
library(dplyr)
library(ggplot2)
library(tidyr)
library(purrr)
library(MuMIn)
library(readr)


# Directory and datas -----------------------------------------------------
base_dir  <- "E:/R/04082025_MAIN_QII/Data/"
out_dir   <- "E:/R/04082025_MAIN_QII/Out/"

diag_dir  <- file.path(base_dir, "intraspe_lmer_diagnostics")
diag_out  <- file.path(out_dir, "intraspe_lmer")

dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(diag_out, recursive = TRUE, showWarnings = FALSE)

out_dir_dist      <- file.path(diag_out, "distributions")
out_dir_log       <- file.path(diag_out, "distributions_log")
analysis_out      <- file.path(diag_out, "model_tests")

dir.create(out_dir_dist, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir_log,  recursive = TRUE, showWarnings = FALSE)
dir.create(analysis_out, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(diag_dir, "data_intraspe_clean.rds"))

df <- obj$df_global
str(df, max.level = 1)

df <- df %>%
  mutate(
    height = as.character(height),
    height = ifelse(height == "NAP", "0", height),
    height = suppressWarnings(as.numeric(height))  # valeurs non convertibles -> NA
  )

safe_log <- function(x) ifelse(is.na(x)|x<=0, NA, log(x))

rules <- list(
  sciophilum = list(log=c("ultimate_tensile_strength","young_modulus","density"), out=NULL),
  paramaca   = list(log=NULL, out=c("density","ultimate_tensile_strength")),
  oleracea   = list(log=c("ultimate_tensile_strength","young_modulus"), out=c("density")),
  bacaba     = list(log=c("ultimate_tensile_strength","young_modulus","density"), out=c("young_modulus")),
  bataua     = list(log=c("ultimate_tensile_strength","young_modulus","density"), out=NULL)
)

apply_rules <- function(df_sp, sp){
  r <- rules[[sp]]
  if (!is.null(r$log)) for(v in r$log) df_sp[[paste0(v,"_log")]] <- safe_log(df_sp[[v]])
  if (!is.null(r$out)) for(v in r$out){
    q <- quantile(df_sp[[v]], c(.25,.75), na.rm=TRUE)
    iqr <- diff(q)
    df_sp <- df_sp %>% filter(.data[[v]] >= q[1]-1.5*iqr, .data[[v]] <= q[2]+1.5*iqr)
  }
  df_sp
}

df <- obj$df_global %>%
  mutate(height=ifelse(height=="NAP","0",height),
         height=suppressWarnings(as.numeric(height)))

list_df <- list(
  sciophilum = df %>% filter(species=="sciophilum") %>% apply_rules("sciophilum"),
  paramaca   = df %>% filter(species=="paramaca")   %>% apply_rules("paramaca"),
  oleracea   = df %>% filter(species=="oleracea")   %>% apply_rules("oleracea"),
  bacaba     = df %>% filter(species=="bacaba")     %>% apply_rules("bacaba"),
  bataua     = df %>% filter(species=="bataua")     %>% apply_rules("bataua")
)

base_vars <- c("ultimate_tensile_strength","young_modulus","density","maximal_deformation")
log_vars  <- paste0(base_vars[base_vars!="maximal_deformation"], "_log")
all_vars  <- c(base_vars, log_vars)


# Main function -----------------------------------------------------------

analyze_model <- function(df_sp, sp, var){
  if(!(var %in% names(df_sp))) return(NULL)
  
  df2 <- df_sp %>%
    mutate(covar = if(sp=="paramaca") length_of_the_longest_rachis_m else height,
           covar_fac = factor(covar)) %>%
    filter(!is.na(.data[[var]]), !is.na(site), !is.na(base_id), !is.na(covar_fac))
  
  if(nrow(df2)<10) return(NULL)
  
  f_full <- as.formula(paste0(var," ~ site + (1|base_id) + (1|covar_fac)"))
  m_full_ML <- tryCatch(lmer(f_full, df2, REML=FALSE), error=function(e) NULL)
  if(is.null(m_full_ML)) return(NULL)
  
  m_full_REML <- tryCatch(update(m_full_ML, REML=TRUE), error=function(e) NULL)
  if(is.null(m_full_REML)) return(NULL)
  
  m_no_site  <- tryCatch(update(m_full_ML, .~.-site), error=function(e) NULL)
  m_no_base  <- tryCatch(update(m_full_REML, .~.-(1|base_id)), error=function(e) NULL)
  m_no_covar <- tryCatch(update(m_full_REML, .~.-(1|covar_fac)), error=function(e) NULL)
  
  p_site <- tryCatch({
    d <- drop1(m_full_ML, test="Chisq")
    d["site","Pr(>Chisq)"]
  }, error=function(e) NA_real_)
  
  p_base <- tryCatch({
    if(is.null(m_no_base)) NA_real_ else anova(m_no_base, m_full_REML)[2,"Pr(>Chisq)"]
  }, error=function(e) NA_real_)
  
  p_cov <- tryCatch({
    if(is.null(m_no_covar)) NA_real_ else anova(m_no_covar, m_full_REML)[2,"Pr(>Chisq)"]
  }, error=function(e) NA_real_)
  
  m_null     <- tryCatch(update(m_full_ML, .~1+(1|base_id)), error=function(e) NULL)
  m_site     <- tryCatch(update(m_full_ML, .~site+(1|base_id)), error=function(e) NULL)
  m_ontogeny <- tryCatch(update(m_full_ML, .~1+(1|base_id)+(1|covar_fac)), error=function(e) NULL)
  
  mods <- list(null=m_null, ontogeny=m_ontogeny, site=m_site, full=m_full_ML)
  valid <- !vapply(mods,is.null,logical(1))
  
  aic_vec <- rep(NA,length(mods))
  names(aic_vec) <- names(mods)
  aic_vec[valid] <- sapply(mods[valid], MuMIn::AICc)
  best <- names(which.min(aic_vec[valid]))
  delta <- aic_vec - min(aic_vec[valid])
  
  tibble(
    species=sp, variable=var,
    p_site=as.numeric(p_site),
    p_base_id=as.numeric(p_base),
    p_covar=as.numeric(p_cov),
    AICc_null=aic_vec["null"],
    AICc_ontogeny=aic_vec["ontogeny"],
    AICc_site=aic_vec["site"],
    AICc_full=aic_vec["full"],
    delta_null=delta["null"],
    delta_ontogeny=delta["ontogeny"],
    delta_site=delta["site"],
    delta_full=delta["full"],
    best_AICc_model=best,
    modeled=TRUE
  )
}

results <- map_dfr(names(list_df), function(sp){
  map_dfr(all_vars, ~analyze_model(list_df[[sp]], sp, .x))
})

results_clean <- results %>%
  mutate(
    site_label   = ifelse(is.na(p_site)    | p_site>0.05, "N.S.", sprintf("%.3f", p_site)),
    baseid_label = ifelse(is.na(p_base_id) | p_base_id>0.05, "N.S.", sprintf("%.3f", p_base_id)),
    covar_label  = ifelse(is.na(p_covar)   | p_covar>0.05, "N.S.", sprintf("%.3f", p_covar))
  )


# Graphics ----------------------------------------------------------------
heatmap_vars <- c(base_vars, log_vars)
all_species  <- sort(unique(results_clean$species))

grid <- expand.grid(species=all_species, variable=heatmap_vars, 
                    stringsAsFactors=FALSE)

results_heatmap <- grid %>%
  left_join(results_clean, by=c("species","variable")) %>%
  mutate(
    modeled = !is.na(modeled),
    species=factor(species, all_species),
    variable=factor(variable, heatmap_vars)
  )

plot_p_matrix <- function(df, col, title){
  df_plot <- df %>% mutate(
    effect_value = ifelse(!modeled, NA,
                          ifelse(.data[[col]]=="N.S." | is.na(.data[[col]]),
                                 "N.S.", .data[[col]])),
    sig = case_when(
      !modeled ~ "NA",
      effect_value=="N.S." ~ "NS",
      TRUE ~ "SIG"
    )
  )
  
  ggplot(df_plot, aes(x=species, y=variable, fill=sig)) +
    geom_tile(color="white") +
    geom_text(aes(label=ifelse(sig=="NA","",effect_value), color=sig),
              fontface="bold", size=3.5) +
    scale_fill_manual(values=c("NA"="grey90","NS"="white","SIG"="#2166ac")) +
    scale_color_manual(values=c("NA"="black","NS"="black","SIG"="white"), guide="none") +
    theme_classic(base_size=14) +
    theme(axis.text.x=element_text(angle=45,hjust=1,face="bold"),
          axis.text.y=element_text(face="bold")) +
    labs(title=paste("Effet",title), x="Espèce", y="Variable")
}

p_site   <- plot_p_matrix(results_heatmap,"site_label","site")
p_baseid <- plot_p_matrix(results_heatmap,"baseid_label","base_id")
p_covar  <- plot_p_matrix(results_heatmap,"covar_label","covariate")

write_csv(results_clean, file.path(analysis_out,"SUMMARY_pvalues_models.csv"))
ggsave(file.path(analysis_out,"HEATMAP_effet_site.png"),   p_site,   w=8,h=6,dpi=300)
ggsave(file.path(analysis_out,"HEATMAP_effet_baseid.png"), p_baseid,w=8,h=6,dpi=300)
ggsave(file.path(analysis_out,"HEATMAP_effet_covar.png"),  p_covar, w=8,h=6,dpi=300)
