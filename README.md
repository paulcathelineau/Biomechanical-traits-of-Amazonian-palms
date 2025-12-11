# Analysis_main_QII
Code R to analyse the data of the main QII from the thesis 'Inter and intra-specific diversity of biomechanicals properties of Amazonian’s palm fibers in woodlandscape of french Guiana' from the ERC Project Dopamics

## Tables des matières
- [Data](#Data)
- [Architecture](#Architecture)
- [Pipeline](#Pipeline)
- [Utilisation](#utilisation)
- [Contribuer](#contribuer)
- [Licence](#licence)

## Data
Biomechanical data are available here : [Dépôt](https://zenodo.org/records/17280175?preview=1&token=eyJhbGciOiJIUzUxMiIsImlhdCI6MTc2NTM3MzU5MiwiZXhwIjoxNzc3NTkzNTk5fQ.eyJpZCI6ImJmYjkwMWM2LWQ1OWYtNGEyOS05YTE2LTBkZDNjNDE0ZjdmMSIsImRhdGEiOnt9LCJyYW5kb20iOiJiNmM0NWNiMDQyZjMwMzVjYWM4YjQ2YTMwMzgxNDg0ZiJ9.CRLFpYJ04kpIARoeEHFltzgJdFzAXTPb1vYx83tJN8Ps3mveuPO9Sr93qLZIpAVMolRVtExkuzZRVdvPTUwR4A)

## Architecture
```
my_project/ # Your project name, redefine it in the main code
│
├── Analysis_main_QII.Rproj     ← racine du projet
│
├── Data/ # Input biomechanical data (Excel file from Zenodo)
│ ├── interspe_lmer_diagnostics/ # Diagnostics for interspecific LMM models
│ ├── intraspe_lmer_diagnostics/ # Diagnostics for intraspecific LMM models
│ └── spatial_lmer_diagnostics/ # Diagnostics for spatial LMM models
│
├── R/
│ ├── Analysis_main_QII/ # Main analysis scripts
│ │ ├── intraspecific/ # 1-prep_data, 2-diagnostic, 3-models_analysis, 4-figures
│ │ ├── interspecific/ # Interspecific models, post-hoc, figures
│ │ └── spatial/ # Spatial models and diagnostics
│ │
│ └── utils/ # Global helper functions
│
├── Out/
│ ├── intraspe_lmer/
│ │ ├── diagnostics/ # Text diagnostics of selected models (KS test, dispersion, outliers)
│ │ └── model_tests/ # Selected models, post-hoc tables, summary CSV & PNG
│ │ ├── BOXPLOTS_SITE/ # Boxplots of site effect models
│ │ ├── PLOTS_ONT/ # Ontogeny-only model visualisations
│ │ ├── PLOTS_BOTH/ # Ontogeny + site additive model
│ │ └── PLOTS_FULL/ # Ontogeny × site interaction model
│ │
│ └── interspe_lmer/
│ ├── tables/ # Post-hoc Tukey tables (PNG, CSV)
│ └── figures/ # Plots for each biomechanical variable
│
└── Examples/ # Example outputs for documentation
```
<<<<<<< HEAD
## Pipeline
The analysis follow the same way which is :
1 - Diagnostic :
  a - normality of the residuals (important for the t-test and the confidence interval)
  b - homoscedasticity (important to avoid type I and II error, false p-value,...)
  c - graphic Residuals vs Fitted + Scale-location + Dharma QQ-uniform
  
## Utilisation
Local installation highly recommended


```bash
git clone https://github.com/paulcathelineau/Analysis_main_QII/.git
cd ton-projet
