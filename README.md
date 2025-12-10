# Analysis_main_QII
Code R to analyse the data of the main QII from the thesis 'Inter and intra-specific diversity of biomechanicals properties of Amazonian’s palm fibers in woodlandscape of french Guiana' from the ERC Project Dopamics

## Tables des matières
- [Data](#Data)
- [Utilisation](#utilisation)
- [Contribuer](#contribuer)
- [Licence](#licence)

## Data
Biomechanical data are available here : [Dépôt](https://zenodo.org/records/17280175?preview=1&token=eyJhbGciOiJIUzUxMiIsImlhdCI6MTc2NTM3MzU5MiwiZXhwIjoxNzc3NTkzNTk5fQ.eyJpZCI6ImJmYjkwMWM2LWQ1OWYtNGEyOS05YTE2LTBkZDNjNDE0ZjdmMSIsImRhdGEiOnt9LCJyYW5kb20iOiJiNmM0NWNiMDQyZjMwMzVjYWM4YjQ2YTMwMzgxNDg0ZiJ9.CRLFpYJ04kpIARoeEHFltzgJdFzAXTPb1vYx83tJN8Ps3mveuPO9Sr93qLZIpAVMolRVtExkuzZRVdvPTUwR4A)

## Architecture
```
mon_projet/                          # Nommer le projet à redéfinir ensuite dans les fichiers main...
│
├── Data/                            # 2025-10-06 Biomechanics data.xlsx à télécharger sur zenodo (cf Dépôt)
│ ├── interspe_lmer_diagnostics/     # diagnostics des modèles, hétéscédasticité, uniformité, outliers
│ └── intraspe_lmer_diagnostics/     # diagnostics des modèles, hétéscédasticité, uniformité, outliers
│ └── spatial_lmer_diagnostics/      # diagnostics des modèles, hétéscédasticité, uniformité, outliers
│
├── R/
│ ├── Analysis_main_QII/
│ │ ├── intraspecific/
│ │ ├── interspecific/
│ │ └── helpers/
│ │
│ └── dev/
│
├── Out/
│ ├── intraspe_lmer/
│ └── interspe_lmer/
│
└── docs/
```

```bash
git clone https://github.com/ton-utilisateur/ton-projet.git
cd ton-projet
