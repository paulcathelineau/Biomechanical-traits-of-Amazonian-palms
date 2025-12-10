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
mon_projet/
│
├── README.md                  # Description du projet, installation, utilisation
├── LICENSE                     # Licence du projet (MIT, GPL, etc.)
├── .gitignore                  # Fichiers/dossiers à ignorer par Git
│
├── data/                       # Données brutes ou traitées (souvent ignorées par Git)
│   ├── raw/                    # Données brutes
│   └── processed/              # Données traitées
│
├── R/                          # Scripts R
│   ├── 01_data_cleaning.R      # Nettoyage des données
│   ├── 02_data_analysis.R      # Analyse des données
│   ├── 03_plotting.R           # Génération des graphiques
│   └── utils/                  # Fonctions utilitaires
│       ├── helpers.R           # Fonctions auxiliaires
│       └── ...
│
├── outputs/                    # Résultats (graphiques, rapports, etc.)
│   ├── figures/                # Graphiques générés
│   └── reports/                # Rapports ou documents
│
├── tests/                      # Tests unitaires
│   ├── test_helpers.R          # Tests pour les fonctions utilitaires
│   └── ...
│
└── docs/                       # Documentation supplémentaire
    ├── presentation.pdf        # Présentations
    └── ...


```bash
git clone https://github.com/ton-utilisateur/ton-projet.git
cd ton-projet
