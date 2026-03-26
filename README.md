# Dodo Beak Morphospace Analysis

Group project for the Ornithology course at the University of Copenhagen (2026).

This study investigates whether the Dodo (*Raphus cucullatus*) beak represents a simple allometric scaling of the pigeon beak, and predicts its trophic niche from beak shape using geometric morphometrics and machine learning.

Two Dodo specimens were analysed:
- **Copenhagen specimen** — Natural History Museum of Denmark (NHMD)
- **Oxford specimen** — Oxford University Museum of Natural History

## Analysis overview

The script is divided into four parts:

| Part | Description |
|------|-------------|
| A | Inter-observer reliability — PCA and Procrustes distances between group members' landmark placements on each specimen |
| B | Dodo in avian morphospace — Procrustes superimposition against the MarkMyBird (MMB) reference dataset, PCA, and proximity to nearest species |
| C | Columbidae comparison — Mahalanobis distance test of whether the Dodo falls within the pigeon morphospace |
| D | Trophic niche prediction — Random forest classification using AVONET trophic categories, and bird family proximity analysis |

## Data

| File / Folder | Description |
|---|---|
| `Data/CPH/` | Observer landmark files (`.fcsv`) for the Copenhagen specimen |
| `Data/Oxford/` | Observer landmark files (`.fcsv`) for the Oxford specimen |
| `Data/MarkMyBird_all.tps` | MarkMyBird 3D beak landmark dataset (stored via Git LFS) |
| `Data/AVONET Supplementary dataset 1-2.csv` | AVONET morphological and ecological trait database |
| `Data/MMB_species.csv` | Species metadata for the MMB dataset |
| `Output/meanShape.csv` | Mean landmark configuration for each Dodo specimen |
| `Output/pcScores.csv` | PC scores for all specimens |

### Data sources

- **MarkMyBird (MMB):** Cooney, C.R. et al. (2017). *Mega-evolutionary dynamics of the adaptive radiation of birds*, Nature, 542, 344–347. doi:10.1038/nature21074. The `.tps` file is stored via Git LFS due to its size (~114 MB).
- **AVONET:** Tobias, J.A. et al. (2022). *AVONET: morphological, ecological and geographical data for all birds*, Ecology Letters.

## Requirements

- R (≥ 4.0)
- RStudio (recommended)

### R packages

```r
install.packages(c("ggplot2", "geomorph", "tidyverse", "abind",
                   "dplyr", "readr", "randomForest", "tidyr"))
```

> **macOS Tahoe or newer:** OpenGL is not available. The script sets `RGL_USE_NULL = TRUE` automatically before loading `geomorph`, so no manual workaround is needed.

## How to run

1. Clone the repository (Git LFS must be installed to download the `.tps` file):
   ```bash
   git clone https://github.com/sveppalicious/dodo-beak-morphospace.git
   ```
2. Open `dodo_analysis.R` in RStudio.
3. Run the script top to bottom. The working directory is set automatically from the script location.

All plots are rendered inline. Intermediate outputs are written to `Output/`.

## Authors

Amalie, Amelia, David, Koda, Lorenzo, Mette, Sverrir — University of Copenhagen, Ornithology 2026
