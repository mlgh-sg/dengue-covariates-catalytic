# Bayesian Hierarchical Catalytic Model for Dengue

Code and data for the manuscript *Bridging surveillance gaps in dengue: a hierarchical model
integrating mixed data sources for transmission estimation and vaccine targeting*.

## Overview

A Bayesian hierarchical catalytic model that estimates time-varying dengue force of infection
(FOI) and reporting rates for many districts in a single model run. Districts can contribute
age-stratified case data, aggregate (non-age-stratified) case totals, or both across years, and
seroprevalence surveys can be fitted jointly. The model is validated on synthetic data and
applied to 128 districts in Java and Bali, Indonesia (2016–2024).

Model features:
- Four serotypes with equal FOI; exact per-year infection probabilities
  (`S(1 − e^{−4λ})`, `M(1 − e^{−3λ})`)
- FOI on a bounded logit scale: national random walk + district AR(2) residuals + covariates
- District-specific historical FOI (national profile plus one district shift)
- Reporting rate with surveillance-capacity covariates and district random effects; relative
  reporting of primary infections (γ) by province and district
- Expected cases population-weighted over single years of age
- Negative binomial likelihoods for age-stratified and aggregate cases; binomial likelihood for
  seroprevalence (`1 − exp(−4 × cumulative FOI)`)

## Repository structure

```
├── model/
│   ├── bayesian-hierarchical-catalytic-model-covariates.stan     Main model
│   └── bayesian-hierarchical-catalytic-model-covariates-gq.stan  Generated quantities (LOO)
│
├── script/
│   ├── 00-functions.R              Shared functions, plotting theme and palettes
│   ├── 01-data-preparation/        Real data → Stan-ready format (requires case data);
│   │                               extract-sero-sample-sizes.R documents data/processed/sero_n_2014_national.rds
│   ├── 02-synthetic-data/          Synthetic data generators
│   │   ├── synthetic-data-generation-het{10,50,90}.R       Base scenarios S1–S4 (± covariates, partial covariates)
│   │   ├── generate-synthetic-seroprevalence-het{10,50,90}.R  Serosurvey variants (end of 2014 / 2019)
│   │   └── generate-noise-covariates-stan-data-het10.R     Uninformative-covariate variants
│   ├── 03-model-run/
│   │   ├── 00-config.R             Sampling settings and fit_model()
│   │   ├── run-real-*.R            The four real-data models
│   │   └── run-het-parallel.R      All synthetic fits (choose a job group)
│   └── 04-analysis/                Figures and tables (see script/04-analysis/README.md)
│       ├── figure-numbers.R        Figure/table numbering and save helpers
│       ├── helpers/                Shared data-processing functions
│       ├── main/                   Fig 1–2 (synthetic) and Fig 3–8 (real data)
│       └── supplementary/          Fig S1–S16, Table S1–S2
│
├── data/
│   ├── raw/                        District list, population, surveillance capacity, serosurveys
│   ├── processed/                  Covariates (urbanisation, elevation, rainfall, ONI) and
│   │                               2014 serosurvey sample sizes (used by the synthetic serosurvey generators)
│   ├── shapefiles/                 Province and district boundaries (geoBoundaries)
│   └── stan/
│       ├── real/                   Empty (contains non-public case data)
│       └── synthetic/heterogeneity_{10,50,90}/   Stan-ready synthetic data (+ with_sero/, noise/)
│
├── output/
│   ├── synthetic_dengue_data_all_scenarios_het{10,50,90}.rds   True synthetic parameters
│   ├── fits/                       Empty (model fits available separately, see below)
│   ├── cache/                      Empty (filled by the analysis scripts)
│   └── tables/                     Table S1 and S2 (full and manuscript versions)
│
└── figures/
    ├── main/                       Fig 1–8 (PDF, PNG)
    └── supplementary/              Fig S1–S16 (PDF, PNG)
```

## Synthetic validation design

Five provinces with ten districts each, in four data-completeness scenarios:

| Scenario | Age structure of case data |
|---|---|
| S1 | All provinces: 9 age groups |
| S2 | All provinces: 4 age groups |
| S3 | 2 provinces: 9 groups; 3 provinces: 4 groups |
| S4 | 1 province: 9 groups; 1 province: 4 groups; 3 provinces: aggregate only |

Each scenario is fitted with and without covariates. Covariates explain about 10% (het10, main
results), 50% (het50) or 90% (het90) of between-district FOI variation. Variants at het10 add a
serosurvey at the end of 2014 or 2019, an uninformative covariate, or only a subset of the true
covariates.

## Data availability

- **Dengue case data** from the Indonesian Ministry of Health routine surveillance system are not
  public and are not included (`data/stan/real/` is empty). Requests should be directed to the
  corresponding author.
- **Seroprevalence surveys** (`data/raw/`) are from published studies cited in the manuscript.
- **Covariates and population data** are included in `data/raw/` and `data/processed/`; sources
  are described in the manuscript.
- **Shapefiles** are from geoBoundaries (see `data/shapefiles/admin2/CITATION-AND-USE-geoBoundaries.txt`).
- **Model fits** are too large for GitHub and are available at: [Google Drive link to be added].
  Place them in `output/fits/` with the same folder structure.

## Requirements

- R (≥ 4.2) and [cmdstanr](https://mc-stan.org/cmdstanr/) with CmdStan (developed with 2.36)
- R packages: `tidyverse`, `posterior`, `loo`, `patchwork`, `ggrepel`, `cowplot`, `sf`, `readxl`, `binom`

## Reproducing the analysis

Open `dengue-hierarchical-catalytic-model.Rproj` so the working directory is the project root.
Analysis scripts are written to be sourced or run section by section in RStudio; settings are
plain variables at the top of each script.

**Synthetic validation** (no restricted data needed):
1. Optional: regenerate data with the scripts in `script/02-synthetic-data/` (the Stan-ready data
   are already included).
2. Fit the models with `script/03-model-run/run-het-parallel.R`, choosing a job group such as
   `het10-base`, `het10-sero`, `het10-noise`, `het10-somecov`, `het50-base` or `het90-base`
   (or download the fits).
3. Produce figures with `script/04-analysis/main/synthetic-validation-het10.R` (Fig 1–2) and the
   scripts in `script/04-analysis/supplementary/synthetic/` (Fig S1–S11).

**Real data** (fitting requires the case data; with the downloaded fits the posterior summaries
can be reproduced, but figures that use reported incidence, such as Fig 3, 8 and S13, also need
the case data):
1. `script/01-data-preparation/data-setup-hierarchical-catalytic-java-bali-seroprev.R`
2. `script/03-model-run/run-real-*.R`
3. `script/04-analysis/main/real-data-posteriors.R`, then `main/real-data-figures.R` (Fig 3–8),
   and the scripts in `script/04-analysis/supplementary/real/` (Fig S12–S16, Table S1–S2).

Figure and table numbers are set in `script/04-analysis/figure-numbers.R`; the script for each
figure is listed in `script/04-analysis/README.md`. All intervals are 90% credible intervals.

## Citation

Djaafara BA, Elyazar IR, Yosephine P, Surya A, et al. Bridging surveillance gaps in dengue: a hierarchical model integrating mixed data sources for transmission estimation and vaccine targeting. medRxiv. 2026:2026-07. [preprint] DOI:10.64898/2026.07.15.26358208
