#==============================================================================
# GENERATE SYNTHETIC SEROPREVALENCE DATA — HETEROGENEITY LEVEL 50%
#==============================================================================
#
# Heterogeneity level het50 (sigma_eps = 0.194; covariates explain ≈ 50% of
# between-district FOI variance). The het10/50/90 versions differ only in their folders.
#
# Creates Stan data files with simulated seroprevalence surveys for two timing
# scenarios, applied to all 8 existing synthetic data scenarios:
#
#   Sero 2014: Pre-surveillance survey, end of 2014 (all exposure years in historical period)
#   Sero 2019: Mid-surveillance survey, end of 2019 (ages 1-4 in surveillance; ages 5+ mixed)
#
# Survey timing: surveys are dated at the END of their year, matching the
# real 2014 national survey (October–November 2014). Under the start-of-year convention below
# this means survey_year = 2015 for "sero2014" and 2020 for "sero2019" (exposure up to the end
# of 2014 / 2019). File names keep the sero2014 / sero2019 labels.
#
# Survey design (matches real 2014 Java-Bali data):
#   - 10 surveys: districts 1 and 6 of each province (2 per province × 5)
#   - Ages 1-18, individual year of age
#   - Sample size per age group: median of real 2014 survey n values
#
# Exposure year convention (from CLAUDE.md):
#   For age A in survey year Y: exposure runs from birth year (Y-A) to Y-1
#   e.g. Age 9 in 2014 → born 2005 → exposure years 2005-2013 (9 years)
#
# Outputs (16 files):
#   data/stan/synthetic/heterogeneity_50/with_sero/stan_data_scenario_{N}_sero2014.rds
#   data/stan/synthetic/heterogeneity_50/with_sero/stan_data_scenario_{N}_nocovariates_sero2014.rds
#   data/stan/synthetic/heterogeneity_50/with_sero/stan_data_scenario_{N}_sero2019.rds
#   data/stan/synthetic/heterogeneity_50/with_sero/stan_data_scenario_{N}_nocovariates_sero2019.rds
#   (for N = 1, 2, 3, 4)
#
# Run generate-synthetic-seroprevalence-het50.R BEFORE generate-noise-covariates-stan-data-het50.R
#==============================================================================

library(tidyverse)

set.seed(2025)

#==============================================================================
# 0. PATHS AND SCENARIO DEFINITIONS
#==============================================================================

true_params_path    <- "output/synthetic_dengue_data_all_scenarios_het50.rds"
sero_n_path         <- "data/processed/sero_n_2014_national.rds"   # tested per survey x age, 2014 national survey (no case data)
synthetic_stan_dir  <- "data/stan/synthetic/heterogeneity_50"
output_dir          <- "data/stan/synthetic/heterogeneity_50/with_sero"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Map scenario key → existing stan_data filename (no sero)
scenario_files <- c(
  "1"              = "stan_data_scenario_1.rds",
  "1_nocovariates" = "stan_data_scenario_1_nocovariates.rds",
  "2"              = "stan_data_scenario_2.rds",
  "2_nocovariates" = "stan_data_scenario_2_nocovariates.rds",
  "3"              = "stan_data_scenario_3.rds",
  "3_nocovariates" = "stan_data_scenario_3_nocovariates.rds",
  "4"              = "stan_data_scenario_4.rds",
  "4_nocovariates" = "stan_data_scenario_4_nocovariates.rds"
)

survey_ages <- 1:18  # individual year of age, matching real 2014 surveys

#==============================================================================
# 1. LOAD TRUE PARAMETERS
#==============================================================================

cat("Loading true parameters...\n")

synthetic_data_complete <- readRDS(true_params_path)

true_surv_foi <- synthetic_data_complete$true_params$district_foi
true_hist_foi <- synthetic_data_complete$true_params$historical_foi

cat(sprintf("  Surveillance FOI: years %d-%d, %d districts\n",
            min(true_surv_foi$year), max(true_surv_foi$year),
            n_distinct(true_surv_foi$district_id)))
cat(sprintf("  Historical FOI:   years %d-%d, %d districts\n",
            min(true_hist_foi$year_hist), max(true_hist_foi$year_hist),
            n_distinct(true_hist_foi$district_id)))

#==============================================================================
# 2. EXTRACT SAMPLE SIZE FROM REAL 2014 SEROPREVALENCE DATA
#==============================================================================

cat("\nExtracting sample sizes from real seroprevalence data...\n")

real_sero_n_vals <- as.vector(readRDS(sero_n_path))   # from script/01-data-preparation/extract-sero-sample-sizes.R
real_sero_n_vals <- real_sero_n_vals[real_sero_n_vals > 0]

n_per_age <- as.integer(median(real_sero_n_vals))

cat(sprintf("  Real surveys: %d age-group cells\n", length(real_sero_n_vals)))
cat(sprintf("  Range: [%d, %d], median: %d\n",
            min(real_sero_n_vals), max(real_sero_n_vals), n_per_age))
cat(sprintf("  Using n = %d per age group for synthetic surveys\n", n_per_age))

#==============================================================================
# 3. SELECT SURVEY DISTRICTS (districts 1 and 6 within each province)
#==============================================================================

ref_stan     <- readRDS(file.path(synthetic_stan_dir, "stan_data_scenario_1.rds"))
province_idx <- ref_stan$province_idx

survey_districts <- unlist(lapply(1:5, function(p) {
  d_in_prov <- which(province_idx == p)
  d_in_prov[c(1, 6)]
}))

cat(sprintf("\nSurvey districts (2 per province, 10 total): %s\n",
            paste(survey_districts, collapse = ", ")))
cat(sprintf("Provinces:                                    %s\n",
            paste(province_idx[survey_districts], collapse = ", ")))

#==============================================================================
# 4. HELPERS
#==============================================================================

compute_true_seroprev_by_age <- function(district_id, survey_year, ages,
                                          hist_foi, surv_foi) {
  hist_d <- hist_foi %>% filter(district_id == !!district_id)
  surv_d <- surv_foi %>% filter(district_id == !!district_id)

  map_dbl(ages, function(age) {
    birth_year     <- survey_year - age
    exposure_years <- seq(birth_year, survey_year - 1)

    hist_years   <- exposure_years[exposure_years <= 2015]
    cum_foi_hist <- if (length(hist_years) > 0)
      sum(hist_d$lam_H[hist_d$year_hist %in% hist_years])
    else 0

    surv_years   <- exposure_years[exposure_years >= 2016 & exposure_years <= 2024]
    cum_foi_surv <- if (length(surv_years) > 0)
      sum(surv_d$lam_t[surv_d$year %in% surv_years])
    else 0

    1 - exp(-4 * (cum_foi_hist + cum_foi_surv))
  })
}

build_sero_fields <- function(survey_districts, survey_year, ages,
                               n_per_age, hist_foi, surv_foi) {
  n_surveys <- length(survey_districts)
  nA        <- length(ages)

  sero_positive <- matrix(0L, nrow = n_surveys, ncol = nA)
  sero_n        <- matrix(n_per_age, nrow = n_surveys, ncol = nA)
  seroLims      <- array(0L, dim = c(n_surveys, 2, nA))

  for (s in seq_len(n_surveys)) {
    d       <- survey_districts[s]
    true_sp <- compute_true_seroprev_by_age(d, survey_year, ages, hist_foi, surv_foi)
    sero_positive[s, ] <- rbinom(nA, n_per_age, true_sp)
    for (a_idx in seq_along(ages)) {
      seroLims[s, 1, a_idx] <- ages[a_idx]
      seroLims[s, 2, a_idx] <- ages[a_idx]
    }
  }

  list(
    n_surveys       = as.integer(n_surveys),
    survey_district = as.integer(survey_districts),
    survey_year     = as.integer(rep(survey_year, n_surveys)),
    nA_sero         = as.integer(rep(nA, n_surveys)),
    nA_sero_max     = as.integer(nA),
    sero_positive   = sero_positive,
    sero_n          = sero_n,
    seroLims        = seroLims
  )
}

replace_sero_fields <- function(stan_data, sero_fields) {
  stan_data[names(sero_fields)] <- sero_fields
  stan_data
}

#==============================================================================
# 5. GENERATE SEROPREVALENCE — 2014 (pre-surveillance)
#==============================================================================

cat("\n--- Generating 2014 seroprevalence (pre-surveillance, end of 2014) ---\n")
cat("All exposure years ≤ 2015: constrain lam_H_recent and lam_H_constant\n")

sero_2014 <- build_sero_fields(
  survey_districts = survey_districts,
  survey_year      = 2015,   # end of 2014
  ages             = survey_ages,
  n_per_age        = n_per_age,
  hist_foi         = true_hist_foi,
  surv_foi         = true_surv_foi
)

cat(sprintf("  Implied seroprevalence at age 9 (n=%d): %s\n", n_per_age,
            paste(round(sero_2014$sero_positive[, 9] / n_per_age, 3), collapse = ", ")))

#==============================================================================
# 6. GENERATE SEROPREVALENCE — 2019 (mid-surveillance)
#==============================================================================

cat("\n--- Generating 2019 seroprevalence (mid-surveillance, end of 2019) ---\n")
cat("Ages 1-4: exposure 2016-2019 (lam_t only)\n")
cat("Ages 5+:  exposure spans historical + 2016-2019 (lam_H + lam_t)\n")

sero_2019 <- build_sero_fields(
  survey_districts = survey_districts,
  survey_year      = 2020,   # end of 2019
  ages             = survey_ages,
  n_per_age        = n_per_age,
  hist_foi         = true_hist_foi,
  surv_foi         = true_surv_foi
)

cat(sprintf("  Implied seroprevalence at age 9 (n=%d): %s\n", n_per_age,
            paste(round(sero_2019$sero_positive[, 9] / n_per_age, 3), collapse = ", ")))

#==============================================================================
# 7. APPLY TO ALL 8 SCENARIOS AND SAVE
#==============================================================================

cat("\n--- Writing 16 updated stan_data files ---\n")

for (sc_key in names(scenario_files)) {
  in_file   <- file.path(synthetic_stan_dir, scenario_files[sc_key])
  stan_data <- readRDS(in_file)

  out_2014 <- file.path(output_dir,
                         sub(".rds$", "_sero2014.rds", scenario_files[sc_key]))
  saveRDS(replace_sero_fields(stan_data, sero_2014), out_2014)

  out_2019 <- file.path(output_dir,
                         sub(".rds$", "_sero2019.rds", scenario_files[sc_key]))
  saveRDS(replace_sero_fields(stan_data, sero_2019), out_2019)

  cat(sprintf("  Scenario %-20s → sero2014 + sero2019 written\n", sc_key))
}

cat("\nDone. Files written to", output_dir, "\n")

#==============================================================================
# 8. VERIFICATION SUMMARY
#==============================================================================

cat("\n=== Verification: age-seroprevalence curves (district 1) ===\n")
cat("Exposure convention: age A in year Y → lam from birth year (Y-A) to Y-1\n\n")

tibble(age = survey_ages) %>%
  mutate(
    seroprev_2014 = compute_true_seroprev_by_age(survey_districts[1], 2015,
                                                   survey_ages, true_hist_foi,
                                                   true_surv_foi),
    seroprev_2019 = compute_true_seroprev_by_age(survey_districts[1], 2020,
                                                   survey_ages, true_hist_foi,
                                                   true_surv_foi)
  ) %>%
  mutate(across(starts_with("seroprev"), ~ round(.x, 3))) %>%
  print(n = 20)
