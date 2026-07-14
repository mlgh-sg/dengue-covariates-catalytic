#==============================================================================
# GENERATE SYNTHETIC SEROPREVALENCE DATA
#==============================================================================
#
# Creates Stan data files with simulated seroprevalence surveys for two timing
# scenarios, applied to all 8 existing synthetic data scenarios:
#
#   Sero 2014: Pre-surveillance survey (all exposure years in historical period)
#   Sero 2019: Mid-surveillance survey (ages 1-3 in surveillance; ages 4+ mixed)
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
#   data/stan/synthetic/with_sero/stan_data_scenario_{N}_sero2014.rds
#   data/stan/synthetic/with_sero/stan_data_scenario_{N}_nocovariates_sero2014.rds
#   data/stan/synthetic/with_sero/stan_data_scenario_{N}_sero2019.rds
#   data/stan/synthetic/with_sero/stan_data_scenario_{N}_nocovariates_sero2019.rds
#   (for N = 1, 2, 3, 4)
#
# Does NOT overwrite any existing files.
#==============================================================================

library(tidyverse)

set.seed(2025)

#==============================================================================
# 0. PATHS AND SCENARIO DEFINITIONS
#==============================================================================

true_params_path    <- "output/synthetic_dengue_data_all_scenarios.rds"
real_stan_data_path <- "data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds"
synthetic_stan_dir  <- "data/stan/synthetic"
output_dir          <- "data/stan/synthetic/with_sero"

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

# Surveillance period FOI: district_id, province_id, year_idx, year, lam_t
true_surv_foi <- synthetic_data_complete$true_params$district_foi

# Historical FOI: district_id, province_id, year_idx_hist, year_hist, lam_H
# Covers years ~1936-2015 (80 years back from 2016)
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

real_stan  <- readRDS(real_stan_data_path)
real_sero_n_vals <- as.vector(real_stan$sero_n)
real_sero_n_vals <- real_sero_n_vals[real_sero_n_vals > 0]  # remove padding zeros

n_per_age <- as.integer(median(real_sero_n_vals))

cat(sprintf("  Real surveys: %d age-group cells\n", length(real_sero_n_vals)))
cat(sprintf("  Range: [%d, %d], median: %d\n",
            min(real_sero_n_vals), max(real_sero_n_vals), n_per_age))
cat(sprintf("  Using n = %d per age group for synthetic surveys\n", n_per_age))

#==============================================================================
# 3. SELECT SURVEY DISTRICTS (districts 1 and 6 within each province)
#==============================================================================

# Load province structure from any scenario (same across all 8)
ref_stan     <- readRDS(file.path(synthetic_stan_dir, "stan_data_scenario_1.rds"))
province_idx <- ref_stan$province_idx  # length 50: province assignment per district

survey_districts <- unlist(lapply(1:5, function(p) {
  d_in_prov <- which(province_idx == p)
  d_in_prov[c(1, 6)]  # 1st and 6th district of each province
}))

cat(sprintf("\nSurvey districts (2 per province, 10 total): %s\n",
            paste(survey_districts, collapse = ", ")))
cat(sprintf("Provinces:                                    %s\n",
            paste(province_idx[survey_districts], collapse = ", ")))

#==============================================================================
# 4. HELPERS
#==============================================================================

# Compute cumulative true FOI for district d, ages 1:A surveyed in year Y
# Returns a vector of per-age-group true seroprevalence (length = length(ages))
compute_true_seroprev_by_age <- function(district_id, survey_year, ages,
                                          hist_foi, surv_foi) {
  hist_d <- hist_foi %>% filter(district_id == !!district_id)
  surv_d <- surv_foi %>% filter(district_id == !!district_id)

  map_dbl(ages, function(age) {
    birth_year     <- survey_year - age
    exposure_years <- seq(birth_year, survey_year - 1)  # birth_year to Y-1

    # Historical component (exposure_year <= 2015)
    hist_years   <- exposure_years[exposure_years <= 2015]
    cum_foi_hist <- if (length(hist_years) > 0)
      sum(hist_d$lam_H[hist_d$year_hist %in% hist_years])
    else 0

    # Surveillance component (2016 <= exposure_year <= 2024)
    surv_years   <- exposure_years[exposure_years >= 2016 & exposure_years <= 2024]
    cum_foi_surv <- if (length(surv_years) > 0)
      sum(surv_d$lam_t[surv_d$year %in% surv_years])
    else 0

    1 - exp(-4 * (cum_foi_hist + cum_foi_surv))
  })
}

# Build complete seroprevalence Stan data fields for a given survey year
build_sero_fields <- function(survey_districts, survey_year, ages,
                               n_per_age, hist_foi, surv_foi) {
  n_surveys <- length(survey_districts)
  nA        <- length(ages)

  sero_positive <- matrix(0L, nrow = n_surveys, ncol = nA)
  sero_n        <- matrix(n_per_age, nrow = n_surveys, ncol = nA)
  seroLims      <- array(0L, dim = c(n_surveys, 2, nA))

  for (s in seq_len(n_surveys)) {
    d         <- survey_districts[s]
    true_sp   <- compute_true_seroprev_by_age(d, survey_year, ages,
                                               hist_foi, surv_foi)
    sero_positive[s, ] <- rbinom(nA, n_per_age, true_sp)

    for (a_idx in seq_along(ages)) {
      seroLims[s, 1, a_idx] <- ages[a_idx]  # lower age bound (individual year)
      seroLims[s, 2, a_idx] <- ages[a_idx]  # upper age bound (same for single year)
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

# Replace dummy seroprevalence fields in a stan_data list
replace_sero_fields <- function(stan_data, sero_fields) {
  stan_data[names(sero_fields)] <- sero_fields
  stan_data
}

#==============================================================================
# 5. GENERATE SEROPREVALENCE — 2014 (pre-surveillance)
#==============================================================================

cat("\n--- Generating 2014 seroprevalence (pre-surveillance) ---\n")
cat("All exposure years ≤ 2015: constrain lam_H_recent and lam_H_constant\n")

sero_2014 <- build_sero_fields(
  survey_districts = survey_districts,
  survey_year      = 2014,
  ages             = survey_ages,
  n_per_age        = n_per_age,
  hist_foi         = true_hist_foi,
  surv_foi         = true_surv_foi
)

# Sanity check — implied seroprevalence at age 9 across surveys
cat(sprintf("  Implied seroprevalence at age 9 (n=%d): %s\n", n_per_age,
            paste(round(sero_2014$sero_positive[, 9] / n_per_age, 3),
                  collapse = ", ")))

#==============================================================================
# 6. GENERATE SEROPREVALENCE — 2019 (mid-surveillance)
#==============================================================================

cat("\n--- Generating 2019 seroprevalence (mid-surveillance) ---\n")
cat("Ages 1-3: exposure 2016-2018 (lam_t only)\n")
cat("Ages 4+:  exposure spans historical + 2016-2018 (lam_H + lam_t)\n")

sero_2019 <- build_sero_fields(
  survey_districts = survey_districts,
  survey_year      = 2019,
  ages             = survey_ages,
  n_per_age        = n_per_age,
  hist_foi         = true_hist_foi,
  surv_foi         = true_surv_foi
)

cat(sprintf("  Implied seroprevalence at age 9 (n=%d): %s\n", n_per_age,
            paste(round(sero_2019$sero_positive[, 9] / n_per_age, 3),
                  collapse = ", ")))

#==============================================================================
# 7. APPLY TO ALL 8 SCENARIOS AND SAVE
#==============================================================================

cat("\n--- Writing 16 updated stan_data files ---\n")

for (sc_key in names(scenario_files)) {
  in_file   <- file.path(synthetic_stan_dir, scenario_files[sc_key])
  stan_data <- readRDS(in_file)

  # 2014
  out_2014 <- file.path(output_dir,
                         sub(".rds$", "_sero2014.rds", scenario_files[sc_key]))
  saveRDS(replace_sero_fields(stan_data, sero_2014), out_2014)

  # 2019
  out_2019 <- file.path(output_dir,
                         sub(".rds$", "_sero2019.rds", scenario_files[sc_key]))
  saveRDS(replace_sero_fields(stan_data, sero_2019), out_2019)

  cat(sprintf("  Scenario %-20s → sero2014 + sero2019 written\n", sc_key))
}

cat("\nDone. Files written to data/stan/synthetic/with_sero/\n")

#==============================================================================
# 8. VERIFICATION SUMMARY
#==============================================================================

cat("\n=== Verification: age-seroprevalence curves (district 1) ===\n")
cat("Exposure convention: age A in year Y → lam from birth year (Y-A) to Y-1\n\n")

tibble(age = survey_ages) %>%
  mutate(
    seroprev_2014 = compute_true_seroprev_by_age(survey_districts[1], 2014,
                                                   survey_ages, true_hist_foi,
                                                   true_surv_foi),
    seroprev_2019 = compute_true_seroprev_by_age(survey_districts[1], 2019,
                                                   survey_ages, true_hist_foi,
                                                   true_surv_foi)
  ) %>%
  mutate(across(starts_with("seroprev"), ~ round(.x, 3))) %>%
  print(n = 20)
