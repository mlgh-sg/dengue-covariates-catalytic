#==============================================================================
# REAL DATA ANALYSIS: JAVA-BALI DENGUE HIERARCHICAL CATALYTIC MODEL
# Force of Infection, Reporting Rate, and Seroprevalence Estimates
#==============================================================================
#
# This script performs comprehensive analysis of the hierarchical catalytic
# model fitted to real dengue surveillance data from Java-Bali, Indonesia.
#
# Study area: 7 provinces, 128 districts
# Time period: 2016-2024
# Data types: Age-stratified cases, aggregate cases, seroprevalence surveys
#
# OUTPUTS:
# --------
# Main manuscript figures (figures/main/):
#   - Fig 3: Study overview & data availability
#   - Fig 4: Fundamental model estimates (baseline FOI, reporting rate, covariate effects)
#   - Fig 5: FOI spatial & temporal patterns
#   - Fig 6: Reporting rate & surveillance
#   - Fig 7: Seroprevalence validation & vaccine eligibility
#
# Supplementary figures (figures/supplementary/):
#   - Model diagnostics (S1-S3)
#   - FOI by province (S19-S11)
#   - Reporting rate by province (S27-S19)
#   - Seroprevalence details (S20-S22)
#   - Model comparison details (S23-S26)
#
# Summary tables (output/tables/):
#   - Parameter estimates by district
#   - Model comparison metrics
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(posterior)
library(bayesplot)
library(patchwork)
library(LaplacesDemon)
library(binom)
library(sf)
library(readxl)
library(ggrepel)

source("script/00-functions.R")

# Province names and metadata
provinces_name <- c(

  "DKI JAKARTA", "JAWA BARAT", "JAWA TENGAH",

  "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI"
)

province_labels <- c(

  "DKI JAKARTA" = "Jakarta",
  "JAWA BARAT" = "West Java",
  "JAWA TENGAH" = "Central Java",
  "DAERAH ISTIMEWA YOGYAKARTA" = "Yogyakarta",
  "JAWA TIMUR" = "East Java",
  "BANTEN" = "Banten",
  "BALI" = "Bali"
)

# Province order (west to east)
province_order <- c("Banten", "Jakarta", "West Java", "Central Java",
                    "Yogyakarta", "East Java", "Bali")

# Age grouping by province (9 = 9 groups, 4 = 4 groups, 0 = aggregate)
provinces_age_groups <- c(9, 4, 4, 4, 0, 4, 4)
names(provinces_age_groups) <- provinces_name

# Years
years_data <- 2016:2024
years_recent <- 2015:2006
years_constant <- 2005:1990

# Model labels for comparison
model_labels <- c(

  "cov + sero" = "Full model",
  "nocov + sero" = "No covariates",
  "cov + nosero" = "No seroprevalence",
  "nocov + nosero" = "Case data only"
)

# Color palette for models
model_colors <- c(

  "Full model" = "#386cb0",
  "No covariates" = "#fdb462",
  "No seroprevalence" = "#7fc97f",
  "Case data only" = "#ef3b2c"
)

# Color palette for provinces
province_colors <- c(
  "Jakarta" = "#386cb0",
  "West Java" = "#fdb462",
  "Central Java" = "#7fc97f",
  "Yogyakarta" = "#ef3b2c",
  "East Java" = "#662506",
  "Banten" = "#984ea3",
  "Bali" = "#a6cee3"
)

#==============================================================================
# 1. LOAD DATA AND MODEL FITS
#==============================================================================

cat("Loading data and model fits...\n")

# Admin2 list for district information
admin2_list <- read_csv("data/raw/admin2_list.csv") %>% janitor::clean_names()

# Stan data for each model scenario
stan_data <- list(
  `cov + sero` = readRDS("data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds"),
  `nocov + sero` = readRDS("data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_seroprevalence.rds"),
  `cov + nosero` = readRDS("data/stan/real/stan_data_hierarchical_covariates_all_java_bali_noseroprevalence.rds"),
  `nocov + nosero` = readRDS("data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_noseroprevalence.rds")
)

# Model fits
fits <- list(
  `cov + sero` = readRDS("output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds"),
  `nocov + sero` = readRDS("output/fits/real/fit_proper_model_nocovariates_java_bali_seroprevalence.rds"),
  `cov + nosero` = readRDS("output/fits/real/fit_proper_model_covariates_java_bali_noseroprevalence.rds"),
  `nocov + nosero` = readRDS("output/fits/real/fit_proper_model_nocovariates_java_bali_noseroprevalence.rds")
)

# Create district lookup table
district_lookup <- admin2_list %>%
  filter(admin1 %in% provinces_name) %>%
  group_by(admin1) %>%
  mutate(district_idx_in_prov = row_number()) %>%
  ungroup() %>%
  mutate(district_idx = row_number()) %>%
  select(district_idx, idadmin1, idadmin2, admin1, admin2, district_idx_in_prov, region) %>%
  mutate(admin1_label = factor(province_labels[admin1], levels = province_order))

n_districts <- nrow(district_lookup)
n_provinces <- length(provinces_name)
n_years <- length(years_data)

cat(paste0("  Loaded data for ", n_districts, " districts across ", n_provinces, " provinces\n"))
cat("Data and model fits loaded successfully.\n")

# Population data
pop_by_age <- bind_rows(readRDS("data/raw/pop_age_simplegrowth_2009_2024.rds")) %>% 
  left_join(district_lookup) %>% 
  filter(region=="JAVA & BALI") %>% 
  filter(year %in% years_data) %>% 
  arrange(idadmin2,year) %>% 
  dplyr::select(district_idx, idadmin1, idadmin2, admin1, admin2, district_idx_in_prov, region, everything())

pop_all <- pop_by_age %>% 
  group_by(district_idx, idadmin1, idadmin2, admin1, admin2, district_idx_in_prov, region, year) %>% 
  summarise(pop=sum(pop))

# Total case data
data_total_by_admin2 <- read_excel("data/raw/dengue-total-yearly-admin2.xlsx") %>%
  left_join(district_lookup) 

#==============================================================================
# 2. LOAD SHAPEFILE (PLACEHOLDER)
#==============================================================================

cat("Loading shapefile...\n")

# PLACEHOLDER: Load shapefile when available
# The shapefile should have a column 'idadmin2' for joining with district_lookup
#
# Example code when shapefile is available:
shapefile_path <- "data/shapefiles/admin2/admin2.shp"
if (file.exists(shapefile_path)) {
  district_sf <- st_read(shapefile_path) %>%
    mutate(idadmin2=A2C_BPS) %>% 
    left_join(district_lookup, by = "idadmin2") %>% 
    filter(region=="JAVA & BALI")
  shapefile_available <- TRUE
} else {
  shapefile_available <- FALSE
}

if (!shapefile_available) {
  cat("  NOTE: Shapefile not available. Map figures will be skipped.\n")
  cat("  To enable maps, provide a shapefile with 'idadmin2' column for joining.\n")
}

province_lookup <- district_lookup %>% 
  select(idadmin1,admin1,region) %>% 
  unique()
province_shapefile_path <- "data/shapefiles/admin1/admin1_38.shp"
province_sf <- st_read(province_shapefile_path) %>% 
  filter(region=="JAVA & BALI")

#==============================================================================
# 3. EXTRACT POSTERIORS - PRIMARY MODEL (FULL MODEL: cov + sero)
#==============================================================================

cat("Extracting posteriors from primary model (Full model)...\n")

primary_model <- "cov + sero"
primary_fit <- fits[[primary_model]]
primary_data <- stan_data[[primary_model]]
primary_draws <- primary_fit$draws

#------------------------------------------------------------------------------
# 3.1 Baseline FOI (Java-wide temporal pattern)
#------------------------------------------------------------------------------

baseline_foi <- primary_fit$summary %>%
  filter(grepl("^baseline_foi_logit\\[", variable)) %>%
  mutate(
    year_idx = as.integer(str_extract(variable, "\\d+")),
    year = years_data[year_idx],
    foi_median = invlogit(median),
    foi_q5 = invlogit(q5),
    foi_q95 = invlogit(q95)
  ) %>%
  select(year, foi_median, foi_q5, foi_q95)

#------------------------------------------------------------------------------
# 3.2 District-level FOI (lam_t)
#------------------------------------------------------------------------------

foi_district <- primary_fit$summary %>%
  filter(grepl("^lam_t\\[", variable)) %>%
  mutate(
    indices = str_extract(variable, "\\[.*\\]"),
    indices = str_remove_all(indices, "[\\[\\]]")
  ) %>%
  separate(indices, into = c("district_idx", "year_idx"), sep = ",", convert = TRUE) %>%
  mutate(year = years_data[year_idx]) %>%
  left_join(district_lookup, by = "district_idx") %>%
  select(district_idx, idadmin2, admin1, admin2, year_idx, year,
         foi_median = median, foi_q5 = q5, foi_q95 = q95) %>%
  mutate(admin1_label = factor(province_labels[admin1], levels = province_order))

# Mean FOI by district (across years) - computed from posterior draws
n_samples_agg <- 500
n_draws_total <- ndraws(primary_draws)
sample_idx_agg <- sample(1:n_draws_total, min(n_samples_agg, n_draws_total))

foi_district_mean <- map_dfr(1:n_districts, function(d) {
  # Get FOI draws for all years for this district
  foi_draws_district <- sapply(1:n_years, function(t) {
    param_name <- paste0("lam_t[", d, ",", t, "]")
    as.vector(primary_draws[, , param_name])[sample_idx_agg]
  })
  # Mean across years for each draw, then summarize
  foi_mean_draws <- rowMeans(foi_draws_district)
  tibble(
    district_idx = d,
    foi_mean = median(foi_mean_draws),
    foi_mean_q5 = quantile(foi_mean_draws, 0.05),
    foi_mean_q95 = quantile(foi_mean_draws, 0.95)
  )
}) %>%
  left_join(district_lookup, by = "district_idx") %>%
  mutate(admin1_label = factor(province_labels[admin1], levels = province_order))

# FOI by province (aggregated) - population-weighted from posterior draws
foi_province <- map_dfr(provinces_name, function(prov) {
  prov_districts <- district_lookup %>% filter(admin1 == prov) %>% pull(district_idx)

  map_dfr(1:n_years, function(t) {
    year_val <- years_data[t]
    # Get population weights for this province-year
    pop_weights <- pop_all %>%
      filter(district_idx %in% prov_districts, year == year_val) %>%
      arrange(district_idx)

    # Get FOI draws for all districts in province
    foi_draws_prov <- sapply(prov_districts, function(d) {
      param_name <- paste0("lam_t[", d, ",", t, "]")
      as.vector(primary_draws[, , param_name])[sample_idx_agg]
    })

    # Population-weighted mean for each draw
    pop_vec <- pop_weights$pop
    foi_weighted_draws <- apply(foi_draws_prov, 1, function(row) {
      weighted.mean(row, pop_vec)
    })

    tibble(
      admin1 = prov,
      admin1_label = factor(province_labels[prov], levels = province_order),
      year = year_val,
      foi_median = median(foi_weighted_draws),
      foi_q25 = quantile(foi_weighted_draws, 0.25),
      foi_q75 = quantile(foi_weighted_draws, 0.75),
      foi_q5 = quantile(foi_weighted_draws, 0.05),
      foi_q95 = quantile(foi_weighted_draws, 0.95)
    )
  })
})

#------------------------------------------------------------------------------
# 3.3 Reporting rate (rho)
#------------------------------------------------------------------------------

rho_district <- primary_fit$summary %>%
  filter(grepl("^rho\\[", variable)) %>%
  mutate(district_idx = as.integer(str_extract(variable, "\\d+"))) %>%
  left_join(district_lookup, by = "district_idx") %>%
  select(district_idx, idadmin2, admin1, admin2,
         rho_median = median, rho_q5 = q5, rho_q95 = q95) %>%
  mutate(admin1_label = province_labels[admin1])

# Rho by province (aggregated) - population-weighted from posterior draws
# Use most recent year (2024) for population weights
rho_province <- map_dfr(provinces_name, function(prov) {
  prov_districts <- district_lookup %>% filter(admin1 == prov) %>% pull(district_idx)

  # Get population weights (use 2024)
  pop_weights <- pop_all %>%
    filter(district_idx %in% prov_districts, year == 2024) %>%
    arrange(district_idx)

  # Get rho draws for all districts in province
  rho_draws_prov <- sapply(prov_districts, function(d) {
    param_name <- paste0("rho[", d, "]")
    as.vector(primary_draws[, , param_name])[sample_idx_agg]
  })

  # Population-weighted mean for each draw
  pop_vec <- pop_weights$pop
  rho_weighted_draws <- apply(rho_draws_prov, 1, function(row) {
    weighted.mean(row, pop_vec)
  })

  tibble(
    admin1 = prov,
    admin1_label = province_labels[prov],
    rho_median = median(rho_weighted_draws),
    rho_q25 = quantile(rho_weighted_draws, 0.25),
    rho_q75 = quantile(rho_weighted_draws, 0.75),
    rho_q5 = quantile(rho_weighted_draws, 0.05),
    rho_q95 = quantile(rho_weighted_draws, 0.95),
    n_districts = length(prov_districts)
  )
})

#------------------------------------------------------------------------------
# 3.4 Gamma (relative reporting for primary infections)
#------------------------------------------------------------------------------

gamma_district <- primary_fit$summary %>%
  filter(grepl("^gamma\\[", variable)) %>%
  mutate(district_idx = as.integer(str_extract(variable, "\\d+"))) %>%
  left_join(district_lookup, by = "district_idx") %>%
  select(district_idx, idadmin2, admin1, admin2,
         gamma_median = median, gamma_q5 = q5, gamma_q95 = q95) %>%
  mutate(admin1_label = province_labels[admin1])

#------------------------------------------------------------------------------
# 3.5 Covariate coefficients
#------------------------------------------------------------------------------

covariate_foi <- primary_fit$summary %>%
  filter(variable %in% c("alpha_X_prov[1]",
                         "alpha_X_dist[1]", "alpha_X_dist[2]", "alpha_X_dist[3]")) %>%
  mutate(
    covariate = c("ONI (prov)",
                  "Urbanisation (dist)", "Elevation (dist)", "Rainfall (dist)"),
    type = "FOI"
  ) %>%
  select(covariate, type, median, q5, q95)

covariate_rho <- primary_fit$summary %>%
  filter(variable %in% c("alpha_surv_prov", "alpha_surv_dist")) %>%
  mutate(
    covariate = c("Surveillance capacity (prov)", "Surveillance capacity (dist)"),
    type = "Reporting"
  ) %>%
  select(covariate, type, median, q5, q95)

covariate_all <- bind_rows(covariate_foi, covariate_rho)

#------------------------------------------------------------------------------
# 3.6 Baseline reporting rate
#------------------------------------------------------------------------------

baseline_rho <- primary_fit$summary %>%
  filter(variable == "baseline_rho_logit") %>%
  mutate(
    rho_median = invlogit(median),
    rho_q5 = invlogit(q5),
    rho_q95 = invlogit(q95)
  ) %>%
  select(rho_median, rho_q5, rho_q95)

cat("Posterior extraction complete.\n")

#==============================================================================
# 4. EXTRACT POSTERIORS - ALL MODELS (FOR COMPARISON)
#==============================================================================

cat("Extracting posteriors from all models for comparison...\n")

#------------------------------------------------------------------------------
# 4.1 Baseline FOI comparison
#------------------------------------------------------------------------------

baseline_foi_comparison <- map_dfr(names(fits), function(model_name) {
  fits[[model_name]]$summary %>%
    filter(grepl("^baseline_foi_logit\\[", variable)) %>%
    mutate(
      year_idx = as.integer(str_extract(variable, "\\d+")),
      year = years_data[year_idx],
      foi_median = invlogit(median),
      foi_q5 = invlogit(q5),
      foi_q95 = invlogit(q95),
      model = model_name,
      model_label = model_labels[model_name]
    ) %>%
    select(model, model_label, year, foi_median, foi_q5, foi_q95)
})

#------------------------------------------------------------------------------
# 4.2 FOI comparison by district
#------------------------------------------------------------------------------

foi_comparison <- map_dfr(names(fits), function(model_name) {
  fits[[model_name]]$summary %>%
    filter(grepl("^lam_t\\[", variable)) %>%
    mutate(
      indices = str_extract(variable, "\\[.*\\]"),
      indices = str_remove_all(indices, "[\\[\\]]")
    ) %>%
    separate(indices, into = c("district_idx", "year_idx"), sep = ",", convert = TRUE) %>%
    mutate(
      year = years_data[year_idx],
      model = model_name,
      model_label = model_labels[model_name]
    ) %>%
    left_join(district_lookup, by = "district_idx") %>%
    select(model, model_label, district_idx, idadmin2, admin1, admin2, year,
           foi_median = median, foi_q5 = q5, foi_q95 = q95)
})

#------------------------------------------------------------------------------
# 4.3 Reporting rate comparison
#------------------------------------------------------------------------------

rho_comparison <- map_dfr(names(fits), function(model_name) {
  fits[[model_name]]$summary %>%
    filter(grepl("^rho\\[", variable)) %>%
    mutate(
      district_idx = as.integer(str_extract(variable, "\\d+")),
      model = model_name,
      model_label = model_labels[model_name]
    ) %>%
    left_join(district_lookup, by = "district_idx") %>%
    select(model, model_label, district_idx, idadmin2, admin1, admin2,
           rho_median = median, rho_q5 = q5, rho_q95 = q95)
})

# Baseline reporting rate comparison
baseline_rho_compare <- map_dfr(names(fits), function(model_name) {
  fits[[model_name]]$summary %>%
    filter(variable == "baseline_rho_logit") %>%
    mutate(
      model = model_name,
      model_label = model_labels[model_name],
      rho_median = invlogit(median),
      rho_q5 = invlogit(q5),
      rho_q95 = invlogit(q95)
    ) %>%
    select(model_label, rho_median, rho_q5, rho_q95)
})

#------------------------------------------------------------------------------
# 4.4 Covariate coefficients comparison (models with covariates only)
#------------------------------------------------------------------------------

covariate_comparison <- map_dfr(c("cov + sero", "cov + nosero"), function(model_name) {
  fit_summary <- fits[[model_name]]$summary

  bind_rows(
    fit_summary %>%
      filter(variable %in% c("alpha_X_prov[1]",
                             "alpha_X_dist[1]", "alpha_X_dist[2]", "alpha_X_dist[3]")) %>%
      mutate(
        covariate = c("ONI (prov)",
                      "Urbanisation (dist)", "Elevation (dist)", "Rainfall (dist)"),
        type = "FOI"
      ),
    fit_summary %>%
      filter(variable %in% c("alpha_surv_prov", "alpha_surv_dist")) %>%
      mutate(
        covariate = c("Surveillance (prov)", "Surveillance (dist)"),
        type = "Reporting"
      )
  ) %>%
    mutate(
      model = model_name,
      model_label = model_labels[model_name]
    ) %>%
    select(model, model_label, covariate, type, median, q5, q95)
})

cat("Model comparison extraction complete.\n")

#==============================================================================
# 5. CALCULATE SEROPREVALENCE
#==============================================================================

cat("Calculating seroprevalence estimates...\n")

#' Calculate seroprevalence at a given age from FOI posteriors
#' @param draws Posterior draws object
#' @param district_idx District index
#' @param target_year Year for seroprevalence calculation
#' @param target_age Age for seroprevalence calculation
#' @param n_samples Number of posterior samples to use
calculate_seroprev <- function(draws, district_idx, target_year, target_age, n_samples = 500) {
  
  n_draws <- ndraws(draws)
  sample_idx <- sample(1:n_draws, min(n_samples, n_draws))

  foi_samples <- matrix(0, nrow = length(sample_idx), ncol = target_age)

  for (age in 1:target_age) {
    # Exposure from birth year to year before observation (survey at beginning of year)
    exposure_year <- target_year - target_age + age - 1

    if (exposure_year >= 2016 && exposure_year <= 2024) {
      year_idx <- exposure_year - 2015
      param_name <- paste0("lam_t[", district_idx, ",", year_idx, "]")
      foi_samples[, age] <- as.vector(draws[, , param_name])[sample_idx]
    } else if (exposure_year >= 2006 && exposure_year <= 2015) {
      recent_idx <- 2016 - exposure_year
      param_name <- paste0("lam_H_recent[", district_idx, ",", recent_idx, "]")
      foi_samples[, age] <- as.vector(draws[, , param_name])[sample_idx]
    } else {
      foi_samples[, age] <- as.vector(draws[, , "lam_H_constant"])[sample_idx]
    }
  }

  cumulative_foi <- rowSums(foi_samples)
  seroprev_samples <- 1 - exp(-4 * cumulative_foi)

  tibble(
    seroprev_median = median(seroprev_samples),
    seroprev_q5 = quantile(seroprev_samples, 0.05),
    seroprev_q95 = quantile(seroprev_samples, 0.95)
  )
}

#------------------------------------------------------------------------------
# 5.1 Seroprevalence at age 9 for all districts (2024)
#------------------------------------------------------------------------------

cat("  Calculating seroprevalence at age 9 for all districts...\n")

seroprev_age9_2024 <- map_dfr(1:n_districts, function(d) {
  result <- calculate_seroprev(primary_draws, d, 2024, 9)
  result %>%
    mutate(district_idx = d, year = 2024, age = 9)
}) %>%
  left_join(district_lookup, by = "district_idx") %>%
  mutate(admin1_label = factor(province_labels[admin1], levels = province_order))

#------------------------------------------------------------------------------
# 5.2 Seroprevalence by age (1-15) for all districts (2024)
#------------------------------------------------------------------------------

cat("  Calculating seroprevalence for ages 1-15...\n")

seroprev_by_age_2024 <- map_dfr(1:15, function(age) {
  cat(paste0("    Age ", age, "...\n"))
  map_dfr(1:n_districts, function(d) {
    result <- calculate_seroprev(primary_draws, d, 2024, age)
    result %>%
      mutate(district_idx = d, year = 2024, age = age)
  })
}) %>%
  left_join(district_lookup, by = "district_idx") %>%
  mutate(admin1_label = factor(province_labels[admin1], levels = province_order))

# Aggregate seroprevalence by province - population-weighted from posterior draws
cat("  Calculating population-weighted province seroprevalence...\n")

seroprev_by_age_province <- map_dfr(provinces_name, function(prov) {
  prov_districts <- district_lookup %>% filter(admin1 == prov) %>% pull(district_idx)

  # Get population weights (use 2024)
  pop_weights <- pop_all %>%
    filter(district_idx %in% prov_districts, year == 2024) %>%
    arrange(district_idx)
  pop_vec <- pop_weights$pop

  map_dfr(1:15, function(age_val) {
    # For each district, calculate seroprevalence draws
    seroprev_draws_prov <- sapply(prov_districts, function(d) {
      # Reconstruct FOI for this age
      foi_samples <- matrix(0, nrow = length(sample_idx_agg), ncol = age_val)
      for (a in 1:age_val) {
        exposure_year <- 2024 - age_val + a - 1
        if (exposure_year >= 2016 && exposure_year <= 2024) {
          year_idx <- exposure_year - 2015
          param_name <- paste0("lam_t[", d, ",", year_idx, "]")
          foi_samples[, a] <- as.vector(primary_draws[, , param_name])[sample_idx_agg]
        } else if (exposure_year >= 2006 && exposure_year <= 2015) {
          recent_idx <- 2016 - exposure_year
          param_name <- paste0("lam_H_recent[", d, ",", recent_idx, "]")
          foi_samples[, a] <- as.vector(primary_draws[, , param_name])[sample_idx_agg]
        } else {
          foi_samples[, a] <- as.vector(primary_draws[, , "lam_H_constant"])[sample_idx_agg]
        }
      }
      cumulative_foi <- rowSums(foi_samples)
      1 - exp(-4 * cumulative_foi)
    })

    # Population-weighted mean for each draw
    seroprev_weighted_draws <- apply(seroprev_draws_prov, 1, function(row) {
      weighted.mean(row, pop_vec)
    })

    tibble(
      admin1 = prov,
      admin1_label = factor(province_labels[prov], levels = province_order),
      age = age_val,
      seroprev_median = median(seroprev_weighted_draws),
      seroprev_q25 = quantile(seroprev_weighted_draws, 0.25),
      seroprev_q75 = quantile(seroprev_weighted_draws, 0.75),
      seroprev_q5 = quantile(seroprev_weighted_draws, 0.05),
      seroprev_q95 = quantile(seroprev_weighted_draws, 0.95)
    )
  })
})

cat("Seroprevalence calculation complete.\n")

#==============================================================================
# 6. POSTERIOR PREDICTIVE - CASES
#==============================================================================

cat("Extracting posterior predictive cases...\n")

# Use helper function from 00-functions.R if available
# Otherwise extract directly
cases_observed_vs_predicted <- summarise_posterior_cases(
  primary_data, primary_fit, provinces_name
)

cat("Posterior predictive extraction complete.\n")

#==============================================================================
# MAIN MANUSCRIPT FIGURES
#==============================================================================

cat("\n")
cat("=================================================================\n")
cat("CREATING MAIN MANUSCRIPT FIGURES\n")
cat("=================================================================\n")

#==============================================================================
# FIGURE 3: STUDY OVERVIEW & DATA AVAILABILITY
#==============================================================================
#
# MANUSCRIPT CAPTION:
# Figure 3. Study overview and dengue surveillance in Java-Bali, Indonesia (2016-2024).
# A) Map of the study area showing 7 provinces and 128 districts.
# B) Annual reported dengue cases by province.
# C) Dengue incidence rate per 100,000 population by province.
# D) Serosurvey locations, years, and sample sizes used for model validation.
#
#==============================================================================

cat("Creating Figure 3: Study overview...\n")

#------------------------------------------------------------------------------
# Panel A: Study area map
#------------------------------------------------------------------------------
fig3_map <- ggplot(district_sf) +
  geom_sf(aes(fill = admin1_label), color = "white", size = 0.1) +
  scale_fill_manual(values = province_colors) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  theme_Publication(base_size = 8) +
  labs(fill = "Provinces", tag = "A") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.7, 0.85),
        legend.background = element_rect(fill = "transparent"))

#------------------------------------------------------------------------------
# Panels B & C: Reported cases and incidence rate over time
#------------------------------------------------------------------------------
# Prepare data
cases_by_province_year <- data_total_by_admin2 %>%
  filter(region == "JAVA & BALI") %>%
  select(district_idx, admin1, admin1_label, year, cases) %>%
  group_by(admin1, admin1_label, year) %>%
  summarise(cases = sum(cases)) %>% ungroup() %>%
  left_join(pop_all %>%
              group_by(idadmin1,admin1,year) %>%
              summarise(pop=sum(pop)) %>% ungroup()) %>%
  mutate(incidence=cases/pop*100000)

# Panel B: Reported cases
fig3_cases <- ggplot(cases_by_province_year,
                     aes(x=year, y=cases, col=admin1_label, group=admin1_label)) +
  geom_line(linewidth=1) +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Reported cases", col = NULL, tag = "B") +
  scale_colour_manual(values = province_colors) +
  scale_y_continuous(labels = scales::comma) +
  theme(legend.position = "none")

# Panel C: Incidence rate
fig3_incidence <- ggplot(cases_by_province_year,
                         aes(x=year, y=incidence, col=admin1_label, group=admin1_label)) +
  geom_line(linewidth=1) +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Incidence rate per 100,000", col = NULL, tag = "C") +
  scale_colour_manual(values = province_colors) +
  theme(legend.position = "none")

# Shared legend for B and C
fig3_legend <- ggplot(cases_by_province_year,
                      aes(x=year, y=cases, col=admin1_label, group=admin1_label)) +
  geom_line(linewidth=1) +
  scale_colour_manual(values = province_colors) +
  guides(color = guide_legend(nrow = 1)) +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom",
        legend.background = element_rect(fill = "transparent"),
        legend.title = element_blank())

library(cowplot)
shared_legend <- get_legend(fig3_legend)

# Combine B and C with shared legend
fig3_middle <- (fig3_cases | fig3_incidence) / shared_legend +
  plot_layout(heights = c(1, 0.1))

#------------------------------------------------------------------------------
# Panel D: Serosurvey locations
#------------------------------------------------------------------------------
# Summarize serosurvey data by district
seroprev_by_district <- seroprev_observed %>%
  group_by(district_idx, admin2, admin1_label, year) %>%
  summarise(
    total_tested = sum(tests),
    n_age_groups = n(),
    .groups = "drop"
  )

# Calculate district centroids for survey locations
district_centroids <- district_sf %>%
  st_make_valid() %>%
  st_centroid(of_largest_polygon = TRUE) %>%
  st_coordinates() %>%
  as.data.frame() %>%
  bind_cols(district_sf %>% st_drop_geometry() %>% select(district_idx)) %>%
  rename(lon = X, lat = Y)

# Merge with serosurvey data
seroprev_spatial <- seroprev_by_district %>%
  left_join(district_centroids, by = "district_idx")
seroprev_spatial[seroprev_spatial$admin2=="KOTA DENPASAR" &
                   seroprev_spatial$year==2014,7] <- 115

# Panel D: Serosurvey map
fig3_serosurvey <- ggplot() +
  geom_sf(data = district_sf, fill = "gray95", color = "white", size = 0.3) +
  geom_sf(data = district_sf %>%
            filter(district_idx %in% seroprev_by_district$district_idx),
          fill = "gray85", color = "white", size = 0.3) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  geom_point(data = seroprev_spatial %>%
               mutate(size_cat = cut(total_tested,
                                    breaks = c(0, 300, 500, Inf),
                                    labels = c("~100", "~300", "~500"))),
             aes(x = lon, y = lat, size = size_cat, color = as.factor(year)),
             alpha = 0.8) +
  scale_size_manual(name = "Sample size",
                    values = c("~100" = 3, "~300" = 5, "~500" = 7)) +
  scale_color_manual(name = "Survey year",
                     values = c("2014" = "#e41a1c",
                               "2016" = "#377eb8",
                               "2020" = "#4daf4a")) +
  theme_Publication(base_size = 8) +
  labs(tag = "D", x = NULL, y = NULL) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.7, 0.85),
        legend.box = "vertical",
        legend.background = element_rect(fill = "transparent"),
        panel.grid = element_blank()) +
  guides(size = guide_legend(order = 2, nrow = 1),
         color = guide_legend(order = 1, nrow = 1,
                             override.aes = list(size = 4)))

#------------------------------------------------------------------------------
# Combine all panels
#------------------------------------------------------------------------------
fig3 <- fig3_map / fig3_middle / fig3_serosurvey +
  plot_layout(heights = c(1, 0.85, 1))

ggsave("figures/main/fig3_study_overview.pdf", fig3,
       width = 18.4, height = 18, dpi = 300, unit = "cm")
ggsave("figures/main/fig3_study_overview.png", fig3,
       width = 18.4, height = 18, dpi = 300, unit = "cm")

cat("Figure 3 saved.\n")

#==============================================================================
# FIGURE 4: FUNDAMENTAL MODEL ESTIMATES
#==============================================================================
#
# MANUSCRIPT CAPTION:
# Figure 4. Fundamental model parameter estimates from the Bayesian hierarchical catalytic model.
# A) Java-Bali baseline force of infection (FOI) trajectory (2016-2024) compared across four model scenarios.
# B) Java-Bali baseline reporting rate compared across four model scenarios.
# C) Covariate effects on force of infection (models with covariates only: Full model vs No seroprevalence).
# D) Covariate effects on reporting rate (models with covariates only: Full model vs No seroprevalence).
#
#==============================================================================

cat("Creating Figure 4: Fundamental model estimates...\n")

#------------------------------------------------------------------------------
# Panel A: Baseline FOI trajectory (all 4 models)
#------------------------------------------------------------------------------
fig4a_baseline_foi <- baseline_foi_comparison %>%
  ggplot(aes(x = year, y = foi_median, color = model_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  geom_ribbon(aes(ymin = foi_q5, ymax = foi_q95, fill = model_label),
              alpha = 0.2, color = NA) +
  scale_color_manual(values = model_colors) +
  scale_fill_manual(values = model_colors) +
  scale_x_continuous(breaks = years_data) +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Baseline FOI (per serotype)", color = NULL, fill = NULL, tag = "A") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.65, 0.85),
        legend.background = element_rect(fill = "transparent")) +
  guides(color = guide_legend(ncol = 2), fill = guide_legend(ncol = 2))

#------------------------------------------------------------------------------
# Panel B: Baseline reporting rate (all 4 models)
#------------------------------------------------------------------------------
fig4b_baseline_rho <- baseline_rho_compare %>%
  mutate(model_label = factor(model_label,
                               levels = c("Full model", "No covariates",
                                        "No seroprevalence", "Case data only"))) %>%
  ggplot(aes(x = model_label, y = rho_median, color = model_label)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = rho_q5, ymax = rho_q95), width = 0.3, linewidth = 0.8) +
  scale_color_manual(values = model_colors) +
  scale_y_continuous(labels = scales::percent) +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Baseline reporting rate", tag = "B") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "none")

#------------------------------------------------------------------------------
# Panel C: Covariate effects on FOI (models with covariates only)
# Only showing urbanization effects (suitability removed)
#------------------------------------------------------------------------------
fig4c_cov_foi <- covariate_comparison %>%
  filter(type == "FOI") %>% 
  mutate(covariate = factor(covariate,
                            levels = c("ONI (prov)","Urbanisation (dist)",
                                       "Elevation (dist)","Rainfall (dist)"))) %>%
  ggplot(aes(x = median, y = covariate, color = model_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  geom_errorbarh(aes(xmin = q5, xmax = q95), height = 0.3,
                 position = position_dodge(width = 0.5), linewidth = 0.8) +
  scale_color_manual(values = model_colors) +
  theme_Publication(base_size = 8) +
  labs(x = "Coefficient estimate", y = NULL, color = NULL, tag = "C") +
  theme(legend.position = "bottom")

#------------------------------------------------------------------------------
# Panel D: Covariate effects on reporting rate (models with covariates only)
#------------------------------------------------------------------------------
fig4d_cov_rho <- covariate_comparison %>%
  filter(type == "Reporting") %>%
  mutate(covariate = factor(covariate,
                            levels = c("Surveillance (dist)",
                                     "Surveillance (prov)"))) %>%
  ggplot(aes(x = median, y = covariate, color = model_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  geom_errorbarh(aes(xmin = q5, xmax = q95), height = 0.3,
                 position = position_dodge(width = 0.5), linewidth = 0.8) +
  scale_color_manual(values = model_colors) +
  theme_Publication(base_size = 8) +
  labs(x = "Coefficient estimate", y = NULL, color = NULL, tag = "D") +
  theme(legend.position = "bottom")

#------------------------------------------------------------------------------
# Combine all panels
#------------------------------------------------------------------------------
fig4 <- (fig4a_baseline_foi | fig4b_baseline_rho) / (fig4c_cov_foi | fig4d_cov_rho) +
  plot_layout(heights = c(1, 1))

ggsave("figures/main/fig4_fundamental_estimates.pdf", fig4,
       width = 18.4, height = 16, dpi = 300, units = "cm")
ggsave("figures/main/fig4_fundamental_estimates.png", fig4,
       width = 18.4, height = 16, dpi = 300, units = "cm")

cat("Figure 4 saved.\n")

#==============================================================================
# FIGURE 5: FOI SPATIAL & TEMPORAL PATTERNS
#==============================================================================
#
# MANUSCRIPT CAPTION:
# Figure 5. Force of infection (FOI) spatial and temporal patterns across Java-Bali, Indonesia (2016-2024).
# A) FOI trajectories by province showing district-level variation (gray lines) and province-level
#    median (colored lines). Demonstrates hierarchical structure with within-province heterogeneity.
# B) Spatial distribution of mean FOI by district averaged over the study period.
#
#==============================================================================

cat("Creating Figure 5: FOI spatial & temporal patterns...\n")

#------------------------------------------------------------------------------
# Panel A: FOI trajectories by province (faceted)
#------------------------------------------------------------------------------
fig5a_foi_faceted <- foi_district %>%
  ggplot(aes(x = year, y = foi_median * 4, group = district_idx)) +
  geom_line(alpha = 0.3, linewidth = 0.3, color = "gray50") +
  geom_line(data = foi_province,
            aes(x = year, y = foi_median * 4, color = admin1_label, group = admin1),
            linewidth = 0.8, inherit.aes = FALSE) +
  scale_color_manual(values = province_colors) +
  scale_x_continuous(breaks = c(2016, 2020, 2024)) +
  facet_wrap(~admin1_label, ncol = 4) +
  theme_Publication(base_size = 7) +
  labs(x = NULL, y = "FOI", tag = "A") +
  theme(legend.position = "none",
        strip.text = element_text(size = 7, face = "bold"))

#------------------------------------------------------------------------------
# Panel B: Spatial distribution of FOI
#------------------------------------------------------------------------------
if (shapefile_available) {
  fig5b_foi_map <- district_sf %>%
    left_join(foi_district_mean, by = "idadmin2") %>%
    ggplot() +
    geom_sf(aes(fill = foi_mean * 4), color = "white", size = 0.1) +
    geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
    scale_fill_viridis_c(option = "rocket", name = "Mean FOI",
                         guide = guide_colorbar(barwidth = 15, barheight = 0.5)) +
    theme_Publication(base_size = 8) +
    labs(tag = "B") +
    theme(legend.position = "bottom")
} else {
  fig5b_foi_map <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "FOI map placeholder\n(requires shapefile)",
             size = 4, hjust = 0.5) +
    theme_void() +
    labs(tag = "B")
}

#------------------------------------------------------------------------------
# Combine all panels
#------------------------------------------------------------------------------
fig5 <- fig5a_foi_faceted / fig5b_foi_map +
  plot_layout(heights = c(1, 1.2))

ggsave("figures/main/fig5_foi_patterns.pdf", fig5,
       width = 18.4, height = 18, dpi = 300, units = "cm")
ggsave("figures/main/fig5_foi_patterns.png", fig5,
       width = 18.4, height = 18, dpi = 300, units = "cm")

cat("Figure 5 saved.\n")

#### poster
fig_realdata1a <- fig5b_foi_map + labs(tag=NULL) + 
  theme_Publication(base_size=15) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank())
fig_realdata1b <- fig6_map + labs(tag=NULL) + 
  theme_Publication(base_size=15) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank())
fig_realdata1 <- fig_realdata1a / fig_realdata1b

ggsave("figures/main/fig_realdata1.jpg",
       fig_realdata1, width = 16, height = 14.5, dpi = 600, units = "cm")

fig_realdata2 <- fig5a_foi_faceted + labs(tag=NULL) + 
  theme_Publication(base_size=15) +
  facet_wrap(~admin1_label, ncol = 2) +
  theme(legend.position = "none")
  
ggsave("figures/main/fig_realdata2.jpg",
       fig_realdata2, width = 11.81, height = 14.5, dpi = 600, units = "cm")
#==============================================================================
# FIGURE 6: REPORTING RATE & SURVEILLANCE
#==============================================================================
#
# MANUSCRIPT CAPTION:
# Figure 6. Dengue reporting rates and surveillance capacity across Java-Bali, Indonesia.
# A) Spatial distribution of district-level reporting rates (ρ).
# B) Distribution of reporting rates by province showing inter-provincial variation.
# C) Relative reporting rate for primary infections (γ) compared to secondary infections by province.
# D) Relationship between reporting rate and surveillance capacity by province, showing positive association
#    between surveillance infrastructure and case detection.
#
#==============================================================================

cat("Creating Figure 6: Reporting rate...\n")

#------------------------------------------------------------------------------
# Panel A: Spatial distribution of reporting rate
#------------------------------------------------------------------------------
fig6_map <- district_sf %>%
  left_join(rho_district, by = "idadmin2") %>%
  ggplot() +
  geom_sf(aes(fill = rho_median), color = "white", size = 0.1) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  scale_fill_viridis_c(option = "viridis", name = "Reporting rate", labels = scales::percent) +
  guides(fill = guide_colorbar(barwidth = 15, barheight = 0.5)) +
  theme_Publication(base_size = 8) +
  labs(tag = "A") +
  theme(legend.position = "bottom")

#------------------------------------------------------------------------------
# Panel B: Reporting rate by province
#------------------------------------------------------------------------------
fig6_rho_province <- rho_district %>%
  ggplot(aes(x = admin1_label, y = rho_median, fill = admin1_label)) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.25) +
  scale_fill_manual(values = province_colors) +
  scale_y_continuous(labels = scales::percent) +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Reporting rate", tag = "B") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "none")

#------------------------------------------------------------------------------
# Panel C: Relative primary reporting (gamma)
#------------------------------------------------------------------------------
fig6_gamma <- gamma_district %>%
  ggplot(aes(x = admin1_label, y = gamma_median, fill = admin1_label)) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.25) +
  scale_fill_manual(values = province_colors) +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Relative primary reporting", tag = "C") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "none")

#------------------------------------------------------------------------------
# Panel D: Reporting rate vs surveillance capacity
#------------------------------------------------------------------------------
# Load surveillance data
surveillance_admin2 <- readRDS("data/raw/surveillance_admin2.rds") %>%
  filter(admin1 %in% provinces_name) %>%
  mutate(surveillance_area_pct = surveillance_area_pct / 100)

# Join with reporting rate estimates
rho_surv_data <- rho_district %>%
  left_join(surveillance_admin2 %>% select(idadmin2, surveillance_area_pct),
            by = "idadmin2")

# Panel D: Scatter plot
fig6_surv_relationship <- rho_surv_data %>%
  ggplot(aes(x = surveillance_area_pct, y = rho_median)) +
  geom_point(aes(color = admin1_label), size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = province_colors, name = "Province") +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
  theme_Publication(base_size = 8) +
  labs(x = "Surveillance capacity",
       y = "Reporting rate",
       tag = "D") +
  theme(legend.position = "none") +
  facet_wrap(.~admin1_label, nrow=1)

#------------------------------------------------------------------------------
# Combine all panels
#------------------------------------------------------------------------------
fig6 <- (fig6_map) / (fig6_rho_province | fig6_gamma) / (fig6_surv_relationship) +
  plot_layout(heights = c(1, 0.75, 0.75))

ggsave("figures/main/fig6_reporting_rate.pdf", fig6,
       width = 18.4, height = 18, dpi = 300, units = "cm")
ggsave("figures/main/fig6_reporting_rate.png", fig6,
       width = 18.4, height = 18, dpi = 300, units = "cm")

cat("Figure 6 saved.\n")

#==============================================================================
# FIGURE 7: SEROPREVALENCE VALIDATION & VACCINE ELIGIBILITY
#==============================================================================
#
# MANUSCRIPT CAPTION:
# Figure 7. Model validation and vaccine eligibility estimates for dengue vaccination targeting.
# A) Validation: predicted vs observed seroprevalence across all survey sites.
# B) Age-seroprevalence curves for representative surveys showing model fit quality.
# C) Spatial distribution of median seroprevalence at age 9 (vaccine target age) by district.
# D) Spatial distribution of probability that seroprevalence exceeds 60% (WHO threshold).
# E) Policy prioritization: districts in upper-right quadrant (high seroprevalence + high confidence)
#    are high-priority candidates for immediate vaccine rollout.
#
#==============================================================================

cat("Creating Figure 7: Seroprevalence validation & vaccine eligibility...\n")

#------------------------------------------------------------------------------
# 4.0 Load and process seroprevalence survey data
#------------------------------------------------------------------------------

cat("  Loading seroprevalence survey data...\n")

seroprev_observed <- read_excel("data/raw/seroprev_study_data_bali.xlsx") %>%
  left_join(district_lookup %>% select(admin2, district_idx, admin1, admin1_label),
            by = "admin2") %>%
  filter(!is.na(district_idx)) %>%  # Keep only districts in our study area
  mutate(
    age_mid = (age_lo + age_up) / 2,
    study_id = paste0(admin2, "_", year),
    seroprev_lower = binom.confint(pos, tests, methods = "wilson")$lower,
    seroprev_upper = binom.confint(pos, tests, methods = "wilson")$upper
  )

cat(paste0("  Found ", n_distinct(seroprev_observed$study_id), " studies with ",
           nrow(seroprev_observed), " observations\n"))

#------------------------------------------------------------------------------
# 4.1 Calculate model predictions for observed data points
#------------------------------------------------------------------------------

cat("  Calculating model predictions for survey data...\n")

# Function to calculate predicted seroprevalence for an age range
predict_seroprev_range <- function(draws, district_idx, survey_year, age_lo, age_up, n_samples = 500) {

  n_draws <- ndraws(draws)
  sample_idx <- sample(1:n_draws, min(n_samples, n_draws))

  # Calculate for each integer age in the range, then average
  ages <- seq(ceiling(age_lo), floor(age_up))
  if (length(ages) == 0) ages <- round((age_lo + age_up) / 2)  # Single age if range < 1

  seroprev_by_age <- sapply(ages, function(age) {
    foi_samples <- matrix(0, nrow = length(sample_idx), ncol = age)

    for (a in 1:age) {
      exposure_year <- survey_year - age + a - 1

      if (exposure_year >= 2016 && exposure_year <= 2024) {
        year_idx <- exposure_year - 2015
        param_name <- paste0("lam_t[", district_idx, ",", year_idx, "]")
        foi_samples[, a] <- as.vector(draws[, , param_name])[sample_idx]
      } else if (exposure_year >= 2006 && exposure_year <= 2015) {
        recent_idx <- 2016 - exposure_year
        param_name <- paste0("lam_H_recent[", district_idx, ",", recent_idx, "]")
        foi_samples[, a] <- as.vector(draws[, , param_name])[sample_idx]
      } else {
        foi_samples[, a] <- as.vector(draws[, , "lam_H_constant"])[sample_idx]
      }
    }

    cumulative_foi <- rowSums(foi_samples)
    1 - exp(-4 * cumulative_foi)
  })

  # Average across ages in range
  if (is.matrix(seroprev_by_age)) {
    seroprev_samples <- rowMeans(seroprev_by_age)
  } else {
    seroprev_samples <- seroprev_by_age
  }

  tibble(
    seroprev_pred_median = median(seroprev_samples),
    seroprev_pred_q5 = quantile(seroprev_samples, 0.05),
    seroprev_pred_q95 = quantile(seroprev_samples, 0.95)
  )
}

# Calculate predictions for each observation
seroprev_validation <- seroprev_observed %>%
  rowwise() %>%
  mutate(
    pred_result = list(predict_seroprev_range(primary_draws, district_idx, year, age_lo, age_up))
  ) %>%
  ungroup() %>%
  unnest(pred_result)

# Calculate fit statistics
rsquared <- cor(seroprev_validation$seroprev, seroprev_validation$seroprev_pred_median)^2
rmse <- sqrt(mean((seroprev_validation$seroprev - seroprev_validation$seroprev_pred_median)^2))

cat(paste0("  Model fit: R² = ", round(rsquared, 3), ", RMSE = ", round(rmse, 3), "\n"))

#------------------------------------------------------------------------------
# 4.2 Panel A: Model validation - predicted vs observed seroprevalence
#------------------------------------------------------------------------------

fig7a_scatter <- seroprev_validation %>%
  mutate(age_group = cut(age_mid,
                         breaks = c(0, 5, 10, 15, 100),
                         labels = c("0-4 yrs", "5-9 yrs", "10-14 yrs", "15+ yrs"))) %>%
  ggplot(aes(x = seroprev, y = seroprev_pred_median)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.8) +
  geom_point(aes(color = age_group, size = tests), alpha = 0.6) +
  geom_errorbar(aes(ymin = seroprev_pred_q5, ymax = seroprev_pred_q95, color = age_group),
                alpha = 0.3, linewidth = 0.3) +
  scale_color_manual(values = c("0-4 yrs" = "#fdb462", "5-9 yrs" = "#386cb0",
                                "10-14 yrs" = "#7fc97f", "15+ yrs" = "#ef3b2c")) +
  scale_size_continuous(range = c(1, 4), breaks = c(10, 50, 100, 200)) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  annotate("text", x = 0.05, y = 0.95,
           label = paste0("R² = ", round(rsquared, 3), "\nRMSE = ", round(rmse, 3)),
           hjust = 0, size = 3.5) +
  theme_Publication(base_size = 8) +
  labs(x = "Observed seroprevalence",
       y = "Model-predicted seroprevalence",
       color = "Age group",
       size = "Sample size",
       tag = "A") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.6,0.075),
        legend.box = "vertical",
        legend.background = element_rect(fill = "transparent")) +
  guides(color = guide_legend(order = 1, override.aes = list(size = 3)),
         size = guide_legend(order = 2))

#------------------------------------------------------------------------------
# 4.3 Panel B: Age-seroprevalence curves for selected representative surveys
#------------------------------------------------------------------------------

# Manually select specific studies
selected_study_ids <- c("PONOROGO_2014", "TANGERANG_2014",
                        "KOTA YOGYAKARTA_2016", "KOTA DENPASAR_2020")

# Get study information
selected_studies <- seroprev_observed %>%
  filter(study_id %in% selected_study_ids) %>%
  group_by(study_id, admin2, admin1_label, year) %>%
  summarise(
    n_ages = n(),
    min_age = min(age_lo),
    max_age = max(age_up),
    .groups = "drop"
  ) %>%
  mutate(
    # Convert district names to title case
    admin2_title = str_to_title(admin2),
    # Define age range for smooth predictions based on actual data
    age_min = case_when(
      study_id %in% c("PONOROGO_2014", "TANGERANG_2014") ~ 1,
      study_id == "KOTA YOGYAKARTA_2016" ~ 1,
      study_id == "KOTA DENPASAR_2020" ~ 18,
      TRUE ~ min_age
    ),
    age_max = case_when(
      study_id %in% c("PONOROGO_2014", "TANGERANG_2014") ~ 18,
      study_id == "KOTA YOGYAKARTA_2016" ~ 10,
      study_id == "KOTA DENPASAR_2020" ~ 70,  # Cap at 60 for better display
      TRUE ~ max_age
    )
  )

cat(paste0("  Selected ", nrow(selected_studies), " specific studies for age curves:\n"))
for (i in 1:nrow(selected_studies)) {
  cat(paste0("    ", selected_studies$study_id[i],
             " (age range: ", selected_studies$age_min[i], "-",
             selected_studies$age_max[i], ")\n"))
}

# Generate smooth predictions for selected studies
selected_predictions <- map_dfr(1:nrow(selected_studies), function(i) {
  study <- selected_studies[i, ]

  # Get district info
  dist_info <- seroprev_observed %>%
    filter(study_id == study$study_id) %>%
    slice(1)

  # Define age sequence based on study-specific range
  age_seq <- seq(study$age_min, study$age_max, by = 1)

  # Generate predictions for each age
  map_dfr(age_seq, function(age) {
    pred <- predict_seroprev_range(primary_draws, dist_info$district_idx,
                                    study$year, age, age, n_samples = 500)
    pred %>%
      mutate(
        study_id = study$study_id,
        study_label = paste0(study$admin2_title, " (", study$year, ")"),
        age = age
      )
  })
})

# Create the plot
fig7b_curves <- seroprev_observed %>%
  filter(study_id %in% selected_study_ids) %>%
  left_join(selected_studies %>% select(study_id, admin2_title), by = "study_id") %>%
  mutate(study_label = paste0(admin2_title, " (", year, ")")) %>%
  ggplot(aes(x = age_mid)) +
  geom_ribbon(data = selected_predictions,
              aes(x = age, ymin = seroprev_pred_q5, ymax = seroprev_pred_q95),
              fill = "#386cb0", alpha = 0.3) +
  geom_line(data = selected_predictions,
            aes(x = age, y = seroprev_pred_median),
            color = "#386cb0", linewidth = 0.8) +
  geom_point(aes(y = seroprev), size = 2, alpha = 0.7) +
  geom_errorbar(aes(ymin = seroprev_lower, ymax = seroprev_upper),
                width = 0.5, alpha = 0.5) +
  facet_wrap(~study_label, ncol = 1, scales = "free_x") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  theme_Publication(base_size = 8) +
  labs(x = "Age (years)",
       y = "Seroprevalence",
       tag = "B") +
  theme(strip.text = element_text(size = 7))

#------------------------------------------------------------------------------
# 4.4 Combine validation panels
#------------------------------------------------------------------------------

fig7_validation <- fig7a_scatter / fig7b_curves +
  plot_layout(heights = c(1.2, 1))

#------------------------------------------------------------------------------
# 4.5 Calculate probability of seroprevalence > 60% at age 9
#------------------------------------------------------------------------------

cat("  Calculating probability of sero > 60% at age 9 (WHO vaccination threshold)...\n")

seroprev_age9_prob60 <- map_dfr(1:n_districts, function(d) {

  # Get posterior draws for sero at age 9 in 2024
  n_draws <- ndraws(primary_draws)
  sample_idx <- sample(1:n_draws, min(2000, n_draws))

  foi_samples <- matrix(0, nrow = length(sample_idx), ncol = 9)

  for (age in 1:9) {
    exposure_year <- 2024 - 9 + age - 1

    if (exposure_year >= 2016 && exposure_year <= 2024) {
      year_idx <- exposure_year - 2015
      param_name <- paste0("lam_t[", d, ",", year_idx, "]")
      foi_samples[, age] <- as.vector(primary_draws[, , param_name])[sample_idx]
    } else if (exposure_year >= 2006 && exposure_year <= 2015) {
      recent_idx <- 2016 - exposure_year
      param_name <- paste0("lam_H_recent[", d, ",", recent_idx, "]")
      foi_samples[, age] <- as.vector(primary_draws[, , param_name])[sample_idx]
    } else {
      foi_samples[, age] <- as.vector(primary_draws[, , "lam_H_constant"])[sample_idx]
    }
  }

  cumulative_foi <- rowSums(foi_samples)
  seroprev_samples <- 1 - exp(-4 * cumulative_foi)

  # Calculate probability > 60%
  prob_above_60 <- mean(seroprev_samples > 0.60)

  tibble(
    district_idx = d,
    seroprev_median = median(seroprev_samples),
    prob_above_60 = prob_above_60
  )
}) %>%
  left_join(district_lookup, by = "district_idx") %>%
  mutate(
    admin1_label = factor(province_labels[admin1], levels = province_order),
    eligibility = case_when(
      prob_above_60 >= 0.90 ~ "≥90% (Very likely)",
      prob_above_60 >= 0.75 ~ "75-90% (Likely)",
      prob_above_60 >= 0.50 ~ "50-75% (Uncertain)",
      prob_above_60 >= 0.25 ~ "25-50% (Unlikely)",
      TRUE ~ "<25% (Very unlikely)"
    ),
    eligibility = factor(eligibility, levels = c(
      "≥90% (Very likely)",
      "75-90% (Likely)",
      "50-75% (Uncertain)",
      "25-50% (Unlikely)",
      "<25% (Very unlikely)"
    ))
  )

# Summary statistics
cat(paste0("  Districts with ≥90% probability: ",
           sum(seroprev_age9_prob60$prob_above_60 >= 0.90), " / ", n_districts, "\n"))
cat(paste0("  Districts with ≥75% probability: ",
           sum(seroprev_age9_prob60$prob_above_60 >= 0.75), " / ", n_districts, "\n"))
cat(paste0("  Districts with ≥50% probability: ",
           sum(seroprev_age9_prob60$prob_above_60 >= 0.50), " / ", n_districts, "\n"))

#------------------------------------------------------------------------------
# 4.6 Panel C: Map of median seroprevalence at age 9
#------------------------------------------------------------------------------

# "Median seroprevalence at age 9 (2024)"
if (shapefile_available) {
  fig7c_map_median <- district_sf %>%
    left_join(seroprev_age9_2024, by = "idadmin2") %>%
    ggplot() +
    geom_sf(aes(fill = seroprev_median), color = "white", size = 0.1) +
    geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
    scale_fill_viridis_c(option = "magma", name = "Median Sero9",
                         labels = scales::percent,
                         limits = c(0, 1)) +
    theme_Publication(base_size = 8) +
    labs(tag = "C") +
    theme(legend.position = "bottom",
          axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank())
} else {
  fig7c_map_median <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "Seroprevalence map\n(requires shapefile)",
             size = 4, hjust = 0.5) +
    theme_void() +
    labs(tag = "C")
}

#------------------------------------------------------------------------------
# 4.7 Panel D: Map of probability seroprevalence > 60% (WHO threshold)
#------------------------------------------------------------------------------

if (shapefile_available) {

  # Color scale: red (unlikely) to green (likely)
  prob_colors <- c(
    "<25% (Very unlikely)" = "#d73027",
    "25-50% (Unlikely)" = "#fc8d59",
    "50-75% (Uncertain)" = "#fee090",
    "75-90% (Likely)" = "#91cf60",
    "≥90% (Very likely)" = "#1a9850"
  )
  
  # "Vaccine eligibility: Probability sero > 60% at age 9"
  fig7d_map_prob <- district_sf %>%
    left_join(seroprev_age9_prob60, by = "idadmin2") %>%
    ggplot() +
    geom_sf(aes(fill = eligibility), color = "white", size = 0.1) +
    geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
    scale_fill_manual(
      values = prob_colors,
      name = "P(Sero9 > 60%)",
      drop = FALSE
    ) +
    theme_Publication(base_size = 8) +
    labs(tag = "D") +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
    ) +
    guides(fill = guide_legend(ncol = 2))

} else {
  fig7d_map_prob <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "Probability map\n(requires shapefile)",
             size = 4, hjust = 0.5) +
    theme_void() +
    labs(tag = "D")
}

#------------------------------------------------------------------------------
# 4.8 Panel E: Policy prioritization scatter (median sero vs probability >60%)
#------------------------------------------------------------------------------

cat("  Creating policy prioritization quadrant plot...\n")

# Identify high-priority districts (high sero AND high probability)
# Threshold: median sero > 60% AND probability > 75%
priority_threshold_prob <- 0.75

seroprev_priority <- seroprev_age9_prob60 %>%
  mutate(
    high_sero = seroprev_median > 0.60,
    high_prob = prob_above_60 > priority_threshold_prob,
    quadrant = case_when(
      high_sero & high_prob ~ "High priority",
      high_sero & !high_prob ~ "High sero, uncertain",
      !high_sero & high_prob ~ "Low sero, high confidence",
      TRUE ~ "Low priority"
    ),
    quadrant = factor(quadrant, levels = c("High priority", "High sero, uncertain",
                                            "Low sero, high confidence", "Low priority"))
  )

# Count districts in each quadrant
quadrant_summary <- seroprev_priority %>%
  count(quadrant)

cat(paste0("  High priority districts (sero>60% & prob>", priority_threshold_prob * 100, "%): ",
           sum(seroprev_priority$high_sero & seroprev_priority$high_prob), "\n"))

# Scatter plot with quadrants
fig7e_scatter_priority <- seroprev_priority %>%
  ggplot(aes(x = seroprev_median, y = prob_above_60)) +
  # Quadrant labels
  annotate("text", x = 0.8, y = 0.9, label = "High priority\n(vaccine eligible)",
           size = 3.5, fontface = "bold", color = "#1a9850") +
  annotate("text", x = 0.3, y = 0.9, label = "Low sero\nhigh confidence",
           size = 3, color = "gray30") +
  annotate("text", x = 0.8, y = 0.4, label = "High sero\nuncertain",
           size = 3, color = "gray30") +
  annotate("text", x = 0.3, y = 0.4, label = "Low priority",
           size = 3, color = "gray50") +
  # Add quadrant reference lines
  geom_vline(xintercept = 0.60, linetype = "dashed", color = "gray40", linewidth = 0.6) +
  geom_hline(yintercept = priority_threshold_prob, linetype = "dashed", color = "gray40", linewidth = 0.6) +
  # Add quadrant background shading
  annotate("rect", xmin = 0.60, xmax = 1, ymin = priority_threshold_prob, ymax = 1,
           fill = "#91cf60", alpha = 0.15) +
  # Points colored by province
  geom_point(aes(color = admin1_label), size = 2.5, alpha = 0.5) +
  # Label only high-priority districts (COMMENTED OUT)
  # geom_text_repel(
  #   data = seroprev_priority %>% filter(high_sero & high_prob),
  #   aes(label = admin2, color = admin1_label),
  #   size = 2.5,
  #   max.overlaps = 20,
  #   box.padding = 0.5,
  #   point.padding = 0.3,
  #   segment.size = 0.3,
  #   segment.alpha = 0.6,
  #   min.segment.length = 0,
  #   force = 2
  # ) +
  # Scales
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_color_manual(values = province_colors) +
  scale_shape_manual(values = c("High priority" = 16, "High sero, uncertain" = 17,
                                 "Low sero, high confidence" = 15, "Low priority" = 1)) +
  # Theme and labels
  theme_Publication(base_size = 8) +
  labs(
    x = "Median sero9",
    y = "Probability of sero9 > 60%",
    color = NULL,
    shape = NULL,
    tag = "E"
  ) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.margin = margin(t = 0, unit = "pt")
  ) +
  guides(
    color = guide_legend(order = 1, nrow = 2),
    shape = guide_legend(order = 2, nrow = 2)
  )

#------------------------------------------------------------------------------
# 4.9 Combine all Figure 5 panels - OPTION 1 (Comprehensive single figure)
#------------------------------------------------------------------------------
#
# Complete narrative: Validation → Application → Action
# Layout:
# Row 1: Validation (A = scatter, B = age curves)
# Row 2: Application maps (C = median sero, D = probability)
# Row 3: Policy prioritization (E = priority scatter, full width)
#
fig7_1 <- (fig7a_scatter | fig7b_curves) + plot_layout(widths = c(1, 0.7))
fig7_2 <- (fig7c_map_median / fig7d_map_prob) | fig7e_scatter_priority

fig7 <- free(fig7_1) / fig7_2 +
  plot_layout(heights = c(1, 0.7))

ggsave("figures/main/fig7_seroprevalence.pdf", fig7,
       width = 18.4, height = 22, dpi = 300, units = "cm")
ggsave("figures/main/fig7_seroprevalence.png", fig7,
       width = 18.4, height = 22, dpi = 300, units = "cm")

cat("Figure 7 saved (Option 1: Comprehensive 5-panel figure).\n")
cat("  Panel A: Validation scatter (predicted vs observed)\n")
cat("  Panel B: Age-seroprevalence curves (representative surveys)\n")
cat("  Panel C: Median seroprevalence map at age 9\n")
cat("  Panel D: Probability map (P(sero > 60%) at age 9)\n")
cat("  Panel E: Policy prioritization scatter (high-priority districts labeled)\n")

#### poster
fig_realdata3 <- fig7a_scatter + labs(tag=NULL,y="Modelled seroprevalence") +
  theme_Publication(base_size=15) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.5, 0.075),
        legend.box = "vertical",
        legend.background = element_rect(fill = "transparent"),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 10)) +
  guides(color = guide_legend(order = 1, nrow = 1, direction = "horizontal",
                              override.aes = list(size = 3)),
         size = guide_legend(order = 2, nrow = 1, direction = "horizontal"))

ggsave("figures/main/fig_realdata3.jpg",
       fig_realdata3, width = 13.905, height = 10, dpi = 600, units = "cm")

fig_realdata4 <- fig7b_curves + labs(tag=NULL) +
  theme_Publication(base_size=15) +
  facet_wrap(~study_label, ncol = 2, scales = "free_x")

ggsave("figures/main/fig_realdata4.jpg",
       fig_realdata4, width = 13.905, height = 9.7, dpi = 600, units = "cm")

fig_realdata5 <- fig7e_scatter_priority + labs(tag=NULL) +
  theme_Publication(base_size=15)

ggsave("figures/main/fig_realdata5.jpg",
       fig_realdata5, width = 13.905, height = 12, dpi = 600, units = "cm")


#==============================================================================
# STANDALONE: Vaccine prioritisation quadrant map
#==============================================================================
#
# Choropleth map of districts coloured by their quadrant classification from
# Figure 7E (median sero9 vs P(sero9 > 60%)):
#   - High priority:          sero > 60% AND prob > 75%
#   - High sero, uncertain:   sero > 60% AND prob <= 75%
#   - Low sero, high confidence: sero <= 60% AND prob > 75%
#   - Low priority:           sero <= 60% AND prob <= 75%
#
#==============================================================================

cat("\nCreating standalone vaccine prioritisation quadrant map...\n")

if (shapefile_available) {

  quadrant_colors <- c(
    "High priority"            = "#1a9850",
    "High sero, uncertain"     = "#fee08b",
    # "Low sero, high confidence" = "#4575b4",
    "Low priority"             = "#d9d9d9"
  )

  fig_quadrant_map <- district_sf %>%
    left_join(seroprev_priority, by = "idadmin2") %>%
    ggplot() +
    geom_sf(aes(fill = quadrant), color = "white", size = 0.1) +
    geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
    scale_fill_manual(
      values = quadrant_colors,
      name = "Vaccine prioritisation",
      drop = FALSE
    ) +
    theme_Publication(base_size = 9) +
    theme(
      axis.text  = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      legend.position = "bottom"
    ) +
    guides(fill = guide_legend(nrow = 2, override.aes = list(size = 0.3)))

  ggsave("figures/main/fig_quadrant_map.pdf",
         fig_quadrant_map, width = 18.4, height = 10, units = "cm")
  ggsave("figures/main/fig_quadrant_map.png",
         fig_quadrant_map, width = 18.4, height = 10, units = "cm", dpi = 300)
  cat("Saved: figures/main/fig_quadrant_map.pdf/png\n")

} else {
  cat("  Skipped: shapefile not available.\n")
}

#==============================================================================
# FIGURE 8: MISALIGNMENT BETWEEN INCIDENCE-BASED AND MODEL-BASED TARGETING
#==============================================================================
#
# Compares vaccine prioritisation using reported incidence alone vs
# model-based seroprevalence estimates.
#
# Strict criteria (main figure):
#   MODEL:     median sero9 > 60% AND P(sero9 > 60%) > 75%
#   INCIDENCE: top 20% of districts by mean incidence rate (2016-2024)
#
# Framing: as the prioritisation pool narrows (fewer target districts),
# misalignment between approaches grows — incidence-based targeting
# misses under-surveilled high-transmission districts and over-selects
# well-surveilled low-transmission ones.
#
# Panels:
#   A) Scatter: mean incidence (log) vs median sero9, coloured by agreement
#   B) Choropleth map of agreement categories
#   C) Stacked bar by province — geographic pattern of misalignment
#   D) Reporting rate by agreement category — mechanistic explanation
#
#==============================================================================

cat("\n=== FIGURE 8: Incidence vs model-based prioritisation ===\n")

# --- Thresholds ---
WHO_SERO_THRESHOLD   <- 0.60
MODEL_PROB_THRESHOLD <- 0.75
INCIDENCE_QUANTILE   <- 0.80   # top 20%

# --- Compute district-level mean incidence rate ---
incidence_district <- data_total_by_admin2 %>%
  filter(year %in% years_data) %>%
  filter(idadmin2 %in% district_lookup$idadmin2) %>%
  left_join(pop_all, by = c("district_idx", "idadmin2", "admin1", "admin2", "year",
                            "idadmin1", "district_idx_in_prov", "region")) %>%
  group_by(district_idx, idadmin2, admin1, admin2) %>%
  summarise(
    mean_cases     = mean(cases, na.rm = TRUE),
    mean_pop       = mean(pop, na.rm = TRUE),
    mean_incidence = mean(cases / pop * 100000, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(district_lookup %>% select(district_idx, admin1_label), by = "district_idx") %>%
  mutate(
    incidence_quantile = percent_rank(mean_incidence),
    incidence_priority = incidence_quantile >= INCIDENCE_QUANTILE
  )

cat(paste0("  Incidence high priority (top 20%): ",
           sum(incidence_district$incidence_priority), " / ", nrow(incidence_district), "\n"))

# --- Classify agreement (reuse seroprev_priority from Figure 7) ---
prioritisation_strict <- seroprev_priority %>%
  mutate(
    model_priority = seroprev_median > WHO_SERO_THRESHOLD &
                     prob_above_60 > MODEL_PROB_THRESHOLD
  ) %>%
  left_join(
    incidence_district %>% select(district_idx, mean_incidence, incidence_quantile, incidence_priority),
    by = "district_idx"
  ) %>%
  mutate(
    agreement = case_when(
      model_priority  & incidence_priority  ~ "Both high priority",
      !model_priority & !incidence_priority ~ "Both low priority",
      model_priority  & !incidence_priority ~ "Missed by incidence",
      !model_priority & incidence_priority  ~ "False positive (incidence)"
    ),
    agreement = factor(agreement, levels = c(
      "Both high priority",
      "Both low priority",
      "Missed by incidence",
      "False positive (incidence)"
    ))
  )

agreement_summary_strict <- prioritisation_strict %>%
  count(agreement) %>%
  mutate(pct = round(100 * n / sum(n), 1))

cat("\nStrict agreement summary:\n")
print(agreement_summary_strict)

# --- Colours ---
agreement_colors <- c(
  "Both high priority"         = "#1a9850",
  "Both low priority"          = "#d9d9d9",
  "Missed by incidence"        = "#386cb0",
  "False positive (incidence)" = "#ef3b2c"
)

# --- Incidence threshold value for reference lines ---
incidence_threshold_val <- quantile(prioritisation_strict$mean_incidence, INCIDENCE_QUANTILE)

#------------------------------------------------------------------------------
# Panel A: Scatter — incidence rate (log) vs median sero9
#------------------------------------------------------------------------------

fig8a <- prioritisation_strict %>%
  left_join(seroprev_age9_2024 %>% select(district_idx, seroprev_q5, seroprev_q95),
            by = "district_idx") %>%
  ggplot(aes(x = mean_incidence, y = seroprev_median, color = agreement)) +
  geom_vline(xintercept = incidence_threshold_val, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  geom_hline(yintercept = WHO_SERO_THRESHOLD, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  geom_errorbar(aes(ymin = seroprev_q5, ymax = seroprev_q95),
                width = 0, alpha = 0.3, linewidth = 0.4) +
  geom_point(size = 2, alpha = 0.75) +
  scale_color_manual(values = agreement_colors, name = "Classification") +
  scale_x_continuous(labels = scales::comma,
                     name = "Mean reported incidence rate (per 100,000)",
                     transform = "log10") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1),
                     name = "Median seroprevalence at age 9") +
  theme_Publication(base_size = 8) +
  labs(tag = "A") +
  theme(legend.position = "none")

#------------------------------------------------------------------------------
# Panel B: Choropleth map of agreement
#------------------------------------------------------------------------------

if (shapefile_available) {

  fig8b <- district_sf %>%
    left_join(prioritisation_strict %>% select(idadmin2, agreement), by = "idadmin2") %>%
    ggplot() +
    geom_sf(aes(fill = agreement), color = "white", size = 0.1) +
    geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
    scale_fill_manual(values = agreement_colors, name = "Classification", drop = FALSE) +
    theme_Publication(base_size = 8) +
    labs(tag = "B") +
    theme(
      axis.text  = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      legend.position = "none"
    )

} else {

  fig8b <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "Agreement map\n(requires shapefile)", size = 4) +
    theme_void() + labs(tag = "B")

}

#------------------------------------------------------------------------------
# Panel C: Stacked bar by province
#------------------------------------------------------------------------------

fig8c <- prioritisation_strict %>%
  count(admin1_label, agreement) %>%
  ggplot(aes(x = admin1_label, y = n, fill = agreement)) +
  geom_col(position = "stack", width = 0.7) +
  scale_fill_manual(values = agreement_colors, name = "Classification") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 8)) +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Number of districts", tag = "C") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

#------------------------------------------------------------------------------
# Panel D: Reporting rate by agreement category
#------------------------------------------------------------------------------

fig8d <- prioritisation_strict %>%
  left_join(rho_district %>% select(district_idx, rho_median), by = "district_idx") %>%
  ggplot(aes(x = agreement, y = rho_median, fill = agreement)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.4, color = "gray30") +
  scale_fill_manual(values = agreement_colors, name = "Classification") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 12)) +
  scale_y_continuous(labels = scales::percent, name = "Estimated reporting rate") +
  theme_Publication(base_size = 8) +
  labs(x = NULL, tag = "D") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

#------------------------------------------------------------------------------
# Compose Figure 8
#------------------------------------------------------------------------------

# Shared legend at bottom
fig8_legend <- cowplot::get_legend(
  fig8a +
    theme(legend.position = "bottom") +
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 3)))
)

fig8_top    <- fig8a | fig8b
fig8_bottom <- fig8c | fig8d

fig8 <- (fig8_top / fig8_bottom / fig8_legend) +
  plot_layout(heights = c(0.8, 1, 0.12))

ggsave("figures/main/fig8_prioritisation_misalignment.pdf",
       fig8, width = 18.4, height = 12, units = "cm")
ggsave("figures/main/fig8_prioritisation_misalignment.png",
       fig8, width = 18.4, height = 12, units = "cm", dpi = 300)

cat("Saved: figures/main/fig8_prioritisation_misalignment.pdf/png\n")

# Save agreement table
write_csv(
  prioritisation_strict %>%
    left_join(rho_district %>% select(district_idx, rho_median), by = "district_idx") %>%
    select(district_idx, idadmin2, admin1, admin2, admin1_label,
           seroprev_median, prob_above_60, mean_incidence, incidence_quantile,
           rho_median, model_priority, incidence_priority, agreement) %>%
    arrange(admin1_label, desc(seroprev_median)),
  "output/tables/prioritisation_agreement_strict.csv"
)

cat("Saved: output/tables/prioritisation_agreement_strict.csv\n")
cat(paste0("  Model high priority: ", sum(prioritisation_strict$model_priority), "\n"))
cat(paste0("  Incidence high priority: ", sum(prioritisation_strict$incidence_priority), "\n"))
cat("  Agreement:\n")
print(agreement_summary_strict)

#==============================================================================
# SUPPLEMENTARY: LENIENT PRIORITISATION MISALIGNMENT
#==============================================================================
#
# Lenient criteria:
#   MODEL:     median sero9 > 60% (no probability requirement)
#   INCIDENCE: top 50% of districts by mean incidence rate (2016-2024)
#
# Demonstrates that misalignment persists even with broader targeting —
# as the prioritisation pool narrows (from top 50% to top 20%),
# disagreement between incidence and model-based approaches grows.
#
#==============================================================================

cat("\n=== SUPPLEMENTARY: Lenient prioritisation misalignment ===\n")

INCIDENCE_QUANTILE_LENIENT <- 0.50   # top 50%

# Reclassify incidence priority with lenient threshold
incidence_district_lenient <- incidence_district %>%
  mutate(
    incidence_priority_lenient = incidence_quantile >= INCIDENCE_QUANTILE_LENIENT
  )

cat(paste0("  Incidence high priority (top 50%): ",
           sum(incidence_district_lenient$incidence_priority_lenient), " / ",
           nrow(incidence_district_lenient), "\n"))

# Classify agreement — model criterion: median sero9 > 60% only
prioritisation_lenient <- seroprev_priority %>%
  mutate(
    model_priority_lenient = seroprev_median > WHO_SERO_THRESHOLD
  ) %>%
  left_join(
    incidence_district_lenient %>%
      select(district_idx, mean_incidence, incidence_quantile, incidence_priority_lenient),
    by = "district_idx"
  ) %>%
  mutate(
    agreement = case_when(
      model_priority_lenient  & incidence_priority_lenient  ~ "Both high priority",
      !model_priority_lenient & !incidence_priority_lenient ~ "Both low priority",
      model_priority_lenient  & !incidence_priority_lenient ~ "Missed by incidence",
      !model_priority_lenient & incidence_priority_lenient  ~ "False positive (incidence)"
    ),
    agreement = factor(agreement, levels = c(
      "Both high priority",
      "Both low priority",
      "Missed by incidence",
      "False positive (incidence)"
    ))
  )

agreement_summary_lenient <- prioritisation_lenient %>%
  count(agreement) %>%
  mutate(pct = round(100 * n / sum(n), 1))

cat("\nLenient agreement summary:\n")
print(agreement_summary_lenient)

# Reuse agreement colours from Figure 8
incidence_threshold_val_lenient <- quantile(prioritisation_lenient$mean_incidence,
                                            INCIDENCE_QUANTILE_LENIENT)

#------------------------------------------------------------------------------
# Panel A: Scatter — incidence rate (log) vs median sero9
#------------------------------------------------------------------------------

figS_lenient_a <- prioritisation_lenient %>%
  left_join(seroprev_age9_2024 %>% select(district_idx, seroprev_q5, seroprev_q95),
            by = "district_idx") %>%
  ggplot(aes(x = mean_incidence, y = seroprev_median, color = agreement)) +
  geom_vline(xintercept = incidence_threshold_val_lenient, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  geom_hline(yintercept = WHO_SERO_THRESHOLD, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  geom_errorbar(aes(ymin = seroprev_q5, ymax = seroprev_q95),
                width = 0, alpha = 0.3, linewidth = 0.4) +
  geom_point(size = 2, alpha = 0.75) +
  scale_color_manual(values = agreement_colors, name = "Classification") +
  scale_x_continuous(labels = scales::comma,
                     name = "Mean reported incidence rate (per 100,000)",
                     transform = "log10") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1),
                     name = "Median seroprevalence at age 9") +
  theme_Publication(base_size = 8) +
  labs(tag = "A") +
  theme(legend.position = "none")

#------------------------------------------------------------------------------
# Panel B: Choropleth map of agreement
#------------------------------------------------------------------------------

if (shapefile_available) {

  figS_lenient_b <- district_sf %>%
    left_join(prioritisation_lenient %>% select(idadmin2, agreement), by = "idadmin2") %>%
    ggplot() +
    geom_sf(aes(fill = agreement), color = "white", size = 0.1) +
    geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
    scale_fill_manual(values = agreement_colors, name = "Classification", drop = FALSE) +
    theme_Publication(base_size = 8) +
    labs(tag = "B") +
    theme(
      axis.text  = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      legend.position = "none"
    )

} else {

  figS_lenient_b <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "Agreement map\n(requires shapefile)", size = 4) +
    theme_void() + labs(tag = "B")

}

#------------------------------------------------------------------------------
# Panel C: Stacked bar by province
#------------------------------------------------------------------------------

figS_lenient_c <- prioritisation_lenient %>%
  count(admin1_label, agreement) %>%
  ggplot(aes(x = admin1_label, y = n, fill = agreement)) +
  geom_col(position = "stack", width = 0.7) +
  scale_fill_manual(values = agreement_colors, name = "Classification") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 8)) +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Number of districts", tag = "C") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

#------------------------------------------------------------------------------
# Panel D: Reporting rate by agreement category
#------------------------------------------------------------------------------

figS_lenient_d <- prioritisation_lenient %>%
  left_join(rho_district %>% select(district_idx, rho_median), by = "district_idx") %>%
  ggplot(aes(x = agreement, y = rho_median, fill = agreement)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.4, color = "gray30") +
  scale_fill_manual(values = agreement_colors, name = "Classification") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 12)) +
  scale_y_continuous(labels = scales::percent, name = "Estimated reporting rate") +
  theme_Publication(base_size = 8) +
  labs(x = NULL, tag = "D") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

#------------------------------------------------------------------------------
# Compose supplementary figure
#------------------------------------------------------------------------------

figS_lenient_legend <- cowplot::get_legend(
  figS_lenient_a +
    theme(legend.position = "bottom") +
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 3)))
)

figS_lenient_top    <- figS_lenient_a | figS_lenient_b
figS_lenient_bottom <- figS_lenient_c | figS_lenient_d

figS_lenient <- (figS_lenient_top / figS_lenient_bottom / figS_lenient_legend) +
  plot_layout(heights = c(0.8, 1, 0.12))

ggsave("figures/supplementary/figS7_prioritisation_misalignment_lenient.pdf",
       figS_lenient, width = 18.4, height = 12, units = "cm")
ggsave("figures/supplementary/figS7_prioritisation_misalignment_lenient.png",
       figS_lenient, width = 18.4, height = 12, units = "cm", dpi = 300)

cat("Saved: figures/supplementary/figS7_prioritisation_misalignment_lenient.pdf/png\n")

# Save agreement table
write_csv(
  prioritisation_lenient %>%
    left_join(rho_district %>% select(district_idx, rho_median), by = "district_idx") %>%
    select(district_idx, idadmin2, admin1, admin2, admin1_label,
           seroprev_median, prob_above_60, mean_incidence, incidence_quantile,
           rho_median, model_priority_lenient, incidence_priority_lenient, agreement) %>%
    arrange(admin1_label, desc(seroprev_median)),
  "output/tables/prioritisation_agreement_lenient.csv"
)

cat("Saved: output/tables/prioritisation_agreement_lenient.csv\n")
cat(paste0("  Model high priority (median sero9 > 60%): ",
           sum(prioritisation_lenient$model_priority_lenient), "\n"))
cat(paste0("  Incidence high priority (top 50%): ",
           sum(prioritisation_lenient$incidence_priority_lenient), "\n"))
cat("  Agreement:\n")
print(agreement_summary_lenient)

#==============================================================================
# MODEL COMPARISON (MOVED TO SUPPLEMENTARY)
#==============================================================================
#
# NOTE: Covariate effects are now in main Figure 2.
# This section creates supplementary figures showing model comparison.
#
#==============================================================================

cat("\nCreating model comparison figures...\n")

# Model comparison - covariate effects (for supplementary)
fig_cov_foi_compare <- covariate_comparison %>%
  filter(type == "FOI") %>%
  ggplot(aes(x = covariate, y = median, color = model_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.3,
                position = position_dodge(width = 0.5)) +
  scale_color_manual(values = model_colors) +
  theme_Publication(base_size = 9) +
  labs(x = NULL, y = "Coefficient estimate", color = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")

fig_cov_rho_compare <- covariate_comparison %>%
  filter(type == "Reporting") %>%
  ggplot(aes(x = covariate, y = median, color = model_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.3,
                position = position_dodge(width = 0.5)) +
  scale_color_manual(values = model_colors) +
  theme_Publication(base_size = 9) +
  labs(x = NULL, y = "Coefficient estimate", color = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")

# Baseline FOI comparison across four model scenarios
fig_baseline_foi_compare <- baseline_foi_comparison %>%
  ggplot(aes(x = year, y = foi_median, color = model_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = foi_q5, ymax = foi_q95), width = 0.3, alpha = 0.5) +
  scale_color_manual(values = model_colors) +
  scale_x_continuous(breaks = years_data) +
  theme_Publication(base_size = 9) +
  labs(x = "Year", y = "Baseline FOI", color = NULL) +
  theme(legend.position = "bottom")

# Posterior predictive check placeholder
fig_ppc <- ggplot() +
  annotate("text", x = 0.5, y = 0.5,
           label = "Posterior predictive check\n(observed vs predicted cases)",
           size = 4, hjust = 0.5) +
  theme_void()

#==============================================================================
# MAIN FIGURES SUMMARY (RESTRUCTURED)
#==============================================================================
#
# Figure 1: Study overview & data availability
# Figure 2: Fundamental model estimates (baseline FOI, baseline rho, covariate effects)
# Figure 3: FOI spatial & temporal patterns (district-level variation by province)
# Figure 4: Reporting rate & surveillance capacity
# Figure 5: Seroprevalence validation & vaccine eligibility
#
# NOTE: Covariate effects were moved from old Figure 5 to new Figure 2 to separate
#       fundamental parameter estimates from epidemiological patterns/applications.
#
#==============================================================================

#==============================================================================
# SUPPLEMENTARY FIGURES
#==============================================================================

cat("\n")
cat("=================================================================\n")
cat("CREATING SUPPLEMENTARY FIGURES\n")
cat("=================================================================\n")

#==============================================================================
# S1-S3: MODEL DIAGNOSTICS
#==============================================================================

cat("Creating diagnostic figures (S16-S18)...\n")

# S1: MCMC trace plots for key parameters
fig_s16_trace <- mcmc_trace(
  primary_draws,
  pars = c("baseline_foi_logit[1]", "baseline_foi_logit[5]", "baseline_foi_logit[9]",
           "baseline_rho_logit", "lam_H_constant"),
  facet_args = list(ncol = 1)
) +
  theme_Publication(base_size = 9)

ggsave("figures/supplementary/fig_S16_trace_plots.pdf", fig_s16_trace,
       width = 10, height = 12, dpi = 300)

# S2: R-hat convergence diagnostic
rhat_summary <- primary_fit$summary %>%
  filter(!is.na(rhat)) %>%
  ggplot(aes(x = rhat)) +
  geom_histogram(bins = 50, fill = "#386cb0", alpha = 0.7) +
  geom_vline(xintercept = 1.01, linetype = "dashed", color = "red") +
  theme_Publication(base_size = 9) +
  labs(x = "R-hat", y = "Count")

ggsave("figures/supplementary/fig_S17_rhat_summary.pdf", rhat_summary,
       width = 8, height = 5, dpi = 300)

# S3: Effective sample size (ESS) diagnostic
ess_summary <- primary_fit$summary %>%
  filter(!is.na(ess_bulk)) %>%
  ggplot(aes(x = ess_bulk)) +
  geom_histogram(bins = 50, fill = "#386cb0", alpha = 0.7) +
  geom_vline(xintercept = 400, linetype = "dashed", color = "red") +
  theme_Publication(base_size = 9) +
  labs(x = "Bulk ESS", y = "Count")

ggsave("figures/supplementary/fig_S18_ess_summary.pdf", ess_summary,
       width = 8, height = 5, dpi = 300)

cat("Diagnostic figures saved (S16-S18).\n")

#==============================================================================
# S19-S25: FOI BY PROVINCE (DETAILED)
#==============================================================================

cat("Creating FOI by province figures (S19-S25)...\n")

province_fig_numbers <- c("S19", "S20", "S21", "S22", "S23", "S24", "S25")

for (i in seq_along(provinces_name)) {
  prov <- provinces_name[i]
  prov_label <- province_labels[prov]
  fig_num <- province_fig_numbers[i]

  # FOI trajectories by district for this province
  fig_foi_prov <- foi_district %>%
    filter(admin1 == prov) %>%
    ggplot(aes(x = year)) +
    geom_ribbon(aes(ymin = foi_q5, ymax = foi_q95), fill = "#386cb0", alpha = 0.3) +
    geom_line(aes(y = foi_median), color = "#386cb0", linewidth = 0.6) +
    facet_wrap(~admin2, scales = "free_y") +
    scale_x_continuous(breaks = c(2016, 2020, 2024)) +
    theme_Publication(base_size = 7) +
    labs(x = "Year", y = "FOI (per serotype)") +
    theme(strip.text = element_text(size = 6))

  ggsave(paste0("figures/supplementary/fig_", fig_num, "_foi_",
                tolower(gsub(" ", "_", prov_label)), ".pdf"),
         fig_foi_prov, width = 14, height = 10, dpi = 300)
}

cat("FOI by province figures saved (S19-S25).\n")

#==============================================================================
# S11: HISTORICAL FOI
#==============================================================================

cat("Creating historical FOI figure (S26)...\n")

# Historical FOI reconstruction (2006-2015)
lam_H_recent <- primary_fit$summary %>%
  filter(grepl("^lam_H_recent\\[", variable)) %>%
  mutate(
    indices = str_extract(variable, "\\[.*\\]"),
    indices = str_remove_all(indices, "[\\[\\]]")
  ) %>%
  separate(indices, into = c("district_idx", "year_idx"), sep = ",", convert = TRUE) %>%
  mutate(year = years_recent[year_idx]) %>%
  left_join(district_lookup, by = "district_idx") %>%
  select(district_idx, admin1, admin2, year, foi_median = median, foi_q5 = q5, foi_q95 = q95)

lam_H_constant <- primary_fit$summary %>%
  filter(variable == "lam_H_constant") %>%
  select(foi_median = median, foi_q5 = q5, foi_q95 = q95)

fig_s26_historical <- lam_H_recent %>%
  group_by(year) %>%
  summarise(
    foi_median = median(foi_median),
    foi_q25 = quantile(foi_median, 0.25),
    foi_q75 = quantile(foi_median, 0.75),
    .groups = "drop"
  ) %>%
  ggplot(aes(x = year)) +
  geom_ribbon(aes(ymin = foi_q25, ymax = foi_q75), fill = "#386cb0", alpha = 0.3) +
  geom_line(aes(y = foi_median), color = "#386cb0", linewidth = 1) +
  geom_hline(yintercept = lam_H_constant$foi_median, linetype = "dashed", color = "red") +
  annotate("text", x = min(years_recent), y = lam_H_constant$foi_median * 1.1,
           label = "Historical constant", hjust = 0, size = 3, color = "red") +
  theme_Publication(base_size = 9) +
  labs(x = "Year", y = "FOI (per serotype)")

ggsave("figures/supplementary/fig_S26_historical_foi.pdf", fig_s26_historical,
       width = 8, height = 5, dpi = 300)

cat("Historical FOI figure saved (S11).\n")

#==============================================================================
# S27-S33: REPORTING RATE BY PROVINCE
#==============================================================================

cat("Creating reporting rate by province figures (S27-S33)...\n")

rho_fig_numbers <- c("S27", "S28", "S29", "S30", "S31", "S32", "S33")

for (i in seq_along(provinces_name)) {
  prov <- provinces_name[i]
  prov_label <- province_labels[prov]
  fig_num <- rho_fig_numbers[i]

  # Reporting rate by district for this province
  fig_rho_prov <- rho_district %>%
    filter(admin1 == prov) %>%
    ggplot(aes(x = reorder(admin2, rho_median), y = rho_median)) +
    geom_point(color = "#386cb0", size = 2) +
    geom_errorbar(aes(ymin = rho_q5, ymax = rho_q95), width = 0.3, color = "#386cb0") +
    scale_y_continuous(labels = scales::percent) +
    coord_flip() +
    theme_Publication(base_size = 8) +
    labs(x = NULL, y = "Reporting rate")

  ggsave(paste0("figures/supplementary/fig_", fig_num, "_rho_",
                tolower(gsub(" ", "_", prov_label)), ".pdf"),
         fig_rho_prov, width = 8, height = 10, dpi = 300)
}

cat("Reporting rate by province figures saved (S27-S33).\n")

#==============================================================================
# S19: GAMMA BY PROVINCE
#==============================================================================

cat("Creating gamma figure (S34)...\n")

# Relative reporting rate for primary infections across all districts
fig_s34_gamma <- gamma_district %>%
  ggplot(aes(x = reorder(admin2, gamma_median), y = gamma_median)) +
  geom_point(aes(color = admin1_label), size = 1.5) +
  geom_errorbar(aes(ymin = gamma_q5, ymax = gamma_q95, color = admin1_label),
                width = 0.3, alpha = 0.5) +
  scale_color_manual(values = province_colors) +
  coord_flip() +
  theme_Publication(base_size = 6) +
  labs(x = NULL, y = "Relative primary reporting (gamma)", color = "Province") +
  theme(axis.text.y = element_text(size = 5))

ggsave("figures/supplementary/fig_S34_gamma_all_districts.pdf", fig_s34_gamma,
       width = 10, height = 16, dpi = 300)

cat("Gamma figure saved (S34).\n")

#==============================================================================
# S20-S22: SEROPREVALENCE DETAILS
#==============================================================================

cat("Creating seroprevalence detail figures (S20-S22)...\n")

# S35: Age-seroprevalence curves by province (showing district variation)
fig_s35_seroprev_age_all <- seroprev_by_age_2024 %>%
  group_by(admin1_label, age) %>%
  summarise(
    seroprev_median = median(seroprev_median),
    seroprev_min = min(seroprev_median),
    seroprev_max = max(seroprev_median),
    .groups = "drop"
  ) %>%
  ggplot(aes(x = age, y = seroprev_median, color = admin1_label)) +
  geom_ribbon(aes(ymin = seroprev_min, ymax = seroprev_max, fill = admin1_label),
              alpha = 0.2, color = NA) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = 9, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = province_colors) +
  scale_fill_manual(values = province_colors) +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(breaks = 1:15) +
  facet_wrap(~admin1_label, nrow = 2) +
  theme_Publication(base_size = 8) +
  labs(x = "Age (years)", y = "Seroprevalence") +
  theme(legend.position = "none")

ggsave("figures/supplementary/fig_S35_seroprev_age_by_province.pdf", fig_s35_seroprev_age_all,
       width = 14, height = 8, dpi = 300)

# S36: Seroprevalence model comparison (with vs without seroprevalence data)
fig_s36_seroprev_compare <- ggplot() +
  annotate("text", x = 0.5, y = 0.5,
           label = "Seroprevalence comparison:\nwith vs without seroprevalence data",
           size = 5, hjust = 0.5) +
  theme_void()

ggsave("figures/supplementary/fig_S36_seroprev_model_comparison.pdf", fig_s36_seroprev_compare,
       width = 10, height = 8, dpi = 300)

# S37: Temporal seroprevalence maps (requires shapefile)
if (shapefile_available) {
  cat("  S37: Creating seroprevalence maps by year...\n")
} else {
  fig_s37_seroprev_maps <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "Seroprevalence maps by year\n(requires shapefile)",
             size = 5, hjust = 0.5) +
    theme_void()

  ggsave("figures/supplementary/fig_S37_seroprev_maps_placeholder.pdf", fig_s37_seroprev_maps,
         width = 10, height = 8, dpi = 300)
}

cat("Seroprevalence detail figures saved (S35-S37).\n")

#==============================================================================
# S38-S41: MODEL COMPARISON DETAILS
#==============================================================================

cat("Creating model comparison figures (S23-S26)...\n")

# S38: FOI comparison across four model scenarios (by province)
fig_s38_foi_compare <- foi_comparison %>%
  mutate(admin1_label = factor(province_labels[admin1], levels = province_order)) %>%
  group_by(model_label, admin1_label, year) %>%
  summarise(foi_median = median(foi_median), .groups = "drop") %>%
  ggplot(aes(x = year, y = foi_median, color = model_label)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~admin1_label, nrow = 2) +
  scale_color_manual(values = model_colors) +
  scale_x_continuous(breaks = c(2016, 2020, 2024)) +
  theme_Publication(base_size = 8) +
  labs(x = "Year", y = "Median FOI", color = "Model") +
  theme(legend.position = "bottom")

ggsave("figures/supplementary/fig_S38_foi_model_comparison.pdf", fig_s38_foi_compare,
       width = 12, height = 8, dpi = 300)

# S39: Reporting rate comparison across four model scenarios
fig_s39_rho_compare <- rho_comparison %>%
  mutate(admin1_label = factor(province_labels[admin1], levels = province_order)) %>%
  ggplot(aes(x = admin1_label, y = rho_median, fill = model_label)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  scale_fill_manual(values = model_colors) +
  scale_y_continuous(labels = scales::percent) +
  theme_Publication(base_size = 9) +
  labs(x = NULL, y = "Reporting rate", fill = "Model") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")

ggsave("figures/supplementary/fig_S39_rho_model_comparison.pdf", fig_s39_rho_compare,
       width = 10, height = 6, dpi = 300)

# S40: Baseline reporting rate comparison across four model scenarios
# (baseline_rho_compare is extracted in section 4.3 above)

fig_s40_baseline_rho <- baseline_rho_compare %>%
  ggplot(aes(x = model_label, y = rho_median, color = model_label)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = rho_q5, ymax = rho_q95), width = 0.3) +
  scale_color_manual(values = model_colors) +
  scale_y_continuous(labels = scales::percent) +
  theme_Publication(base_size = 9) +
  labs(x = NULL, y = "Baseline reporting rate") +
  theme(legend.position = "none")

ggsave("figures/supplementary/fig_S40_baseline_rho_comparison.pdf", fig_s40_baseline_rho,
       width = 8, height = 5, dpi = 300)

# S41: AR(2) temporal autocorrelation parameters
ar2_params <- primary_fit$summary %>%
  filter(variable %in% c("yearly_rho", "yearly_rho1", "sigma_eps")) %>%
  mutate(
    param_label = case_when(
      variable == "yearly_rho" ~ "phi_1 (AR lag 1)",
      variable == "yearly_rho1" ~ "phi_2 (AR lag 2)",
      variable == "sigma_eps" ~ "sigma_eps (innovation SD)"
    )
  )

fig_s41_ar2 <- ar2_params %>%
  ggplot(aes(x = param_label, y = median)) +
  geom_point(size = 3, color = "#386cb0") +
  geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.2, color = "#386cb0") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  theme_Publication(base_size = 9) +
  labs(x = NULL, y = "Parameter estimate")

ggsave("figures/supplementary/fig_S41_ar2_parameters.pdf", fig_s41_ar2,
       width = 8, height = 5, dpi = 300)

cat("Model comparison figures saved (S38-S41).\n")

#==============================================================================
# SUMMARY TABLES
#==============================================================================

cat("\nCreating summary tables...\n")

# Table 1: FOI summary by district
table_foi_district <- foi_district_mean %>%
  arrange(admin1, admin2) %>%
  select(idadmin2, Province = admin1, District = admin2,
         `Mean FOI` = foi_mean)

write_csv(table_foi_district, "output/tables/table_foi_by_district.csv")

# Table 2: Reporting rate by district
table_rho_district <- rho_district %>%
  arrange(admin1, admin2) %>%
  select(idadmin2, Province = admin1, District = admin2,
         `Rho median` = rho_median, `Rho 5%` = rho_q5, `Rho 95%` = rho_q95)

write_csv(table_rho_district, "output/tables/table_rho_by_district.csv")

# Table 3: Seroprevalence at age 9 by district
table_seroprev_district <- seroprev_age9_2024 %>%
  arrange(admin1, admin2) %>%
  select(idadmin2, Province = admin1, District = admin2,
         `Seroprev median` = seroprev_median,
         `Seroprev 5%` = seroprev_q5, `Seroprev 95%` = seroprev_q95)

write_csv(table_seroprev_district, "output/tables/table_seroprev_age9_by_district.csv")

# Table 4: Province summary
table_province_summary <- foi_province %>%
  filter(year == 2024) %>%
  select(Province = admin1_label, `FOI 2024` = foi_median) %>%
  left_join(
    rho_province %>%
      select(Province = admin1_label, `Median rho` = rho_median, `N districts` = n_districts),
    by = "Province"
  ) %>%
  left_join(
    seroprev_by_age_province %>%
      filter(age == 9) %>%
      select(Province = admin1_label, `Seroprev age 9` = seroprev_median),
    by = "Province"
  )

write_csv(table_province_summary, "output/tables/table_province_summary.csv")

# Table 5: Covariate coefficients
table_covariates <- covariate_all %>%
  rename(Covariate = covariate, Type = type,
         Median = median, `5%` = q5, `95%` = q95)

write_csv(table_covariates, "output/tables/table_covariate_coefficients.csv")

# Table 6: Model comparison - key parameters
table_model_comparison <- baseline_foi_comparison %>%
  filter(year == 2024) %>%
  select(Model = model_label, `Baseline FOI 2024` = foi_median) %>%
  left_join(
    baseline_rho_compare %>%
      select(Model = model_label, `Baseline rho` = rho_median),
    by = "Model"
  )

write_csv(table_model_comparison, "output/tables/table_model_comparison.csv")

cat("Summary tables saved.\n")

#==============================================================================
# UNUSED/ALTERNATIVE FIGURES (FOR REFERENCE)
#==============================================================================
# This section contains code for figures that were explored but not included
# in the main manuscript. Keep for potential supplementary material or
# future revisions.
#==============================================================================

#------------------------------------------------------------------------------
# FIGURE 1 ALTERNATIVE: Data availability by age-stratification
#------------------------------------------------------------------------------
# Shows the number of districts in each province by age-stratification level
# (not used in final manuscript)

# data_availability <- district_lookup %>%
#   mutate(
#     age_groups = provinces_age_groups[admin1],
#     data_type = case_when(
#       age_groups == 9 ~ "9 age groups",
#       age_groups == 4 ~ "4 age groups",
#       age_groups == 0 ~ "Aggregate only",
#       TRUE ~ "Unknown"
#     ),
#     data_type = factor(data_type, levels = c("9 age groups", "4 age groups", "Aggregate only"))
#   ) %>%
#   mutate(admin1_label = province_labels[admin1])
#
# fig3_data_availability <- data_availability %>%
#   count(admin1_label, data_type) %>%
#   mutate(admin1_label = str_replace(admin1_label, " ", "\n")) %>%
#   ggplot(aes(x = admin1_label, y = n, fill = data_type)) +
#   geom_col() +
#   scale_fill_manual(values = c("9 age groups" = "#386cb0",
#                                "4 age groups" = "#fdb462",
#                                "Aggregate only" = "#7fc97f")) +
#   theme_Publication(base_size = 8) +
#   labs(x = NULL, y = "Number of districts", fill = NULL, tag = "B") +
#   theme(legend.margin = margin(t = -5, r = 0, b = 0, l = 0),
#         legend.box.margin = margin(t = -5, r = 0, b = 0, l = 0))

#------------------------------------------------------------------------------
# FIGURE 2 ALTERNATIVE: FOI trajectories for representative districts
#------------------------------------------------------------------------------
# Shows FOI over time for high/medium/low transmission districts
# (not used in final manuscript - province-level comparison preferred)

# foi_quantiles <- foi_district_mean %>%
#   summarise(
#     q10 = quantile(foi_mean, 0.10),
#     q50 = quantile(foi_mean, 0.50),
#     q90 = quantile(foi_mean, 0.90)
#   )
#
# # Select 3 representative districts (one per transmission category)
# selected_districts <- foi_district_mean %>%
#   mutate(
#     dist_to_q90 = abs(foi_mean - foi_quantiles$q90),
#     dist_to_q50 = abs(foi_mean - foi_quantiles$q50),
#     dist_to_q10 = abs(foi_mean - foi_quantiles$q10)
#   ) %>%
#   mutate(
#     min_dist = pmin(dist_to_q90, dist_to_q50, dist_to_q10),
#     category = case_when(
#       min_dist == dist_to_q90 ~ "High transmission",
#       min_dist == dist_to_q50 ~ "Medium transmission",
#       min_dist == dist_to_q10 ~ "Low transmission"
#     )
#   ) %>%
#   group_by(category) %>%
#   slice_min(min_dist, n = 1, with_ties = FALSE) %>%
#   ungroup() %>%
#   select(district_idx, admin1, admin2, foi_mean, category)
#
# fig4_selected <- foi_district %>%
#   filter(district_idx %in% selected_districts$district_idx) %>%
#   left_join(selected_districts %>% select(district_idx, category), by = "district_idx") %>%
#   ggplot(aes(x = year, color = category, fill = category)) +
#   geom_ribbon(aes(ymin = foi_q5 * 4, ymax = foi_q95 * 4), alpha = 0.2, color = NA) +
#   geom_line(aes(y = foi_median * 4), linewidth = 0.8) +
#   geom_point(aes(y = foi_median * 4), size = 1.5) +
#   scale_color_manual(values = c("High transmission" = "#ef3b2c",
#                                 "Medium transmission" = "#fdb462",
#                                 "Low transmission" = "#386cb0")) +
#   scale_fill_manual(values = c("High transmission" = "#ef3b2c",
#                                "Medium transmission" = "#fdb462",
#                                "Low transmission" = "#386cb0")) +
#   scale_x_continuous(breaks = years_data) +
#   theme_Publication(base_size = 8) +
#   labs(x = "Year", y = "FOI", color = NULL, fill = NULL, tag = "C") +
#   theme(legend.position = "bottom")

#==============================================================================
# PRINT SUMMARY
#==============================================================================

cat("\n")
cat("=================================================================\n")
cat("REAL DATA ANALYSIS COMPLETE\n")
cat("=================================================================\n")

cat("\nStudy summary:\n")
cat(paste0("  Provinces: ", n_provinces, "\n"))
cat(paste0("  Districts: ", n_districts, "\n"))
cat(paste0("  Years: ", min(years_data), "-", max(years_data), "\n"))

cat("\nKey findings (Full model):\n")
cat(paste0("  Baseline FOI 2024: ", round(baseline_foi$foi_median[9], 4),
           " (", round(baseline_foi$foi_q5[9], 4), "-", round(baseline_foi$foi_q95[9], 4), ")\n"))
cat(paste0("  Median reporting rate: ", round(median(rho_district$rho_median) * 100, 1), "%\n"))
cat(paste0("  Median seroprevalence age 9 (2024): ",
           round(median(seroprev_age9_2024$seroprev_median) * 100, 1), "%\n"))

cat("\nOutputs saved:\n")
cat("  Main figures: figures/main/fig3-5_*.pdf\n")
cat("  Supplementary figures: figures/supplementary/fig_S16-S26_*.pdf\n")
cat("  Tables: output/tables/table_*.csv\n")

if (!shapefile_available) {
  cat("\nNOTE: Maps were skipped (shapefile not available).\n")
  cat("  To enable maps, provide shapefile with 'idadmin2' join column.\n")
}

cat("=================================================================\n")
