#==============================================================================
# SYNTHETIC DENGUE DATA GENERATION FOR MODEL VALIDATION
# Hierarchical Catalytic Model with Covariates and Asymmetric Age Grouping
#==============================================================================
#
# PURPOSE:
# --------
# Generates synthetic age-stratified dengue case data following the generative 
# model structure to enable parameter recovery validation. Supports multiple 
# age-grouping scenarios with asymmetric structures across districts.
#
# KEY FEATURES:
# - Individual-age (0-99) case generation
# - Population pyramids based on Indonesia's population pyramid
# - Multi-annual outbreak cycles at national level
# - Time-varying and constant covariates at province and district levels
# - Historical FOI with trend and cycles
# - Flexible age grouping scenarios:
#   * Scenario 1: All districts with 9 age groups + with no covariates
#   * Scenario 2: All districts with 4 age groups + with no covariates
#   * Scenario 3: Mixed (2 provinces with 9 groups, 3 with 4 groups) + with no covariates
#   * Scenario 4: Mixed varied (1 province 9 groups, 1 with 4 groups, 3 aggregate) + with no covariates
#
# OUTPUT:
# -------
# - synthetic_dengue_data_all_scenarios.rds: Complete synthetic data for all scenarios
# - Ready for Stan model fitting with asymmetric age grouping support
#
# REQUIREMENTS:
# - data/raw/pop-pyramid-indonesia.csv: Indonesia population pyramid by 5-year age groups
#
# AUTHOR: Bimandra A Djaafara
# DATE: 17 January 2026
# VERSION: 1.0
#==============================================================================

#==============================================================================
# 0. LOAD LIBRARIES AND HELPER FUNCTIONS
#==============================================================================

library(tidyverse)
library(tidyr)
library(dplyr)
library(purrr)
library(rlang)
library(ggplot2)
library(scales)
library(truncnorm)
library(glue)

# Source shared functions (includes logit(), prepare_stan_covariates(), etc.)
source("script/00-functions.R")

# Helper function: Check if value meets condition (for printing)
`%if%` <- function(x, cond) if (cond) x else ""

#==============================================================================
# 1. SET UP SIMULATION PARAMETERS
#==============================================================================

# Simulation dimensions
n_provinces <- 5
n_districts_per_prov <- 10
n_districts_total <- n_provinces * n_districts_per_prov
n_years <- 9
years <- 2016:2024
n_age_groups <- 4

# Catalytic model parameters
lambda_max <- 0.25
n_serotypes <- 4
hist_length <- 60  # years of historical FOI

# True covariate effects (to be recovered)
# Province-level covariates
alpha_X_prov_true <- c(
  rainfall = 0.15,
  temperature_anomaly = -0.10
)
n_covariates_prov <- length(alpha_X_prov_true)

# District-level covariates
alpha_X_dist_true <- c(
  urbanisation = 0.2,
  population_density = 0.18,
  humidity = 0.12
)
n_covariates_dist <- length(alpha_X_dist_true)

# True reporting parameters
beta_rho_true <- -3.0  # logit scale (~0.047)
alpha_surv_prov_true <- 0.6
alpha_surv_dist_true <- 1.0
sigma_epsilon_rho_true <- 0.3

# True relative reporting (gamma)
gamma_prov_true <- 0.2  # on probability scale
sigma_gamma_true <- 0.1  # on logit scale

# AR(2) parameters for district-level temporal effects
phi_1_true <- 0.7
phi_2_true <- 0.15
sigma_eps_true <- 0.08

# Historical FOI
lam_H_constant_true <- 0.01
lam_H_recent_mean_true <- 0.03

# Overdispersion parameters
phi_withage_true <- 0.5

#==============================================================================
# 2. CREATE DISTRICT AND PROVINCE STRUCTURE
#==============================================================================

district_structure <- expand_grid(
  province_id = 1:n_provinces,
  district_id_in_prov = 1:n_districts_per_prov
) %>%
  mutate(
    district_id = row_number(),
    province_name = glue("Province_{province_id}"),
    district_name = glue("District_{province_id}_{district_id_in_prov}")
  ) %>%
  select(district_id, district_id_in_prov, province_id, province_name, district_name)

#==============================================================================
# 3. GENERATE NATIONAL BASELINE FOI WITH MULTI-ANNUAL CYCLES
#==============================================================================

set.seed(73)

baseline_foi_logit <- tibble(
  year_idx = 1:n_years,
  year = years
) %>%
  mutate(
    cycle_effect = sin(2 * pi * year_idx / 3.5) * 0.5,
    random_noise = rnorm(n(), mean = 0, sd = 0.1),
    baseline_foi_logit = -2.0 + cycle_effect + random_noise,
    baseline_foi = plogis(baseline_foi_logit)
  ) %>%
  select(year_idx, year, cycle_effect, random_noise, baseline_foi_logit, baseline_foi)

print("National baseline FOI trajectory (with multi-annual cycles):")
print(baseline_foi_logit)

#==============================================================================
# 4. GENERATE DISTRICT AND PROVINCE-LEVEL COVARIATES
#==============================================================================

set.seed(74)

# District-level covariates (constant across years)
district_covariates_const <- district_structure %>%
  mutate(
    urbanisation = rnorm(n(), mean = 0, sd = 1),
    population_density = rnorm(n(), mean = 0, sd = 1)
  ) %>%
  select(district_id, province_id, urbanisation, population_density) %>%
  pivot_longer(
    cols = c(urbanisation, population_density),
    names_to = "covariate",
    values_to = "value"
  ) %>%
  crossing(year = years) %>%
  arrange(covariate, year, district_id)

print(district_covariates_const)

# Province-level covariates (time-varying)
set.seed(75)

province_covariates_time <- expand_grid(
  province_id = 1:n_provinces,
  year = years
) %>%
  mutate(
    rainfall = rnorm(n(), mean = 0, sd = 1),
    temperature_anomaly = rnorm(n(), mean = 0, sd = 1)
  ) %>%
  pivot_longer(
    cols = c(rainfall, temperature_anomaly),
    names_to = "covariate",
    values_to = "value"
  ) %>%
  arrange(covariate, year, province_id)

print(province_covariates_time)

# District-level covariates (time-varying)
set.seed(76)

district_covariates_time <- expand_grid(
  district_id = 1:n_districts_total,
  year = years
) %>%
  left_join(district_structure, by = "district_id") %>%
  mutate(
    humidity = rnorm(n(), mean = 0, sd = 1)
  ) %>%
  pivot_longer(
    cols = humidity,
    names_to = "covariate",
    values_to = "value"
  ) %>%
  arrange(covariate, year, district_id)

print(district_covariates_time)

# Combine all covariates
all_covariates_long <- bind_rows(
  district_covariates_const %>%
    mutate(covariate_type = "district_const"),
  province_covariates_time %>%
    mutate(covariate_type = "province_time"),
  district_covariates_time %>%
    mutate(covariate_type = "district_time")
)

print("Summary of covariate structure:")
print(all_covariates_long %>%
        group_by(covariate_type, covariate) %>%
        summarise(n = n(), .groups = "drop"))

# Create surveillance capacity by province
surveillance_capacity_prov <- tibble(
  province_id = 1:n_provinces,
  surv_cap_prov = seq(from = 0.3, to = 0.8, length.out = n_provinces) %>%
    scales::rescale(to = c(-1, 1))
)

# Create surveillance capacity by district
set.seed(77)
surveillance_capacity_dist <- district_structure %>%
  left_join(surveillance_capacity_prov, by = "province_id") %>%
  mutate(
    surv_cap_dist = surv_cap_prov + rnorm(n(), mean = 0, sd = 0.3)
  ) %>%
  select(district_id, province_id, surv_cap_prov, surv_cap_dist)

print(surveillance_capacity_dist)

#==============================================================================
# 4A. CREATE STAN-READY COVARIATE MATRICES
#==============================================================================

# Province-level covariates
province_covariates_prov <- province_covariates_time %>%
  pivot_wider(
    id_cols = c(province_id, year),
    names_from = covariate,
    values_from = value
  ) %>%
  arrange(province_id, year)

covariates_prov_names <- province_covariates_time %>%
  distinct(covariate) %>%
  pull(covariate)

X_prov_array <- array(NA_real_, dim = c(n_covariates_prov, n_years, n_provinces))

for (k in seq_along(covariates_prov_names)) {
  cov_name <- covariates_prov_names[k]
  cov_data <- province_covariates_prov %>%
    select(province_id, year, all_of(cov_name))
  
  for (t in 1:n_years) {
    for (p in 1:n_provinces) {
      year_val <- years[t]
      X_prov_array[k, t, p] <- cov_data %>%
        filter(province_id == p, year == year_val) %>%
        pull(all_of(cov_name)) %>%
        ifelse(length(.) > 0, ., NA_real_)
    }
  }
}

# District-level covariates
district_covariates_const_wide <- district_covariates_const %>%
  pivot_wider(
    id_cols = c(district_id, province_id, year),
    names_from = covariate,
    values_from = value
  ) %>%
  arrange(district_id, year)

district_covariates_time_wide <- district_covariates_time %>%
  select(district_id, province_id, year, covariate, value) %>%
  pivot_wider(
    id_cols = c(district_id, province_id, year),
    names_from = covariate,
    values_from = value
  ) %>%
  arrange(district_id, year)

district_covariates_combin <- district_covariates_const_wide %>%
  left_join(district_covariates_time_wide)

covariates_dist_names <- c(
  district_covariates_const %>% distinct(covariate) %>% pull(covariate),
  district_covariates_time %>% distinct(covariate) %>% pull(covariate)
)

X_dist_array <- array(NA_real_, dim = c(n_covariates_dist, n_years, n_districts_total))

for (k in seq_along(covariates_dist_names)) {
  cov_name <- covariates_dist_names[k]
  cov_data <- district_covariates_combin %>%
    select(district_id, year, all_of(cov_name))
  
  for (t in 1:n_years) {
    for (d in 1:n_districts_total) {
      year_val <- years[t]
      X_dist_array[k, t, d] <- cov_data %>%
        filter(district_id == d, year == year_val) %>%
        pull(all_of(cov_name)) %>%
        ifelse(length(.) > 0, ., NA_real_)
    }
  }
}

print("Covariate array dimensions for Stan:")
print(paste("X_prov: [", n_covariates_prov, ",", n_years, ",", n_provinces, "]"))
print(paste("X_dist: [", n_covariates_dist, ",", n_years, ",", n_districts_total, "]"))

#==============================================================================
# 5. GENERATE DISTRICT-LEVEL AR(2) RESIDUALS
#==============================================================================

ar2_residuals_list <- list()
for (i in seq_len(n_districts_total)) {
  
  set.seed(78)
  
  ar_vec <- rep(NA, n_years)
  ar_vec[1] <- rnorm(1, 0, 0.02)
  ar_vec[2] <- rnorm(1, 0, sigma_eps_true)
  for (j in 3:n_years) {
    eps_t_vec <- ar_vec[!is.na(ar_vec)]
    ar_vec[j] <- phi_1_true * eps_t_vec[j - 2] + phi_2_true * eps_t_vec[j - 1] + rnorm(1, 0, sigma_eps_true)
  }
  
  ar2_residuals_list[[i]] <- district_structure %>%
    filter(district_id == i) %>%
    crossing(year_idx = 1:n_years) %>%
    mutate(eps_t = ar_vec, year = year_idx + 2015) %>%
    select(district_id, province_id, year_idx, year, eps_t)
  
}
ar2_residuals <- bind_rows(ar2_residuals_list)

print(ar2_residuals)

#==============================================================================
# 6. GENERATE DISTRICT-LEVEL FOI
#==============================================================================

set.seed(79)

district_foi_list <- list()
for (i in seq_len(n_districts_total)) {
  
  working_district <- district_structure %>% filter(district_id == i)
  province_id <- working_district$province_id
  district_id <- working_district$district_id
  
  ar2 <- ar2_residuals %>%
    filter(district_id == i) %>%
    arrange(year_idx) %>%
    pull(eps_t)
  
  X_prov_effect <- vector()
  X_dist_effect <- vector()
  foi_logit <- vector()
  lam_t <- vector()
  
  for (year_idx in seq_len(n_years)) {
    
    prov_eff <- 0
    for (k in 1:n_covariates_prov) {
      prov_eff <- prov_eff + X_prov_array[k, year_idx, province_id] * alpha_X_prov_true[k]
    }
    
    dist_eff <- 0
    for (k in 1:n_covariates_dist) {
      dist_eff <- dist_eff + X_dist_array[k, year_idx, district_id] * alpha_X_dist_true[k]
    }
    
    X_prov_effect[year_idx] <- prov_eff
    X_dist_effect[year_idx] <- dist_eff
    
    foi_logit[year_idx] <- baseline_foi_logit$baseline_foi_logit[year_idx] + X_prov_effect[year_idx] + X_dist_effect[year_idx] + ar2[year_idx]
    lam_t[year_idx] <- lambda_max * plogis(foi_logit[year_idx])
    
  }
  
  district_foi_list[[i]] <- working_district %>%
    slice(rep(1:n(), each = n_years)) %>%
    mutate(
      year_idx = 1:n_years,
      year = years,
      baseline_foi_logit = baseline_foi_logit$baseline_foi_logit,
      X_prov_effect = X_prov_effect,
      X_dist_effect = X_dist_effect,
      eps_t = ar2,
      foi_logit = foi_logit,
      lam_t = lam_t
    )
  
}
district_foi <- bind_rows(district_foi_list)

district_foi_mean <- district_foi %>%
  group_by(district_id, province_id) %>%
  summarise(mean_lam = mean(lam_t), .groups = "drop")

print(district_foi_mean)

print("District-level FOI summary:")
print(district_foi %>%
        group_by(year) %>%
        summarise(
          mean_lam = mean(lam_t),
          sd_lam = sd(lam_t),
          min_lam = min(lam_t),
          max_lam = max(lam_t),
          .groups = "drop"
        ))

#==============================================================================
# 7. GENERATE HISTORICAL FOI WITH REALISTIC PATTERNS
#==============================================================================

set.seed(80)

hist_years_back <- 30
hist_years_back_with_trend <- hist_years_back - 10
hist_year_indices <- seq(1, hist_years_back, by = 1)
hist_calendar_years <- 2016 - hist_years_back + rev(hist_year_indices) - 1
growth_over_20_years <- 4

historical_recent <- district_structure %>%
  crossing(tibble(
    year_idx_hist = hist_year_indices,
    year_hist = hist_calendar_years
  )) %>%
  left_join(district_foi_mean) %>%
  mutate(
    cycle_component = sin(2 * pi * year_idx_hist / 4.0) * 0.5,
    trend_component = ifelse(year_idx_hist %in% 1:10, 1, 1 - ((year_idx_hist - 10) - 1) * (1 - 1 / growth_over_20_years) / (hist_years_back_with_trend - 1)),
    noise = rnorm(n(), 0, 0.0025),
    lam_H = (mean_lam + (mean_lam * cycle_component)) * trend_component + noise
  ) %>%
  select(district_id, district_id_in_prov, province_id, year_idx_hist, year_hist, lam_H)

print(historical_recent)

# Historical FOI for distant past
hist_years_constant <- seq(hist_years_back + 1, hist_length, by = 1)
hist_calendar_years_const <- 2016 - hist_years_constant

historical_constant_baseline <- historical_recent %>%
  filter(year_idx_hist %in% 27:30) %>%
  group_by(district_id, district_id_in_prov, province_id) %>%
  summarise(lam_H_constant_baseline = mean(lam_H)) %>%
  ungroup()

set.seed(81)

historical_constant <- district_structure %>%
  crossing(tibble(
    year_idx_hist = hist_years_constant,
    year_hist = hist_calendar_years_const
  )) %>%
  left_join(historical_constant_baseline) %>%
  mutate(
    lam_H = rtruncnorm(1, a = 0, b = Inf, mean = lam_H_constant_baseline, sd = 0.001)
  ) %>%
  select(district_id, district_id_in_prov, province_id, year_idx_hist, year_hist, lam_H)

print(historical_constant)

historical_foi <- bind_rows(
  historical_recent,
  historical_constant
) %>%
  arrange(district_id, year_idx_hist)

print("Historical FOI pattern (sample, district 1):")
print(historical_foi %>%
        filter(district_id == 1) %>%
        head(35))

#==============================================================================
# 8. GENERATE REPORTING PARAMETERS
#==============================================================================

set.seed(82)

reporting_params <- surveillance_capacity_dist %>%
  mutate(
    rho_logit = beta_rho_true +
      alpha_surv_prov_true * surv_cap_prov +
      alpha_surv_dist_true * surv_cap_dist +
      rnorm(n(), 0, sigma_epsilon_rho_true),
    rho = plogis(rho_logit),
    rho = pmax(pmin(rho, 0.99), 0.01)
  ) %>%
  select(district_id, province_id, rho)

print(reporting_params)

set.seed(83)

gamma_params <- district_structure %>%
  left_join(reporting_params, by = c("district_id", "province_id")) %>%
  mutate(
    gamma_logit = logit(gamma_prov_true) + rnorm(1, 0, sigma_gamma_true),
    gamma_logit = gamma_logit + rnorm(n(), 0, 0.1),
    gamma = plogis(gamma_logit),
    gamma = pmax(pmin(gamma, 0.99), 0.01)
  ) %>%
  select(district_id, province_id, gamma)

print(gamma_params)

reporting_params <- reporting_params %>%
  left_join(gamma_params, by = c("district_id", "province_id"))

print("Reporting parameters summary:")
print(reporting_params %>%
        summarise(
          mean_rho = mean(rho),
          sd_rho = sd(rho),
          mean_gamma = mean(gamma),
          sd_gamma = sd(gamma),
          .groups = "drop"
        ))

#==============================================================================
# 9. GENERATE POPULATION BY INDIVIDUAL AGE (0-99)
#==============================================================================

set.seed(84)

total_pop <- district_structure %>%
  mutate(total_pop = round(rnorm(n(), 1000000, 200000)))

print(total_pop)

pop_pyramid_idn <- read_csv("data/raw/pop-pyramid-indonesia.csv")
pop_pyramid <- pop_pyramid_idn %>%
  mutate(age_group = factor(age_group, levels = pop_pyramid_idn$age_group))

pop_district_list <- list()
for (i in 1:n_districts_total) {
  
  popdist <- total_pop %>% filter(district_id == i) %>% pull(total_pop)
  popdist_byage <- as.numeric(rmultinom(1, popdist, pop_pyramid$prop))
  pop_district_list[[i]] <- district_structure %>%
    filter(district_id == i) %>%
    crossing(pop_pyramid) %>%
    mutate(pop_base = popdist_byage)
  
}
pop_district <- bind_rows(pop_district_list) %>%
  filter(age_group != "100+")

set.seed(85)

district_age_growth_rates <- expand_grid(
  district_id = 1:n_districts_total,
  age_group_idx = 1:20
) %>%
  left_join(district_structure, by = "district_id") %>%
  mutate(
    age_group = levels(pop_district$age_group)[1:20][age_group_idx],
    growth_rate = runif(n(), min = 0.01, max = 0.02)
  ) %>%
  select(district_id, province_id, age_group_idx, age_group, growth_rate)

print(district_age_growth_rates)

set.seed(86)

population_data <- expand_grid(
  district_id = 1:n_districts_total,
  year = years,
  age_group_idx = 1:20
) %>%
  left_join(district_structure, by = "district_id") %>%
  left_join(district_age_growth_rates,
            by = c("district_id", "province_id", "age_group_idx")
  ) %>%
  mutate(
    age_group = levels(pop_district$age_group)[1:20][age_group_idx]
  ) %>%
  left_join(pop_district) %>%
  mutate(
    year_offset = as.numeric(year) - min(as.numeric(years)),
    pop_with_growth = pop_base * (1 + growth_rate)^year_offset,
    pop_noise = pop_with_growth * (1 + rnorm(n(), 0, 0.005)),
    pop = pmax(round(pop_noise), 100)
  ) %>%
  select(district_id, province_id, year, age_group_idx, age_group, growth_rate, pop)

print(population_data)

set.seed(87)

population_data_granular_list <- list()
for (i in 1:n_districts_total) {
  
  pop_granular_years <- list()
  for (j in seq_len(length(years))) {
    
    pop_age_years <- vector()
    for (k in 1:20) {
      pop_total_age_years <- population_data %>%
        filter(district_id == i & year == years[j] & age_group == levels(pop_district$age_group)[1:20][k]) %>%
        pull(pop)
      pop_age_years <- c(pop_age_years, as.numeric(rmultinom(1, pop_total_age_years, c(0.2, 0.2, 0.2, 0.2, 0.2))))
    }
    
    pop_granular_years[[j]] <- tibble(district_id = i, year = years[j], age = 0:99, pop = pop_age_years)
    
  }
  
  population_data_granular_list[[i]] <- bind_rows(pop_granular_years)
}
population_data_granular <- bind_rows(population_data_granular_list)

print(population_data_granular)

#==============================================================================
# 10. GENERATE EXPECTED CASES USING CATALYTIC MODEL (BY INDIVIDUAL AGES)
#==============================================================================

all_foi <- bind_rows(
  historical_foi %>%
    select(district_id, province_id, year_hist, lam_H) %>%
    rename(year = year_hist) %>%
    mutate(foi = lam_H) %>%
    select(district_id, province_id, year, foi),
  district_foi %>%
    select(district_id, province_id, year, lam_t) %>%
    rename(foi = lam_t) %>%
    select(district_id, province_id, year, foi)
) %>%
  arrange(district_id, year) %>%
  left_join(district_structure, by = c("district_id", "province_id"))

print("Combined FOI dataframe (first 20 rows):")
print(head(all_foi, 20))

calc_immunity_by_age <- function(district_id, year, age, all_foi_data) {
  
  if (age == 0) {
    return(list(susc = 1.0, mono = 0.0))
  }
  
  birth_year <- year - age
  
  cumulative_foi <- all_foi_data %>%
    filter(district_id == !!district_id,
           year >= !!birth_year,
           year < !!year) %>%
    pull(foi) %>%
    sum()
  
  susc <- exp(-n_serotypes * cumulative_foi)
  mono <- n_serotypes * exp(-(n_serotypes - 1) * cumulative_foi) * (1 - exp(-cumulative_foi))
  
  return(list(susc = susc, mono = mono))
}

set.seed(88)

expected_cases_by_age <- expand_grid(
  district_id = 1:n_districts_total,
  year = years,
  age = 0:99
) %>%
  left_join(
    district_foi %>% select(district_id, year, lam_t),
    by = c("district_id", "year")
  ) %>%
  mutate(
    immunity = pmap(
      list(district_id, year, age),
      ~ calc_immunity_by_age(..1, ..2, ..3, all_foi)
    ),
    susc = map_dbl(immunity, "susc"),
    mono = map_dbl(immunity, "mono")
  ) %>%
  mutate(
    I1_rate = n_serotypes * lam_t * susc,
    I2_rate = (n_serotypes - 1) * lam_t * mono
  ) %>%
  left_join(
    population_data_granular %>% select(district_id, year, age, pop),
    by = c("district_id", "year", "age")
  ) %>%
  left_join(reporting_params, by = "district_id") %>%
  mutate(
    E_cases_age = rho * (gamma * I1_rate + I2_rate) * pop,
    E_cases_age = pmax(E_cases_age, 0)
  ) %>%
  select(district_id, province_id, year, age, lam_t, susc, mono,
         I1_rate, I2_rate, rho, gamma, pop, E_cases_age) %>%
  filter(age != 0)

print(expected_cases_by_age)

#==============================================================================
# 11. SIMULATE OBSERVED CASE DATA (NEGATIVE BINOMIAL)
#==============================================================================

set.seed(89)

observed_cases_by_age <- expected_cases_by_age %>%
  mutate(
    cases_obs = map_dbl(
      E_cases_age,
      ~ rnbinom(n = 1, size = phi_withage_true, mu = .)
    ),
    cases_obs = pmax(cases_obs, 0)
  ) %>%
  select(district_id, province_id, year, age, lam_t, susc, mono,
         I1_rate, I2_rate, rho, gamma, pop, E_cases_age, cases_obs)

print(observed_cases_by_age)

print("Observed cases by individual age (sample: district 1, year 2016, ages 1-10):")
print(observed_cases_by_age %>%
        filter(district_id == 1, year == 2016, age <= 10))

#==============================================================================
# 12. CREATE AGE-GROUPING SCENARIOS
#==============================================================================

nine_age_groups <- tibble(
  age = 1:99,
  age_group = rep(c("1-4", "5-9", "10-14", "15-19", "20-44", "45-54", "55-64", "65-74", "75-99"),
                  c(4, 5, 5, 5, 25, 10, 10, 10, 25)
  ),
  lower = rep(c(1, 5, 10, 15, 20, 45, 55, 65, 75),
              c(4, 5, 5, 5, 25, 10, 10, 10, 25)
  ),
  upper = rep(c(4, 9, 14, 19, 44, 54, 64, 74, 99),
              c(4, 5, 5, 5, 25, 10, 10, 10, 25)
  ),
  grouping = 9
)

four_age_groups <- tibble(
  age = 1:99,
  age_group = rep(c("1-4", "5-14", "15-44", "45-99"),
                  c(4, 10, 30, 55)
  ),
  lower = rep(c(1, 5, 15, 45),
              c(4, 10, 30, 55)
  ),
  upper = rep(c(4, 14, 44, 99),
              c(4, 10, 30, 55)
  ),
  grouping = 4
)

one_age_groups <- tibble(
  age = 1:99,
  age_group = rep(c("1-99"), c(99)),
  lower = rep(c(1), c(99)),
  upper = rep(c(99), c(99)),
  grouping = 1
)

age_group_scenarios <- list(
  scenario_1 = cbind(
    tibble(province_id = rep(1:5, each = 99), scenario = "9_groups_all"),
    bind_rows(nine_age_groups, nine_age_groups, nine_age_groups, nine_age_groups, nine_age_groups)
  ),
  scenario_2 = cbind(
    tibble(province_id = rep(1:5, each = 99), scenario = "4_groups_all"),
    bind_rows(four_age_groups, four_age_groups, four_age_groups, four_age_groups, four_age_groups)
  ),
  scenario_3 = cbind(
    tibble(province_id = rep(1:5, each = 99), scenario = "mixed_2prov_9groups"),
    bind_rows(nine_age_groups, nine_age_groups, four_age_groups, four_age_groups, four_age_groups)
  ),
  scenario_4 = cbind(
    tibble(province_id = rep(1:5, each = 99), scenario = "mixed_3prov_varied"),
    bind_rows(nine_age_groups, four_age_groups, one_age_groups, one_age_groups, one_age_groups)
  )
)

#==============================================================================
# 13. AGGREGATE OBSERVED CASES TO AGE GROUPS BY SCENARIO
#==============================================================================

aggregate_cases_by_scenario <- function(cases_data, age_bounds) {
  cases_data %>%
    select(district_id, province_id, year, age, pop, E_cases_age, cases_obs) %>%
    left_join(age_bounds) %>%
    group_by(scenario, district_id, province_id, year, age_group, grouping, lower, upper) %>%
    summarise(
      cases_obs = sum(cases_obs),
      pop = sum(pop),
      E_cases = sum(E_cases_age),
      .groups = "drop"
    ) %>%
    arrange(district_id, year, lower)
}

observed_cases_scenario_1 <- aggregate_cases_by_scenario(
  observed_cases_by_age,
  age_group_scenarios$scenario_1
)

observed_cases_scenario_2 <- aggregate_cases_by_scenario(
  observed_cases_by_age,
  age_group_scenarios$scenario_2
)

observed_cases_scenario_3 <- aggregate_cases_by_scenario(
  observed_cases_by_age,
  age_group_scenarios$scenario_3
)

observed_cases_scenario_4 <- aggregate_cases_by_scenario(
  observed_cases_by_age,
  age_group_scenarios$scenario_4
)

all_scenarios <- bind_rows(
  observed_cases_scenario_1,
  observed_cases_scenario_2,
  observed_cases_scenario_3,
  observed_cases_scenario_4
)

print("Observed cases by scenario (sample: scenario 1):")
print(observed_cases_scenario_1 %>%
        filter(district_id == 1, year == 2016))

#==============================================================================
# 14. PREPARE STAN INPUT FOR EACH SCENARIO (ASYMMETRIC AGE GROUPING)
#==============================================================================

prepare_stan_data_by_scenario <- function(scenario_cases, scenario_name) {
  
  district_age_info <- scenario_cases %>%
    group_by(district_id, province_id) %>%
    summarise(
      nA = n_distinct(age_group),
      grouping = first(grouping),
      .groups = "drop"
    ) %>%
    arrange(district_id)
  
  nA_max <- max(district_age_info$nA)
  
  age_group_idx_map <- scenario_cases %>%
    distinct(district_id, province_id, age_group, grouping) %>%
    group_by(district_id, province_id) %>%
    mutate(age_group_idx = row_number()) %>%
    ungroup()
  
  cases_by_age_array <- array(0, dim = c(n_districts_total, n_years, nA_max))
  
  for (d in 1:n_districts_total) {
    nA_d <- district_age_info %>% filter(district_id == d) %>% pull(nA)
    
    cases_d <- scenario_cases %>%
      filter(district_id == d) %>%
      left_join(
        age_group_idx_map %>% filter(district_id == d) %>% select(age_group, age_group_idx),
        by = "age_group"
      ) %>%
      arrange(year, age_group_idx) %>%
      select(year, age_group_idx, cases_obs) %>%
      pivot_wider(
        id_cols = year,
        names_from = age_group_idx,
        values_from = cases_obs,
        values_fill = 0
      ) %>%
      select(-year) %>%
      as.matrix()
    
    cases_by_age_array[d, , 1:nA_d] <- cases_d
  }
  
  # Calculate total cases by district-year (aggregate across ages)
  cases_total_array <- array(0, dim = c(n_districts_total, n_years))
  
  for (d in 1:n_districts_total) {
    for (t in 1:n_years) {
      cases_total_array[d, t] <- sum(cases_by_age_array[d, t, ], na.rm = TRUE)
    }
  }
  
  pop_array <- array(0, dim = c(n_districts_total, n_years, nA_max))
  
  for (d in 1:n_districts_total) {
    nA_d <- district_age_info %>% filter(district_id == d) %>% pull(nA)
    
    pop_d <- scenario_cases %>%
      filter(district_id == d) %>%
      left_join(
        age_group_idx_map %>% filter(district_id == d) %>% select(age_group, age_group_idx),
        by = "age_group"
      ) %>%
      arrange(year, age_group_idx) %>%
      select(year, age_group_idx, pop) %>%
      pivot_wider(
        id_cols = year,
        names_from = age_group_idx,
        values_from = pop,
        values_fill = 0
      ) %>%
      select(-year) %>%
      as.matrix()
    
    pop_array[d, , 1:nA_d] <- pop_d
  }
  
  age_bounds_by_group <- scenario_cases %>%
    distinct(age_group, grouping) %>%
    left_join(
      bind_rows(
        nine_age_groups %>% mutate(bounds_id = row_number()),
        four_age_groups %>% mutate(bounds_id = row_number()),
        one_age_groups %>% mutate(bounds_id = row_number())
      ) %>%
        group_by(age_group, grouping) %>%
        summarise(lower = min(age), upper = max(age), .groups = "drop"),
      by = c("age_group", "grouping")
    )
  
  ageLims_array <- array(0, dim = c(n_districts_total, 2, nA_max))
  
  for (d in 1:n_districts_total) {
    nA_d <- district_age_info %>% filter(district_id == d) %>% pull(nA)
    
    age_lims_d <- scenario_cases %>%
      filter(district_id == d) %>%
      distinct(age_group, grouping) %>%
      left_join(age_bounds_by_group, by = c("age_group", "grouping")) %>%
      left_join(
        age_group_idx_map %>% filter(district_id == d) %>% select(age_group, age_group_idx),
        by = "age_group"
      ) %>%
      arrange(age_group_idx) %>%
      select(lower, upper) %>%
      as.matrix()
    
    ageLims_array[d, 1, 1:nA_d] <- age_lims_d[, 1]
    ageLims_array[d, 2, 1:nA_d] <- age_lims_d[, 2]
  }
  
  age_stratified_array <- array(1, dim = c(n_districts_total, n_years))
  
  list(
    scenario = scenario_name,
    nA = district_age_info$nA,
    nA_max = nA_max,
    cases_by_age = cases_by_age_array,
    cases_total = cases_total_array,
    pop = pop_array,
    ageLims = ageLims_array,
    age_stratified = age_stratified_array,
    district_age_info = district_age_info
  )
}

stan_scenario_1 <- prepare_stan_data_by_scenario(observed_cases_scenario_1, "9_groups_all")
stan_scenario_2 <- prepare_stan_data_by_scenario(observed_cases_scenario_2, "4_groups_all")
stan_scenario_3 <- prepare_stan_data_by_scenario(observed_cases_scenario_3, "mixed_2prov_9groups")
stan_scenario_4 <- prepare_stan_data_by_scenario(observed_cases_scenario_4, "mixed_3prov_varied")

print("Scenario 1 - Stan input dimensions:")
print(paste("Scenario:", stan_scenario_1$scenario))
print(paste("nA_max:", stan_scenario_1$nA_max))
print(paste("cases_by_age shape:", paste(dim(stan_scenario_1$cases_by_age), collapse = " x ")))

#==============================================================================
# 15. PREPARE COMPLETE STAN DATA FOR ALL SCENARIOS
#==============================================================================

prepare_complete_stan_data <- function(scenario_data, scenario_name) {
  
  district_age_info <- scenario_data$district_age_info %>%
    arrange(district_id)
  
  nA_vector <- district_age_info$nA
  nA_max <- scenario_data$nA_max
  
  cases_total_vector <- scenario_data$cases_by_age %>%
    apply(c(1, 2), sum)
  cases_total_vector <- as.vector(cases_total_vector)
  
  pop_total_vector <- scenario_data$pop %>%
    apply(c(1, 2), sum)
  pop_total_vector <- as.vector(pop_total_vector)
  
  age_stratified_array <- array(1, dim = c(n_districts_total, n_years))
  for (d in 1:n_districts_total) {
    if (nA_vector[d] == 1) {
      age_stratified_array[d, ] <- 0
    }
  }
  
  stan_data <- list(
    nP = n_provinces,
    nD_total = n_districts_total,
    nD = rep(n_districts_per_prov, n_provinces),
    nA = nA_vector,
    nA_max = nA_max,
    nT_total = n_years,
    
    cases_by_age = scenario_data$cases_by_age,
    cases_total = scenario_data$cases_total,
    
    pop = scenario_data$pop,
    
    ageLims = scenario_data$ageLims,
    
    age_stratified = age_stratified_array,
    
    province_idx = district_structure$province_id,
    
    n_X_prov = n_covariates_prov,
    n_X_dist = n_covariates_dist,
    n_X_prov_dim = max(1, n_covariates_prov),
    n_X_dist_dim = max(1, n_covariates_dist),
    X_prov = X_prov_array,
    X_dist = X_dist_array,
    
    surv_cap_prov = surveillance_capacity_dist %>%
      distinct(province_id, surv_cap_prov) %>%
      arrange(province_id) %>%
      pull(surv_cap_prov),
    
    surv_cap_dist = surveillance_capacity_dist %>%
      arrange(district_id) %>%
      pull(surv_cap_dist),
    
    hist_length = hist_length,
    
    n_surveys = 0,
    survey_district = integer(1),      # dummy: length 1
    survey_year = integer(1),          # dummy: length 1
    nA_sero = integer(1),              # dummy: length 1
    nA_sero_max = 1,                   # dummy: set to 1
    
    sero_positive = matrix(0, nrow = 1, ncol = 1),   # [1, 1] matrix of zeros
    sero_n = matrix(0, nrow = 1, ncol = 1),          # [1, 1] matrix of zeros
    seroLims = array(0, dim = c(1, 2, 1)),           # [1, 2, 1] array of zeros
    
    first_year_data = 2016
  )
  
  return(stan_data)
}

stan_data_scenario_1 <- prepare_complete_stan_data(stan_scenario_1, "9_groups_all")
stan_data_scenario_2 <- prepare_complete_stan_data(stan_scenario_2, "4_groups_all")
stan_data_scenario_3 <- prepare_complete_stan_data(stan_scenario_3, "mixed_2prov_9groups")
stan_data_scenario_4 <- prepare_complete_stan_data(stan_scenario_4, "mixed_3prov_varied")

all_stan_data <- list(
  scenario_1 = stan_data_scenario_1,
  scenario_2 = stan_data_scenario_2,
  scenario_3 = stan_data_scenario_3,
  scenario_4 = stan_data_scenario_4
)

#==============================================================================
# 16. PREPARE COMPLETE STAN DATA FOR ALL SCENARIOS WITH NO COVARIATES
#==============================================================================

data_for_scenario_nocovariates <- prepare_stan_covariates(
  X_prov = NULL,
  X_dist = NULL,
  surv_cap_prov = NULL,
  surv_cap_dist = NULL,
  nT_total_max = n_years,
  nD_total = n_districts_total,
  nP = n_provinces
)

prepare_nocovariates_stan_data <- function(scenario_data, scenario_name) {
  
  district_age_info <- scenario_data$district_age_info %>%
    arrange(district_id)
  
  nA_vector <- district_age_info$nA
  nA_max <- scenario_data$nA_max
  
  cases_total_vector <- scenario_data$cases_by_age %>%
    apply(c(1, 2), sum)
  cases_total_vector <- as.vector(cases_total_vector)
  
  pop_total_vector <- scenario_data$pop %>%
    apply(c(1, 2), sum)
  pop_total_vector <- as.vector(pop_total_vector)
  
  age_stratified_array <- array(1, dim = c(n_districts_total, n_years))
  for (d in 1:n_districts_total) {
    if (nA_vector[d] == 1) {
      age_stratified_array[d, ] <- 0
    }
  }
  
  stan_data <- list(
    nP = n_provinces,
    nD_total = n_districts_total,
    nD = rep(n_districts_per_prov, n_provinces),
    nA = nA_vector,
    nA_max = nA_max,
    nT_total = n_years,
    
    cases_by_age = scenario_data$cases_by_age,
    cases_total = scenario_data$cases_total,
    
    pop = scenario_data$pop,
    
    ageLims = scenario_data$ageLims,
    
    age_stratified = age_stratified_array,
    
    province_idx = district_structure$province_id,
    
    n_X_prov = data_for_scenario_nocovariates$n_X_prov,
    n_X_dist = data_for_scenario_nocovariates$n_X_dist,
    n_X_prov_dim = data_for_scenario_nocovariates$n_X_prov_dim,
    n_X_dist_dim = data_for_scenario_nocovariates$n_X_dist_dim,
    X_prov = data_for_scenario_nocovariates$X_prov,
    X_dist = data_for_scenario_nocovariates$X_dist,
    
    surv_cap_prov = surveillance_capacity_dist %>%
      distinct(province_id, surv_cap_prov) %>%
      arrange(province_id) %>%
      pull(surv_cap_prov),
    
    surv_cap_dist = surveillance_capacity_dist %>%
      arrange(district_id) %>%
      pull(surv_cap_dist),
    
    hist_length = hist_length,
    
    n_surveys = 0,
    survey_district = integer(1),      # dummy: length 1
    survey_year = integer(1),          # dummy: length 1
    nA_sero = integer(1),              # dummy: length 1
    nA_sero_max = 1,                   # dummy: set to 1
    
    sero_positive = matrix(0, nrow = 1, ncol = 1),   # [1, 1] matrix of zeros
    sero_n = matrix(0, nrow = 1, ncol = 1),          # [1, 1] matrix of zeros
    seroLims = array(0, dim = c(1, 2, 1)),           # [1, 2, 1] array of zeros
    
    first_year_data = 2016
  )
  
  return(stan_data)
}

stan_data_scenario_1_nocovariates <- prepare_nocovariates_stan_data(stan_scenario_1, "9_groups_all")
stan_data_scenario_2_nocovariates <- prepare_nocovariates_stan_data(stan_scenario_2, "4_groups_all")
stan_data_scenario_3_nocovariates <- prepare_nocovariates_stan_data(stan_scenario_3, "mixed_2prov_9groups")
stan_data_scenario_4_nocovariates <- prepare_nocovariates_stan_data(stan_scenario_4, "mixed_3prov_varied")

all_stan_data_nocovariates <- list(
  scenario_1_nocovariates = stan_data_scenario_1_nocovariates,
  scenario_2_nocovariates = stan_data_scenario_2_nocovariates,
  scenario_3_nocovariates = stan_data_scenario_3_nocovariates,
  scenario_4_nocovariates = stan_data_scenario_4_nocovariates
)

#==============================================================================
# 16b. PREPARE COMPLETE STAN DATA FOR ALL SCENARIOS WITH SOME COVARIATES
#      (Partial covariate misspecification: one province + one district covariate
#       removed relative to the full model, to test robustness to omitted covariates)
#
# Province covariates kept : rainfall (index 1)
# Province covariates dropped: temperature_anomaly (index 2)
#
# District covariates kept : urbanisation (index 1), population_density (index 2)
# District covariates dropped: humidity (index 3)
#==============================================================================

# Subset covariate arrays to the retained covariates
X_prov_partial <- array(X_prov_array[1, , ], dim = c(1, n_years, n_provinces))
X_dist_partial <- X_dist_array[1:2, , ]
n_covariates_prov_partial <- 1
n_covariates_dist_partial <- 2

prepare_somecovariates_stan_data <- function(scenario_data, scenario_name) {

  district_age_info <- scenario_data$district_age_info %>%
    arrange(district_id)

  nA_vector <- district_age_info$nA
  nA_max <- scenario_data$nA_max

  age_stratified_array <- array(1, dim = c(n_districts_total, n_years))
  for (d in 1:n_districts_total) {
    if (nA_vector[d] == 1) {
      age_stratified_array[d, ] <- 0
    }
  }

  stan_data <- list(
    nP = n_provinces,
    nD_total = n_districts_total,
    nD = rep(n_districts_per_prov, n_provinces),
    nA = nA_vector,
    nA_max = nA_max,
    nT_total = n_years,

    cases_by_age = scenario_data$cases_by_age,
    cases_total = scenario_data$cases_total,

    pop = scenario_data$pop,

    ageLims = scenario_data$ageLims,

    age_stratified = age_stratified_array,

    province_idx = district_structure$province_id,

    # Partial covariate set: rainfall (prov) + urbanisation & pop density (dist)
    n_X_prov = n_covariates_prov_partial,
    n_X_dist = n_covariates_dist_partial,
    n_X_prov_dim = max(1, n_covariates_prov_partial),
    n_X_dist_dim = max(1, n_covariates_dist_partial),
    X_prov = X_prov_partial,
    X_dist = X_dist_partial,

    surv_cap_prov = surveillance_capacity_dist %>%
      distinct(province_id, surv_cap_prov) %>%
      arrange(province_id) %>%
      pull(surv_cap_prov),

    surv_cap_dist = surveillance_capacity_dist %>%
      arrange(district_id) %>%
      pull(surv_cap_dist),

    hist_length = hist_length,

    n_surveys = 0,
    survey_district = integer(1),
    survey_year = integer(1),
    nA_sero = integer(1),
    nA_sero_max = 1,

    sero_positive = matrix(0, nrow = 1, ncol = 1),
    sero_n = matrix(0, nrow = 1, ncol = 1),
    seroLims = array(0, dim = c(1, 2, 1)),

    first_year_data = 2016
  )

  return(stan_data)
}

stan_data_scenario_1_somecovariates <- prepare_somecovariates_stan_data(stan_scenario_1, "9_groups_all")
stan_data_scenario_2_somecovariates <- prepare_somecovariates_stan_data(stan_scenario_2, "4_groups_all")
stan_data_scenario_3_somecovariates <- prepare_somecovariates_stan_data(stan_scenario_3, "mixed_2prov_9groups")
stan_data_scenario_4_somecovariates <- prepare_somecovariates_stan_data(stan_scenario_4, "mixed_3prov_varied")

all_stan_data_somecovariates <- list(
  scenario_1_somecovariates = stan_data_scenario_1_somecovariates,
  scenario_2_somecovariates = stan_data_scenario_2_somecovariates,
  scenario_3_somecovariates = stan_data_scenario_3_somecovariates,
  scenario_4_somecovariates = stan_data_scenario_4_somecovariates
)

#==============================================================================
# 17. SAVE SYNTHETIC DATA AND STAN INPUTS
#==============================================================================

synthetic_data_complete <- list(
  observed_cases_by_age = observed_cases_by_age,
  population_data_granular = population_data_granular,

  district_structure = district_structure,
  years = years,

  all_scenarios = all_scenarios,
  observed_cases_scenario_1 = observed_cases_scenario_1,
  observed_cases_scenario_2 = observed_cases_scenario_2,
  observed_cases_scenario_3 = observed_cases_scenario_3,
  observed_cases_scenario_4 = observed_cases_scenario_4,

  stan_data_scenario_1 = stan_data_scenario_1,
  stan_data_scenario_2 = stan_data_scenario_2,
  stan_data_scenario_3 = stan_data_scenario_3,
  stan_data_scenario_4 = stan_data_scenario_4,

  stan_data_scenario_1_nocovariates = stan_data_scenario_1_nocovariates,
  stan_data_scenario_2_nocovariates = stan_data_scenario_2_nocovariates,
  stan_data_scenario_3_nocovariates = stan_data_scenario_3_nocovariates,
  stan_data_scenario_4_nocovariates = stan_data_scenario_4_nocovariates,

  stan_data_scenario_1_somecovariates = stan_data_scenario_1_somecovariates,
  stan_data_scenario_2_somecovariates = stan_data_scenario_2_somecovariates,
  stan_data_scenario_3_somecovariates = stan_data_scenario_3_somecovariates,
  stan_data_scenario_4_somecovariates = stan_data_scenario_4_somecovariates,

  true_params = list(
    baseline_foi_logit = baseline_foi_logit,
    district_foi = district_foi,
    historical_foi = historical_foi,
    reporting_params = reporting_params,
    gamma_params = gamma_params,
    alpha_X_prov = alpha_X_prov_true,
    alpha_X_dist = alpha_X_dist_true,
    phi_1 = phi_1_true,
    phi_2 = phi_2_true,
    sigma_eps = sigma_eps_true,
    beta_rho = beta_rho_true,
    alpha_surv_prov = alpha_surv_prov_true,
    alpha_surv_dist = alpha_surv_dist_true,
    sigma_epsilon_rho = sigma_epsilon_rho_true,
    gamma_prov = gamma_prov_true,
    sigma_gamma = sigma_gamma_true,
    lambda_max = lambda_max,
    phi_withage = phi_withage_true
  ),
  
  metadata = list(
    n_provinces = n_provinces,
    n_districts_total = n_districts_total,
    n_years = n_years,
    years = years,
    n_age_groups_max = 9,
    scenarios = c("9_groups_all", "4_groups_all", "mixed_2prov_9groups", "mixed_3prov_varied"),
    scenarios_nocovariates = c("9_groups_all\nno covariates", "4_groups_al\nno covariatesl", 
                               "mixed_2prov_9groups\nno covariates", "mixed_3prov_varied\nno covariates")
  )
)

saveRDS(synthetic_data_complete, file = "output/synthetic_dengue_data_all_scenarios.rds")
saveRDS(stan_data_scenario_1, file = "output/stan_data_scenario_1.rds")
saveRDS(stan_data_scenario_2, file = "output/stan_data_scenario_2.rds")
saveRDS(stan_data_scenario_3, file = "output/stan_data_scenario_3.rds")
saveRDS(stan_data_scenario_4, file = "output/stan_data_scenario_4.rds")
saveRDS(stan_data_scenario_1_nocovariates, file = "output/stan_data_scenario_1_nocovariates.rds")
saveRDS(stan_data_scenario_2_nocovariates, file = "output/stan_data_scenario_2_nocovariates.rds")
saveRDS(stan_data_scenario_3_nocovariates, file = "output/stan_data_scenario_3_nocovariates.rds")
saveRDS(stan_data_scenario_4_nocovariates, file = "output/stan_data_scenario_4_nocovariates.rds")
saveRDS(stan_data_scenario_1_somecovariates, file = "output/stan_data_scenario_1_somecovariates.rds")
saveRDS(stan_data_scenario_2_somecovariates, file = "output/stan_data_scenario_2_somecovariates.rds")
saveRDS(stan_data_scenario_3_somecovariates, file = "output/stan_data_scenario_3_somecovariates.rds")
saveRDS(stan_data_scenario_4_somecovariates, file = "output/stan_data_scenario_4_somecovariates.rds")

#==============================================================================
# 18. SUMMARY AND VERIFICATION
#==============================================================================

print("===== SYNTHETIC DATA GENERATION COMPLETE =====\n")

print("Scenario 1: All districts 9 age groups")
print(paste("  nA_max:", stan_data_scenario_1$nA_max))
print(paste("  All districts nA:", paste(unique(stan_data_scenario_1$nA), collapse = ", ")))
print(paste("  cases_by_age shape:", paste(dim(stan_data_scenario_1$cases_by_age), collapse = " x ")))

print("\nScenario 2: All districts 4 age groups")
print(paste("  nA_max:", stan_data_scenario_2$nA_max))
print(paste("  All districts nA:", paste(unique(stan_data_scenario_2$nA), collapse = ", ")))
print(paste("  cases_by_age shape:", paste(dim(stan_data_scenario_2$cases_by_age), collapse = " x ")))

print("\nScenario 3: Provinces 1-2 with 9 groups, 3-5 with 4 groups")
print(paste("  nA_max:", stan_data_scenario_3$nA_max))
print(paste("  nA by province:"))
for (p in 1:n_provinces) {
  dists_in_prov <- (p - 1) * n_districts_per_prov + 1:n_districts_per_prov
  nA_vals <- unique(stan_data_scenario_3$nA[dists_in_prov])
  print(paste("    Province", p, ":", paste(nA_vals, collapse = ", ")))
}
print(paste("  cases_by_age shape:", paste(dim(stan_data_scenario_3$cases_by_age), collapse = " x ")))

print("\nScenario 4: Province 1 with 9 groups, 2 with 4 groups, 3-5 with 1 group (aggregate)")
print(paste("  nA_max:", stan_data_scenario_4$nA_max))
print(paste("  nA by province:"))
for (p in 1:n_provinces) {
  dists_in_prov <- (p - 1) * n_districts_per_prov + 1:n_districts_per_prov
  nA_vals <- unique(stan_data_scenario_4$nA[dists_in_prov])
  print(paste("    Province", p, ":", paste(nA_vals, collapse = ", ")))
}
print(paste("  cases_by_age shape:", paste(dim(stan_data_scenario_4$cases_by_age), collapse = " x ")))

print("\n===== DATA INTEGRITY CHECKS =====")
for (scenario_name in names(all_stan_data)) {
  data <- all_stan_data[[scenario_name]]
  print(paste("\nScenario:", scenario_name))
  print(paste("  nD_total:", data$nD_total, "- OK" %if% data$nD_total == n_districts_total))
  print(paste("  nP:", data$nP, "- OK" %if% data$nP == n_provinces))
  print(paste("  nT_total:", data$nT_total, "- OK" %if% data$nT_total == n_years))
  print(paste("  cases_by_age: all >= 0 -", all(data$cases_by_age >= 0, na.rm = TRUE)))
  print(paste("  pop: all > 0 -", all(data$pop > 0, na.rm = TRUE)))
}

print("\nSanity checks:")
print(paste("FOI range (years):",
            sprintf("[%.4f, %.4f]",
                    min(district_foi$lam_t),
                    max(district_foi$lam_t)
            )
))
print(paste("Reporting rate range:",
            sprintf("[%.4f, %.4f]",
                    min(reporting_params$rho),
                    max(reporting_params$rho)
            )
))
print(paste("Cases range:",
            sprintf("[%.0f, %.0f]",
                    min(observed_cases_by_age$cases_obs),
                    max(observed_cases_by_age$cases_obs)
            )
))