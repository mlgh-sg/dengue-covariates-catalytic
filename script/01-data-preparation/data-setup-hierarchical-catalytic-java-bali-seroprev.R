#==============================================================================
# PREPARE REAL DENGUE DATA FOR STAN MODEL
# Hierarchical Catalytic Model with Covariates and Asymmetric Age Grouping
#==============================================================================
#
# PURPOSE:
# --------
# Prepares real dengue surveillance data from Java and Bali provinces
# for fitting hierarchical Bayesian catalytic models with covariates.
# Generates Stan-ready data structures supporting asymmetric age grouping
# and seroprevalence data integration.
#
# GEOGRAPHIC SCOPE:
# - 7 provinces: DKI Jakarta, Banten, West Java, Central Java, 
#                Yogyakarta, East Java, Bali
# - Multiple districts within each province
# - Time period: 2016-2024 (9 years)
#
# KEY FEATURES:
# - Asymmetric age grouping:
#   * Jakarta: 9 age groups
#   * Other provinces: 4 age groups
# - Covariate standardization (scaling to mean 0, SD 1)
# - Surveillance capacity integration
# - Seroprevalence data from serological surveys
# - Support for districts with and without age-stratified data
#
# INPUT DATA REQUIRED:
# - data/admin2_list.csv: District administrative mapping
# - data/dhf-routine-surveillance-04112025.xlsx: Case data by age
# - data/dengue-total-yearly-admin2.xlsx: Aggregate case data
# - data/pop_age_simplegrowth_2009_2024.rds: Population by age (5-year bands;
#   spread uniformly to single ages for pop_age, see expand_pop_single_age())
# - data/processed/urban_admin1.rds: Province-level urbanization
# - data/processed/urban_admin2.rds: District-level urbanization
# - data/processed/den_riskmap_admin1.rds: Province-level dengue risk
# - data/processed/den_riskmap_admin2.rds: District-level dengue risk
# - data/surveillance_admin1.rds: Province surveillance coverage
# - data/surveillance_admin2.rds: District surveillance coverage
# - data/seroprev_study_data_bali.xlsx: Seroprevalence survey data
#
# OUTPUT:
# -------
# - stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds
# - stan_data_hierarchical_nocovariates_all_java_bali_seroprevalence.rds
#
# AUTHOR: Bimandra Djaafara
# DATE: 17 January 2026
# VERSION: 2.0
#
#==============================================================================

#==============================================================================
# 0. LOAD LIBRARIES AND SOURCE FUNCTIONS
#==============================================================================

library(tidyverse)
library(readxl)
library(janitor)

source("script/00-functions.R")

#==============================================================================
# 1. LOAD AND PREPARE ADMINISTRATIVE DATA
#==============================================================================

# Load administrative boundaries
admin2_list <- read_csv("data/raw/admin2_list.csv") %>%
  clean_names() %>%
  mutate(region = ifelse(region == "SUMATERA", "SUMATRA", region))

admin1_list <- admin2_list %>%
  select(region, idadmin1, admin1) %>%
  unique()

# Define provinces for analysis
provinces_name <- c("DKI JAKARTA", "JAWA BARAT", "JAWA TENGAH",
                    "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI")

#==============================================================================
# 2. LOAD CASE DATA AND FILTER BY PROVINCE AND YEAR
#==============================================================================

# Load cases by age group
data_by_age <- read_excel("data/raw/dhf-routine-surveillance-04112025.xlsx") %>%
  left_join(admin2_list)

# Remove age 0 (maternal immunity)
data_by_age_remove_0 <- data_by_age %>%
  filter(age_min != 0)

# Filter to Java and Bali, exclude 2024
data_by_age_java_non_jakarta <- data_by_age_remove_0 %>%
  filter(admin1 %in% c("JAWA BARAT", "JAWA TENGAH",
                       "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI")) %>%
  filter(year < 2024) %>%
  select(region, idadmin1, idadmin2, admin1, admin2, everything()) %>%
  arrange(idadmin2, year)

data_by_age_jakarta <- data_by_age_remove_0 %>%
  filter(admin1 == "DKI JAKARTA") %>%
  select(region, idadmin1, idadmin2, admin1, admin2, everything()) %>%
  arrange(idadmin2, year)

#==============================================================================
# 3. DEFINE AGE GROUP STRUCTURE
#==============================================================================

# Jakarta: 9 age groups
age_group_jakarta_df <- tibble(
  age_min = c(1, 5, 10, 15, 20, 45, 55, 65, 75),
  age_max = c(4, 9, 14, 19, 44, 54, 64, 74, 100),
  age_group = 1:9
)

# Non-Jakarta provinces: 4 age groups
age_group_non_jakarta_df <- tibble(
  age_min = c(1, 5, 15, 45),
  age_max = c(4, 14, 44, 100),
  age_group = 1:4
)

# Assign age groups to case data
data_by_age_java_jakarta_age_group <- data_by_age_jakarta %>%
  left_join(age_group_jakarta_df)

data_by_age_java_non_jakarta_age_group <- data_by_age_java_non_jakarta %>%
  left_join(age_group_non_jakarta_df)

# Combine Jakarta and non-Jakarta data
data_by_age_java_age_group <- bind_rows(
  data_by_age_java_jakarta_age_group,
  data_by_age_java_non_jakarta_age_group
)

#==============================================================================
# 4. CREATE COMPLETE DISTRICT-YEAR-AGEGROUP GRID
#==============================================================================

# Get all unique district-year combinations
data_by_age_java_unique <- data_by_age_java_age_group %>%
  select(region, idadmin1, idadmin2, admin1, admin2, year) %>%
  unique()

# Create grid with all 9 age groups for every district-year
data_by_age_java_age_group_9 <- list()
for (i in seq_len(9)) {
  data_by_age_java_age_group_9[[i]] <- data_by_age_java_unique %>%
    mutate(age_group = i)
}
data_by_age_java_age_group_9 <- bind_rows(data_by_age_java_age_group_9)

# Join with actual case data and fill missing with 0
data_by_age_java_age_group_9 <- data_by_age_java_age_group_9 %>%
  left_join(data_by_age_java_age_group) %>%
  mutate(reported_cases = ifelse(is.na(reported_cases), 0, reported_cases)) %>%
  select(-age_min, -age_max)

#==============================================================================
# 5. EXPAND TO ALL DISTRICTS IN STUDY AREA
#==============================================================================

# Get all districts in Java and Bali
idadmin2_java <- admin2_list %>%
  filter(admin1 %in% provinces_name) %>%
  pull(idadmin2) %>%
  unique()

# Create complete grid: all districts × all years × all age groups
admin2_java <- tibble(expand.grid(idadmin2 = idadmin2_java, year = 2016:2024)) %>%
  left_join(admin2_list) %>%
  select(region, idadmin1, idadmin2, admin1, admin2, year)

admin2_java_age_group_9 <- list()
for (i in seq_len(9)) {
  admin2_java_age_group_9[[i]] <- admin2_java %>%
    mutate(age_group = i)
}
admin2_java_age_group_9 <- bind_rows(admin2_java_age_group_9)

# Join with case data, fill missing with 0
data_by_age_java_age_group_9_all <- admin2_java_age_group_9 %>%
  left_join(data_by_age_java_age_group_9) %>%
  mutate(reported_cases = ifelse(is.na(reported_cases), 0, reported_cases)) %>%
  arrange(idadmin2, year, age_group)

cases_by_age_vector <- data_by_age_java_age_group_9_all$reported_cases

#==============================================================================
# 6. LOAD AGGREGATE CASE DATA
#==============================================================================

data_total <- read_excel("data/raw/dengue-total-yearly-admin2.xlsx") %>%
  filter(admin1 %in% provinces_name) %>%
  arrange(idadmin2, year)

cases_total_vector <- data_total$cases

#==============================================================================
# 7. LOAD AND PREPARE POPULATION DATA
#==============================================================================

# Load population by age
pop_data_by_age <- readRDS("data/raw/pop_age_simplegrowth_2009_2024.rds") %>%
  bind_rows() %>%
  left_join(admin2_list) %>%
  filter(admin1 %in% provinces_name) %>%
  filter(year %in% 2016:2024)

# Define age group mapping for population data (which may have different grouping)
pop_age_group_jakarta <- tibble(
  age_group = unique(pop_data_by_age$age_group),
  age_min = c(1, 5, 10, 15, 20, 20, 20, 20, 20, 45, 45, 55, 55, 65, 65, 75),
  age_max = c(4, 9, 14, 19, 44, 44, 44, 44, 44, 54, 54, 64, 64, 74, 74, 100)
)

pop_age_group_non_jakarta <- tibble(
  age_group = unique(pop_data_by_age$age_group),
  age_min = c(1, 5, 5, 15, 15, 15, 15, 15, 15, 45, 45, 45, 45, 45, 45, 45),
  age_max = c(4, 14, 14, 44, 44, 44, 44, 44, 44, 100, 100, 100, 100, 100, 100, 100)
)

# Process Jakarta population
pop_data_by_age_jakarta <- pop_data_by_age %>%
  filter(admin1 == "DKI JAKARTA") %>%
  left_join(pop_age_group_jakarta) %>%
  mutate(pop = ifelse(age_group == "0-4", round(pop * 0.8, 0), pop)) %>%
  select(region, idadmin1, idadmin2, admin1, admin2, year, age_min, age_max, pop) %>%
  group_by(region, idadmin1, idadmin2, admin1, admin2, year, age_min, age_max) %>%
  summarise(pop = sum(pop), .groups = "drop") %>%
  left_join(age_group_jakarta_df)

# Process non-Jakarta population
pop_data_by_age_non_jakarta <- pop_data_by_age %>%
  filter(admin1 %in% c("JAWA BARAT", "JAWA TENGAH",
                       "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI")) %>%
  left_join(pop_age_group_non_jakarta) %>%
  mutate(pop = ifelse(age_group == "0-4", round(pop * 0.8, 0), pop)) %>%
  select(region, idadmin1, idadmin2, admin1, admin2, year, age_min, age_max, pop) %>%
  group_by(region, idadmin1, idadmin2, admin1, admin2, year, age_min, age_max) %>%
  summarise(pop = sum(pop), .groups = "drop") %>%
  left_join(age_group_non_jakarta_df)

# Combine population data
pop_data_by_age_java <- bind_rows(pop_data_by_age_jakarta, pop_data_by_age_non_jakarta)

pop_data_by_age_java_unique <- pop_data_by_age_java %>%
  select(region, idadmin1, idadmin2, admin1, admin2, year) %>%
  unique()

# Create grid with all 9 age groups
pop_data_by_age_java_age_group_9 <- list()
for (i in seq_len(9)) {
  pop_data_by_age_java_age_group_9[[i]] <- pop_data_by_age_java_unique %>%
    mutate(age_group = i)
}
pop_data_by_age_java_age_group_9 <- bind_rows(pop_data_by_age_java_age_group_9)

# Join with population data, fill missing with 0
pop_data_by_age_java_age_group_9 <- pop_data_by_age_java_age_group_9 %>%
  left_join(pop_data_by_age_java) %>%
  mutate(pop = ifelse(is.na(pop), 0, pop)) %>%
  select(-age_min, -age_max) %>%
  arrange(idadmin2, year, age_group)

pop_by_age_vector <- pop_data_by_age_java_age_group_9$pop

# Population by single-year age (0-99) for population-weighted expected cases:
# each census band (0-4, ..., 75+) is spread uniformly over its ages. Ages 1-4
# then sum to 0.8 x the 0-4 band, as in pop_by_age above.
pop_single_age <- pop_data_by_age %>%
  mutate(age_group = as.character(age_group),
         age_min   = as.numeric(str_extract(age_group, "^\\d+")),
         age_max   = as.numeric(str_extract(age_group, "(?<=-)\\d+"))) %>%   # NA for "75+"
  select(district = idadmin2, year, age_min, age_max, pop) %>%
  expand_pop_single_age(max_age = 99)

#==============================================================================
# 8. EXTRACT AGE LIMITS FOR ASYMMETRIC AGE GROUPING
#==============================================================================

# Age limits for Jakarta (9 groups)
ageLims_java_jakarta <- pop_data_by_age_java_age_group_9 %>%
  filter(admin1 == "DKI JAKARTA") %>%
  select(-pop, -year) %>%
  unique() %>%
  left_join(age_group_jakarta_df)

# Age limits for non-Jakarta (4 groups, padded to 9 with zeros)
ageLims_java_non_jakarta <- pop_data_by_age_java_age_group_9 %>%
  filter(admin1 %in% c("JAWA BARAT", "JAWA TENGAH",
                       "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI")) %>%
  select(-pop, -year) %>%
  unique() %>%
  left_join(age_group_non_jakarta_df) %>%
  mutate(
    age_min = ifelse(is.na(age_min), 0, age_min),
    age_max = ifelse(is.na(age_max), 0, age_max)
  )

ageLims_java <- bind_rows(ageLims_java_jakarta, ageLims_java_non_jakarta) %>%
  arrange(idadmin2, age_group) %>%
  mutate(age_max = ifelse(age_max == 100, 99, age_max))

ageLims_min_vector <- ageLims_java$age_min
ageLims_max_vector <- ageLims_java$age_max

#==============================================================================
# 9. IDENTIFY AGE-STRATIFIED VS AGGREGATE DISTRICTS
#==============================================================================

# Districts with age-stratified data
age_stratified_java <- data_by_age_java_age_group_9 %>%
  select(region, idadmin1, idadmin2, admin1, admin2, year) %>%
  unique() %>%
  mutate(age_stratified = 1)

# All districts (including those without age-stratified data)
age_stratified_java_all <- admin2_java %>%
  left_join(age_stratified_java) %>%
  mutate(age_stratified = ifelse(is.na(age_stratified), 0, age_stratified)) %>%
  arrange(idadmin2, year)

age_stratified_vector <- age_stratified_java_all$age_stratified

#==============================================================================
# 10. SET UP DIMENSIONS AND INDICES
#==============================================================================

# Time and province setup
years <- 2016:2024
nT_total <- length(years)

# Province indices
province_idx_df <- tibble(
  admin1 = provinces_name,
  province_idx = 1:7
)

province_idx <- admin2_list %>%
  filter(admin1 %in% provinces_name) %>%
  arrange(idadmin2) %>%
  left_join(province_idx_df) %>%
  pull(province_idx)

# Districts per province
nP <- length(provinces_name)
nD <- admin2_list %>%
  filter(admin1 %in% provinces_name) %>%
  group_by(idadmin1) %>%
  summarise(nD = n(), .groups = "drop") %>%
  pull(nD)

# Age groups per district (9 for Jakarta, 4 for others)
nA <- rep(c(9, 4, 4, 4, 4, 4, 4), nD)
nA_max <- max(nA)
nD_total <- sum(nD)

# Historical FOI length
hist_length <- 80

#==============================================================================
# 11. CONVERT VECTORS TO 3D ARRAYS FOR STAN
#==============================================================================

# Cases by age array [nD_total, nT_total, nA_max]
cases_by_age <- array(NA, dim = c(nD_total, nT_total, nA_max))
x <- 1
for (i in seq_len(nD_total)) {
  for (j in seq_len(nT_total)) {
    for (k in seq_len(nA_max)) {
      cases_by_age[i, j, k] <- cases_by_age_vector[x]
      x <- x + 1
    }
  }
}

# Cases total array [nD_total, nT_total]
cases_total <- array(NA, dim = c(nD_total, nT_total))
x <- 1
for (i in seq_len(nD_total)) {
  for (j in seq_len(nT_total)) {
    cases_total[i, j] <- cases_total_vector[x]
    x <- x + 1
  }
}

# Population by age array [nD_total, nT_total, nA_max]
pop_by_age <- array(NA, dim = c(nD_total, nT_total, nA_max))
x <- 1
for (i in seq_len(nD_total)) {
  for (j in seq_len(nT_total)) {
    for (k in seq_len(nA_max)) {
      pop_by_age[i, j, k] <- pop_by_age_vector[x]
      x <- x + 1
    }
  }
}

# Population by single-year age array [nD_total, nT_total, 100] (entry a + 1 = age a);
# districts and years in the same order as pop_by_age (arranged by idadmin2, year)
pop_age_array <- build_pop_age_array(
  pop_single_age,
  districts = unique(pop_data_by_age_java_age_group_9$idadmin2),
  years     = sort(unique(pop_data_by_age_java_age_group_9$year))
)

# Age limits array [nD_total, 2, nA_max]
ageLims <- array(NA, dim = c(nD_total, 2, nA_max))
x <- 1
for (i in seq_len(nD_total)) {
  for (k in seq_len(nA_max)) {
    ageLims[i, 1, k] <- ageLims_min_vector[x]
    ageLims[i, 2, k] <- ageLims_max_vector[x]
    x <- x + 1
  }
}

# Age stratified indicator [nD_total, nT_total]
age_stratified <- array(NA, dim = c(nD_total, nT_total))
x <- 1
for (i in seq_len(nD_total)) {
  for (j in seq_len(nT_total)) {
    age_stratified[i, j] <- age_stratified_vector[x]
    x <- x + 1
  }
}

#==============================================================================
# 12. LOAD AND PREPARE PROVINCE-LEVEL COVARIATES
#==============================================================================

# Covariate 1: ONI
oni_admin1 <- readRDS("data/processed/oni.rds") %>%
  filter(admin1 %in% provinces_name)

# Scale to mean 0, SD 1
oni_admin1_mean <- mean(oni_admin1$oni, na.rm = TRUE)
oni_admin1_sd <- sd(oni_admin1$oni, na.rm = TRUE)

oni_admin1 <- oni_admin1 %>%
  mutate(
    oni_scaled = (oni - oni_admin1_mean) / oni_admin1_sd
  )

# Create time-varying covariate (constant across years)
oni_admin1_list <- list()
for (i in 1:nP) {
  oni_admin1_list[[i]] <- tibble(
    admin1 = provinces_name[i],
    year = years,
    oni = oni_admin1 %>%
      filter(admin1 == provinces_name[i]) %>%
      pull(oni_scaled)
  )
}
X1_prov <- bind_rows(oni_admin1_list) %>%
  left_join(admin1_list) %>%
  mutate(X = 1) %>%
  select(X, year, idadmin1, admin1, value = oni) %>%
  arrange(X, year, idadmin1)

# Create 3D array for province-level covariates
n_X_prov_dim <- 1
X_prov_array <- array(0, dim = c(n_X_prov_dim, nT_total, nP))

X_prov <- bind_rows(X1_prov) %>%
  arrange(X, year, idadmin1)
X_prov_vector <- X_prov$value

x <- 1
for (i in seq_len(n_X_prov_dim)) {
  for (j in seq_len(nT_total)) {
    for (k in seq_len(nP)) {
      X_prov_array[i, j, k] <- X_prov_vector[x]
      x <- x + 1
    }
  }
}

print("Province-level covariates scaled (mean 0, SD 1)")
print(paste("  ONI: mean =", round(oni_admin1_mean, 4), "SD =", round(oni_admin1_sd, 4)))

#==============================================================================
# 13. LOAD AND PREPARE DISTRICT-LEVEL COVARIATES
#==============================================================================

# Covariate 1A: Urbanization (district-level) - area weighted
urban_admin2 <- readRDS("data/processed/urban_admin2.rds") %>%
  arrange(idadmin2) %>%
  filter(admin1 %in% provinces_name) %>%
  mutate(
    urban_pop_pct_binary = urban_pop_pct_binary / 100,
    urban_area_pct_binary = urban_area_pct_binary / 100
  )

# hardcoding kepulauan seribu, source: https://www.frontiersin.org/journals/environmental-science/articles/10.3389/fenvs.2023.1280268/full
urban_admin2$urban_pop_pct_binary[1] <- 0.6295
urban_admin2$urban_area_pct_binary[1] <- 0.4681

# Scale to mean 0, SD 1
urban_area_admin2_mean <- mean(urban_admin2$urban_area_pct_binary, na.rm = TRUE)
urban_area_admin2_sd <- sd(urban_admin2$urban_area_pct_binary, na.rm = TRUE)
urban_pop_admin2_mean <- mean(urban_admin2$urban_pop_pct_binary, na.rm = TRUE)
urban_pop_admin2_sd <- sd(urban_admin2$urban_pop_pct_binary, na.rm = TRUE)

urban_admin2 <- urban_admin2 %>%
  mutate(
    urban_area_pct_binary_scaled = (urban_area_pct_binary - urban_area_admin2_mean) / urban_area_admin2_sd,
    urban_pop_pct_binary_scaled = (urban_pop_pct_binary - urban_pop_admin2_mean) / urban_pop_admin2_sd
  )

# Create time-varying covariate (constant across years)
urban_area_admin2_list <- list()
for (i in 1:nP) {
  urban_area_admin2_list[[i]] <- list()
  admin2_prov <- admin2_list %>% filter(admin1 == provinces_name[i]) %>% pull(admin2)
  for (j in 1:nD[i]) {
    urban_area_admin2_list[[i]][[j]] <- tibble(
      admin1 = provinces_name[i],
      admin2 = admin2_prov[j],
      year = years,
      urban_area_pct_binary = urban_admin2 %>%
        filter(admin2 == admin2_prov[j]) %>%
        pull(urban_area_pct_binary_scaled) %>%
        first()
    )
  }
}
X1A_dist <- bind_rows(urban_area_admin2_list) %>%
  left_join(admin2_list) %>%
  mutate(X = 1) %>%
  select(X, year, idadmin1, idadmin2, admin1, admin2, value = urban_area_pct_binary) %>%
  arrange(X, year, idadmin2)

# Covariate 1B: Urbanization (district-level) - population weighted
# Create time-varying covariate (constant across years)
urban_pop_admin2_list <- list()
for (i in 1:nP) {
  urban_pop_admin2_list[[i]] <- list()
  admin2_prov <- admin2_list %>% filter(admin1 == provinces_name[i]) %>% pull(admin2)
  for (j in 1:nD[i]) {
    urban_pop_admin2_list[[i]][[j]] <- tibble(
      admin1 = provinces_name[i],
      admin2 = admin2_prov[j],
      year = years,
      urban_pop_pct_binary = urban_admin2 %>%
        filter(admin2 == admin2_prov[j]) %>%
        pull(urban_pop_pct_binary_scaled) %>%
        first()
    )
  }
}
X1B_dist <- bind_rows(urban_pop_admin2_list) %>%
  left_join(admin2_list) %>%
  mutate(X = 1) %>%
  select(X, year, idadmin1, idadmin2, admin1, admin2, value = urban_pop_pct_binary) %>%
  arrange(X, year, idadmin2)

# Covariate 2: Elevation (district-level)
elev_admin2 <- readRDS("data/processed/elev_admin2.rds") %>%
  arrange(idadmin2) %>%
  filter(admin1 %in% provinces_name)

# hardcoding kepulauan seribu
elev_admin2$weighted_mean[1] <- 2

# Scale to mean 0, SD 1
elev_admin2_mean <- mean(elev_admin2$weighted_mean, na.rm = TRUE)
elev_admin2_sd <- sd(elev_admin2$weighted_mean, na.rm = TRUE)

elev_admin2 <- elev_admin2 %>%
  mutate(
    elev_scaled = (weighted_mean - elev_admin2_mean) / elev_admin2_sd
  )

# Create time-varying covariate (constant across years)
elev_admin2_list <- list()
for (i in 1:nP) {
  elev_admin2_list[[i]] <- list()
  admin2_prov <- admin2_list %>% filter(admin1 == provinces_name[i]) %>% pull(admin2)
  for (j in 1:nD[i]) {
    elev_admin2_list[[i]][[j]] <- tibble(
      admin1 = provinces_name[i],
      admin2 = admin2_prov[j],
      year = years,
      elev = elev_admin2 %>%
        filter(admin2 == admin2_prov[j]) %>%
        pull(elev_scaled) %>%
        first()
    )
  }
}
X2_dist <- bind_rows(elev_admin2_list) %>%
  left_join(admin2_list) %>%
  mutate(X = 2) %>%
  select(X, year, idadmin1, idadmin2, admin1, admin2, value = elev) %>%
  arrange(X, year, idadmin2)

# Covariate 3: Precipitation (district-level)
prec_admin2 <- readRDS("data/processed/prec_yearly_admin2_lag3.rds") %>%
  dplyr::select(idadmin1,idadmin2,admin1,admin2,year=lagged_year,precipitation_mm_pop_weighted) %>% 
  arrange(idadmin2) %>%
  filter(admin1 %in% provinces_name & year %in% years)

# hardcoding kepulauan seribu, same as north jakarta
prec_admin2$precipitation_mm_pop_weighted[prec_admin2$admin2 == "KEPULAUAN SERIBU"] <- 
  prec_admin2$precipitation_mm_pop_weighted[prec_admin2$admin2 == "KOTA JAKARTA UTARA"]

# Scale to mean 0, SD 1
prec_admin2_mean <- mean(prec_admin2$precipitation_mm_pop_weighted, na.rm = TRUE)
prec_admin2_sd <- sd(prec_admin2$precipitation_mm_pop_weighted, na.rm = TRUE)

prec_admin2 <- prec_admin2 %>%
  mutate(
    precipitation_mm_pop_weighted_scaled = (precipitation_mm_pop_weighted - prec_admin2_mean) / prec_admin2_sd
  )

# Create time-varying covariate (annual precipitation, varies by year)
prec_admin2_list <- list()
for (i in 1:nP) {
  prec_admin2_list[[i]] <- list()
  admin2_prov <- admin2_list %>% filter(admin1 == provinces_name[i]) %>% pull(admin2)
  for (j in 1:nD[i]) {
    prec_admin2_list[[i]][[j]] <- tibble(
      admin1 = provinces_name[i],
      admin2 = admin2_prov[j],
      year = years,
      precipitation_mm_pop_weighted = prec_admin2 %>%
        filter(admin2 == admin2_prov[j]) %>%
        arrange(year) %>%
        pull(precipitation_mm_pop_weighted_scaled)
    )
  }
}
X3_dist <- bind_rows(prec_admin2_list) %>%
  left_join(admin2_list) %>%
  mutate(X = 3) %>%
  select(X, year, idadmin1, idadmin2, admin1, admin2, value = precipitation_mm_pop_weighted) %>%
  arrange(X, year, idadmin2)

# Create 3D array for district-level covariates
n_X_dist_dim <- 3
X_dist_A_array <- array(0, dim = c(n_X_dist_dim, nT_total, nD_total))
X_dist_B_array <- array(0, dim = c(n_X_dist_dim, nT_total, nD_total))

X_dist_A <- bind_rows(X1A_dist, X2_dist, X3_dist) %>%
  arrange(X, year, idadmin1)
X_dist_A_vector <- X_dist_A$value

X_dist_B <- bind_rows(X1B_dist, X2_dist, X3_dist) %>%
  arrange(X, year, idadmin1)
X_dist_B_vector <- X_dist_B$value

x <- 1
for (i in seq_len(n_X_dist_dim)) {
  for (j in seq_len(nT_total)) {
    for (k in seq_len(nD_total)) {
      X_dist_A_array[i, j, k] <- X_dist_A_vector[x]
      X_dist_B_array[i, j, k] <- X_dist_B_vector[x]
      x <- x + 1
    }
  }
}

print("District-level covariates scaled (mean 0, SD 1)")
print(paste("  Urban area: mean =", round(urban_area_admin2_mean, 4), "SD =", round(urban_area_admin2_sd, 4)))
print(paste("  Urban pop: mean =", round(urban_pop_admin2_mean, 4), "SD =", round(urban_pop_admin2_sd, 4)))
print(paste("  Elevation: mean =", round(elev_admin2_mean, 4), "SD =", round(elev_admin2_sd, 4)))
print(paste("  Precipitation: mean =", round(prec_admin2_mean, 4), "SD =", round(prec_admin2_sd, 4)))

#==============================================================================
# 14. LOAD AND PREPARE SURVEILLANCE CAPACITY COVARIATES
#==============================================================================

# Province-level surveillance capacity
surveillance_admin1 <- readRDS("data/raw/surveillance_admin1.rds") %>%
  filter(admin1 %in% provinces_name) %>%
  arrange(idadmin1) %>%
  mutate(
    surveillance_area_pct = surveillance_area_pct / 100
  )

# District-level surveillance capacity
surveillance_admin2 <- readRDS("data/raw/surveillance_admin2.rds") %>%
  filter(admin1 %in% provinces_name) %>%
  arrange(idadmin2) %>%
  mutate(
    surveillance_area_pct = surveillance_area_pct / 100
  )

# Fix missing value
surveillance_admin2$surveillance_area_pct[1] <- 0.90

# Scale to mean 0, SD 1
surveillance_admin1_mean <- mean(surveillance_admin1$surveillance_area_pct, na.rm = TRUE)
surveillance_admin1_sd <- sd(surveillance_admin1$surveillance_area_pct, na.rm = TRUE)

surveillance_admin1 <- surveillance_admin1 %>%
  mutate(
    surveillance_area_pct_scaled = (surveillance_area_pct - surveillance_admin1_mean) / surveillance_admin1_sd
  )

surveillance_admin2_mean <- mean(surveillance_admin2$surveillance_area_pct, na.rm = TRUE)
surveillance_admin2_sd <- sd(surveillance_admin2$surveillance_area_pct, na.rm = TRUE)

surveillance_admin2 <- surveillance_admin2 %>%
  mutate(
    surveillance_area_pct_scaled = (surveillance_area_pct - surveillance_admin2_mean) / surveillance_admin2_sd
  )

# Extract vectors
surv_cap_prov_dat <- surveillance_admin1 %>%
  arrange(idadmin1) %>%
  pull(surveillance_area_pct_scaled)

surv_cap_dist_dat <- surveillance_admin2 %>%
  arrange(idadmin2) %>%
  pull(surveillance_area_pct_scaled)

print("Surveillance capacity scaled (mean 0, SD 1)")
print(paste("  Province: mean =", round(surveillance_admin1_mean, 4), "SD =", round(surveillance_admin1_sd, 4)))
print(paste("  District: mean =", round(surveillance_admin2_mean, 4), "SD =", round(surveillance_admin2_sd, 4)))

#==============================================================================
# 15. LOAD AND PREPARE SEROPREVALENCE DATA
#==============================================================================

# Create district index mapping
admin2_names_prov_list <- list()
for (p in 1:length(provinces_name)) {
  admin2_names_prov_list[[p]] <- admin2_list %>%
    filter(admin1 == provinces_name[p]) %>%
    pull(admin2)
}
admin2_names_prov_combined_df <- tibble(
  district_idx = seq_len(length(unlist(admin2_names_prov_list))),
  admin2 = unlist(admin2_names_prov_list)
)

# Load seroprevalence data
seroprev_study_data <- read_xlsx("data/raw/seroprev_study_data_bali.xlsx") %>%
  filter(year <= 2014) %>%
  left_join(admin2_names_prov_combined_df) %>%
  arrange(year, district_idx) %>%
  mutate(study_id1 = paste0(year, "_", district_idx))

# Create study ID index
study_id1_unique <- unique(seroprev_study_data$study_id1)
study_id1_df <- tibble(
  study_id1 = study_id1_unique,
  study_id = seq_len(length(study_id1_unique))
)

seroprev_study_data_with_id <- seroprev_study_data %>%
  left_join(study_id1_df) %>%
  select(study_id, year, district_idx, age_lo, age_up, tests, pos)

# Prepare seroprevalence data for Stan
sero_stan_data <- prepare_seroprevalence_data(seroprev_study_data_with_id)

# Survey timing: the Stan model treats survey_year Y as a survey
# at the START of year Y (exposure up to the end of Y-1). The 2014 national survey was
# conducted October–November 2014, so it is entered as survey_year 2015 (exposure up to
# the end of 2014). The survey keeps its 2014 label everywhere else.
sero_stan_data$survey_year <- as.integer(sero_stan_data$survey_year + 1L)

#==============================================================================
# 16. CREATE STAN DATA WITH COVARIATES
#==============================================================================

#### A: covariates with urban area
n_X_prov <- 1
n_X_dist <- 3

stan_data_covariates_A <- list(
  # Dimensions
  nP = nP,
  nD_total = nD_total,
  nD = nD,
  nA = nA,
  nA_max = nA_max,
  nT_total = nT_total,
  
  # Geographic indexing
  province_idx = province_idx,
  
  # Case and population data
  cases_by_age = cases_by_age,
  cases_total = cases_total,
  pop = pop_by_age,
  pop_age = pop_age_array,      # population by single-year age, ages 0-99
  
  # Age structure
  ageLims = ageLims,
  age_stratified = age_stratified,
  
  # Historical FOI length
  hist_length = hist_length,
  
  # Covariates (province-level)
  n_X_prov = n_X_prov,
  n_X_dist = n_X_dist,
  n_X_prov_dim = n_X_prov_dim,
  n_X_dist_dim = n_X_dist_dim,
  X_prov = X_prov_array,
  X_dist = X_dist_A_array,
  
  # Surveillance capacity
  surv_cap_prov = surv_cap_prov_dat,
  surv_cap_dist = surv_cap_dist_dat,
  
  # Seroprevalence data
  n_surveys = sero_stan_data$n_surveys,
  survey_district = sero_stan_data$survey_district,
  survey_year = sero_stan_data$survey_year,
  nA_sero = sero_stan_data$nA_sero,
  nA_sero_max = sero_stan_data$nA_sero_max,
  sero_positive = sero_stan_data$sero_positive,
  sero_n = sero_stan_data$sero_n,
  seroLims = sero_stan_data$seroLims,
  
  # Reference year
  first_year_data = 2016
)

saveRDS(stan_data_covariates_A, "data/stan/real/stan_data_hierarchical_covariates_A_all_java_bali_seroprevalence.rds")

print("Stan data with covariates saved successfully")
print(paste("  File: data/stan/real/stan_data_hierarchical_covariates_A_all_java_bali_seroprevalence.rds"))
print(paste("  Provinces:", nP, "| Districts:", nD_total, "| Years:", nT_total))

#### B: covariates with urban pop
n_X_prov <- 1
n_X_dist <- 3

stan_data_covariates_B <- list(
  # Dimensions
  nP = nP,
  nD_total = nD_total,
  nD = nD,
  nA = nA,
  nA_max = nA_max,
  nT_total = nT_total,
  
  # Geographic indexing
  province_idx = province_idx,
  
  # Case and population data
  cases_by_age = cases_by_age,
  cases_total = cases_total,
  pop = pop_by_age,
  pop_age = pop_age_array,      # population by single-year age, ages 0-99
  
  # Age structure
  ageLims = ageLims,
  age_stratified = age_stratified,
  
  # Historical FOI length
  hist_length = hist_length,
  
  # Covariates (province-level)
  n_X_prov = n_X_prov,
  n_X_dist = n_X_dist,
  n_X_prov_dim = n_X_prov_dim,
  n_X_dist_dim = n_X_dist_dim,
  X_prov = X_prov_array,
  X_dist = X_dist_B_array,
  
  # Surveillance capacity
  surv_cap_prov = surv_cap_prov_dat,
  surv_cap_dist = surv_cap_dist_dat,
  
  # Seroprevalence data
  n_surveys = sero_stan_data$n_surveys,
  survey_district = sero_stan_data$survey_district,
  survey_year = sero_stan_data$survey_year,
  nA_sero = sero_stan_data$nA_sero,
  nA_sero_max = sero_stan_data$nA_sero_max,
  sero_positive = sero_stan_data$sero_positive,
  sero_n = sero_stan_data$sero_n,
  seroLims = sero_stan_data$seroLims,
  
  # Reference year
  first_year_data = 2016
)

saveRDS(stan_data_covariates_B, "data/stan/real/stan_data_hierarchical_covariates_B_all_java_bali_seroprevalence.rds")

print("Stan data with covariates saved successfully")
print(paste("  File: data/stan/real/stan_data_hierarchical_covariates_B_all_java_bali_seroprevalence.rds"))
print(paste("  Provinces:", nP, "| Districts:", nD_total, "| Years:", nT_total))

#==============================================================================
# 17. CREATE STAN DATA WITHOUT COVARIATES (BASELINE MODEL)
#==============================================================================

data_for_nocovariates <- prepare_stan_covariates(
  X_prov = NULL,
  X_dist = NULL,
  surv_cap_prov = NULL,
  surv_cap_dist = NULL,
  nT_total_max = nT_total,
  nD_total = nD_total,
  nP = nP
)

stan_data_nocovariates <- list(
  # Dimensions
  nP = nP,
  nD_total = nD_total,
  nD = nD,
  nA = nA,
  nA_max = nA_max,
  nT_total = nT_total,
  
  # Geographic indexing
  province_idx = province_idx,
  
  # Case and population data
  cases_by_age = cases_by_age,
  cases_total = cases_total,
  pop = pop_by_age,
  pop_age = pop_age_array,      # population by single-year age, ages 0-99
  
  # Age structure
  ageLims = ageLims,
  age_stratified = age_stratified,
  
  # Historical FOI length
  hist_length = hist_length,
  
  # Covariates (none)
  n_X_prov = data_for_nocovariates$n_X_prov,
  n_X_dist = data_for_nocovariates$n_X_dist,
  n_X_prov_dim = data_for_nocovariates$n_X_prov_dim,
  n_X_dist_dim = data_for_nocovariates$n_X_dist_dim,
  X_prov = data_for_nocovariates$X_prov,
  X_dist = data_for_nocovariates$X_dist,
  
  # Surveillance capacity (none)
  surv_cap_prov = data_for_nocovariates$surv_cap_prov,
  surv_cap_dist = data_for_nocovariates$surv_cap_dist,
  
  # Seroprevalence data
  n_surveys = sero_stan_data$n_surveys,
  survey_district = sero_stan_data$survey_district,
  survey_year = sero_stan_data$survey_year,
  nA_sero = sero_stan_data$nA_sero,
  nA_sero_max = sero_stan_data$nA_sero_max,
  sero_positive = sero_stan_data$sero_positive,
  sero_n = sero_stan_data$sero_n,
  seroLims = sero_stan_data$seroLims,
  
  # Reference year
  first_year_data = 2016
)

saveRDS(stan_data_nocovariates, "data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_seroprevalence.rds")

print("Stan data without covariates saved successfully")
print(paste("  File: data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_seroprevalence.rds"))

#==============================================================================
# 18. CREATE STAN DATA WITH COVARIATES BUT WITHOUT SEROPREVALENCE
#==============================================================================

#### A: covariates with urban area
n_X_prov <- 1
n_X_dist <- 3

stan_data_covariates_A_noseroprevalence <- list(
  # Dimensions
  nP = nP,
  nD_total = nD_total,
  nD = nD,
  nA = nA,
  nA_max = nA_max,
  nT_total = nT_total,
  
  # Geographic indexing
  province_idx = province_idx,
  
  # Case and population data
  cases_by_age = cases_by_age,
  cases_total = cases_total,
  pop = pop_by_age,
  pop_age = pop_age_array,      # population by single-year age, ages 0-99
  
  # Age structure
  ageLims = ageLims,
  age_stratified = age_stratified,
  
  # Historical FOI length
  hist_length = hist_length,
  
  # Covariates (province-level)
  n_X_prov = n_X_prov,
  n_X_dist = n_X_dist,
  n_X_prov_dim = n_X_prov_dim,
  n_X_dist_dim = n_X_dist_dim,
  X_prov = X_prov_array,
  X_dist = X_dist_A_array,
  
  # Surveillance capacity
  surv_cap_prov = surv_cap_prov_dat,
  surv_cap_dist = surv_cap_dist_dat,
  
  # Seroprevalence data - no seroprevalence
  n_surveys = 0,
  survey_district = integer(1),      # dummy: length 1
  survey_year = integer(1),          # dummy: length 1
  nA_sero = integer(1),              # dummy: length 1
  nA_sero_max = 1,                   # dummy: set to 1
  sero_positive = matrix(0, nrow = 1, ncol = 1),   # [1, 1] matrix of zeros
  sero_n = matrix(0, nrow = 1, ncol = 1),          # [1, 1] matrix of zeros
  seroLims = array(0, dim = c(1, 2, 1)),           # [1, 2, 1] array of zeros
  
  # Reference year
  first_year_data = 2016
)

saveRDS(stan_data_covariates_A_noseroprevalence, "data/stan/real/stan_data_hierarchical_covariates_A_all_java_bali_noseroprevalence.rds")

print("Stan data with covariates and no seroprevalence saved successfully")
print(paste("  File: data/stan/real/stan_data_hierarchical_covariates_A_all_java_bali_noseroprevalence.rds"))
print(paste("  Provinces:", nP, "| Districts:", nD_total, "| Years:", nT_total))

#### B: covariates with urban pop
n_X_prov <- 1
n_X_dist <- 3

stan_data_covariates_B_noseroprevalence <- list(
  # Dimensions
  nP = nP,
  nD_total = nD_total,
  nD = nD,
  nA = nA,
  nA_max = nA_max,
  nT_total = nT_total,
  
  # Geographic indexing
  province_idx = province_idx,
  
  # Case and population data
  cases_by_age = cases_by_age,
  cases_total = cases_total,
  pop = pop_by_age,
  pop_age = pop_age_array,      # population by single-year age, ages 0-99
  
  # Age structure
  ageLims = ageLims,
  age_stratified = age_stratified,
  
  # Historical FOI length
  hist_length = hist_length,
  
  # Covariates (province-level)
  n_X_prov = n_X_prov,
  n_X_dist = n_X_dist,
  n_X_prov_dim = n_X_prov_dim,
  n_X_dist_dim = n_X_dist_dim,
  X_prov = X_prov_array,
  X_dist = X_dist_B_array,
  
  # Surveillance capacity
  surv_cap_prov = surv_cap_prov_dat,
  surv_cap_dist = surv_cap_dist_dat,
  
  # Seroprevalence data - no seroprevalence
  n_surveys = 0,
  survey_district = integer(1),      # dummy: length 1
  survey_year = integer(1),          # dummy: length 1
  nA_sero = integer(1),              # dummy: length 1
  nA_sero_max = 1,                   # dummy: set to 1
  sero_positive = matrix(0, nrow = 1, ncol = 1),   # [1, 1] matrix of zeros
  sero_n = matrix(0, nrow = 1, ncol = 1),          # [1, 1] matrix of zeros
  seroLims = array(0, dim = c(1, 2, 1)),           # [1, 2, 1] array of zeros
  
  # Reference year
  first_year_data = 2016
)

saveRDS(stan_data_covariates_B_noseroprevalence, "data/stan/real/stan_data_hierarchical_covariates_B_all_java_bali_noseroprevalence.rds")

print("Stan data with covariates and no seroprevalence saved successfully")
print(paste("  File: data/stan/real/stan_data_hierarchical_covariates_B_all_java_bali_noseroprevalence.rds"))
print(paste("  Provinces:", nP, "| Districts:", nD_total, "| Years:", nT_total))

#==============================================================================
# 19. CREATE STAN DATA WITHOUT COVARIATES (BASELINE MODEL) BUT WITHOUT SEROPREVALENCE
#==============================================================================

data_for_nocovariates <- prepare_stan_covariates(
  X_prov = NULL,
  X_dist = NULL,
  surv_cap_prov = NULL,
  surv_cap_dist = NULL,
  nT_total_max = nT_total,
  nD_total = nD_total,
  nP = nP
)

stan_data_nocovariates_noseroprevalence <- list(
  # Dimensions
  nP = nP,
  nD_total = nD_total,
  nD = nD,
  nA = nA,
  nA_max = nA_max,
  nT_total = nT_total,
  
  # Geographic indexing
  province_idx = province_idx,
  
  # Case and population data
  cases_by_age = cases_by_age,
  cases_total = cases_total,
  pop = pop_by_age,
  pop_age = pop_age_array,      # population by single-year age, ages 0-99
  
  # Age structure
  ageLims = ageLims,
  age_stratified = age_stratified,
  
  # Historical FOI length
  hist_length = hist_length,
  
  # Covariates (none)
  n_X_prov = data_for_nocovariates$n_X_prov,
  n_X_dist = data_for_nocovariates$n_X_dist,
  n_X_prov_dim = data_for_nocovariates$n_X_prov_dim,
  n_X_dist_dim = data_for_nocovariates$n_X_dist_dim,
  X_prov = data_for_nocovariates$X_prov,
  X_dist = data_for_nocovariates$X_dist,
  
  # Surveillance capacity (none)
  surv_cap_prov = data_for_nocovariates$surv_cap_prov,
  surv_cap_dist = data_for_nocovariates$surv_cap_dist,
  
  # Seroprevalence data - no seroprevalence
  n_surveys = 0,
  survey_district = integer(1),      # dummy: length 1
  survey_year = integer(1),          # dummy: length 1
  nA_sero = integer(1),              # dummy: length 1
  nA_sero_max = 1,                   # dummy: set to 1
  sero_positive = matrix(0, nrow = 1, ncol = 1),   # [1, 1] matrix of zeros
  sero_n = matrix(0, nrow = 1, ncol = 1),          # [1, 1] matrix of zeros
  seroLims = array(0, dim = c(1, 2, 1)),           # [1, 2, 1] array of zeros
  
  # Reference year
  first_year_data = 2016
)

saveRDS(stan_data_nocovariates_noseroprevalence, "data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_noseroprevalence.rds")

print("Stan data without covariates and seroprevalence saved successfully")
print(paste("  File: data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_noseroprevalence.rds"))

#==============================================================================
# 20. SUMMARY AND VERIFICATION
#==============================================================================

print("\n===== DATA PREPARATION COMPLETE =====\n")

print("Geographic coverage:")
print(paste("  Provinces:", nP, "-", paste(provinces_name, collapse = ", ")))
print(paste("  Total districts:", nD_total))
print(paste("  Time period:", min(years), "-", max(years), "(", nT_total, "years)"))

print("\nAge grouping structure:")
print("  Jakarta (nA=9): 1-4, 5-9, 10-14, 15-19, 20-44, 45-54, 55-64, 65-74, 75-99")
print("  Other provinces (nA=4): 1-4, 5-14, 15-44, 45-99")

print("\nCase data:")
print(paste("  Total cases:", sum(cases_by_age, na.rm = TRUE)))
print(paste("  Districts with age-stratified data:", sum(age_stratified, na.rm = TRUE) / nT_total))

print("\nCovariates (scaled, mean 0, SD 1):")
print(paste("  Province-level: 2 (urbanization, dengue risk)"))
print(paste("  District-level: 2 (urbanization, dengue risk)"))
print(paste("  Surveillance capacity: province & district"))

print("\nSeroprevalence:")
print(paste("  Number of surveys:", sero_stan_data$n_surveys))
print(paste("  Survey years:", min(seroprev_study_data_with_id$year), "-", max(seroprev_study_data_with_id$year)))

print("\nFiles saved:")
print("  1. data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds")
print("  2. data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_seroprevalence.rds")
