#==============================================================================
# REAL DATA — shared setup (labels, colours, lookup tables, data loaders)
#==============================================================================
#
# Sourced by every real-data analysis script (main/real-data-*.R and
# supplementary/real/*.R), so province names, colours, district indexing and
# the incidence / survey data are defined once.
#
# District index (district_idx) follows the row order of data/raw/admin2_list.csv
# filtered to the 7 study provinces — the same order as the Stan data.
#
# Provides:
#   constants: PROVINCES_NAME, PROVINCE_LABELS, PROVINCE_ORDER, PROVINCE_COLORS,
#              MODEL_LABELS, MODEL_COLORS, YEARS_DATA, REAL_FIT_FILES, REAL_STAN_FILES
#   load_district_lookup(), load_population(), load_cases(),
#   load_incidence_district(), load_shapefiles(),
#   load_sero_surveys(), load_heldout_surveys(), incidence_top_k()
#
#==============================================================================

library(tidyverse)
library(readxl)
library(binom)

source("script/00-functions.R")   # theme_Publication(), scale_*_Publication()

#------------------------------------------------------------------------------
# CONSTANTS
#------------------------------------------------------------------------------

YEARS_DATA <- 2016:2024

PROVINCES_NAME <- c("DKI JAKARTA", "JAWA BARAT", "JAWA TENGAH",
                    "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI")

PROVINCE_LABELS <- c(
  "DKI JAKARTA"                = "Jakarta",
  "JAWA BARAT"                 = "West Java",
  "JAWA TENGAH"                = "Central Java",
  "DAERAH ISTIMEWA YOGYAKARTA" = "Yogyakarta",
  "JAWA TIMUR"                 = "East Java",
  "BANTEN"                     = "Banten",
  "BALI"                       = "Bali"
)

# West to east
PROVINCE_ORDER <- c("Banten", "Jakarta", "West Java", "Central Java",
                    "Yogyakarta", "East Java", "Bali")

PROVINCE_COLORS <- c(
  "Jakarta"      = "#386cb0",
  "West Java"    = "#fdb462",
  "Central Java" = "#7fc97f",
  "Yogyakarta"   = "#ef3b2c",
  "East Java"    = "#662506",
  "Banten"       = "#984ea3",
  "Bali"         = "#a6cee3"
)

# The four real-data model variants (names are used as list keys everywhere)
MODEL_LABELS <- c(
  "cov + sero"     = "Full model",
  "nocov + sero"   = "No covariates",
  "cov + nosero"   = "No seroprevalence",
  "nocov + nosero" = "Case data only"
)

MODEL_COLORS <- c(
  "Full model"        = "#386cb0",
  "No covariates"     = "#fdb462",
  "No seroprevalence" = "#7fc97f",
  "Case data only"    = "#ef3b2c"
)

REAL_FIT_FILES <- c(
  "cov + sero"     = "output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds",
  "nocov + sero"   = "output/fits/real/fit_proper_model_nocovariates_java_bali_seroprevalence.rds",
  "cov + nosero"   = "output/fits/real/fit_proper_model_covariates_java_bali_noseroprevalence.rds",
  "nocov + nosero" = "output/fits/real/fit_proper_model_nocovariates_java_bali_noseroprevalence.rds"
)

REAL_STAN_FILES <- c(
  "cov + sero"     = "data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds",
  "nocov + sero"   = "data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_seroprevalence.rds",
  "cov + nosero"   = "data/stan/real/stan_data_hierarchical_covariates_all_java_bali_noseroprevalence.rds",
  "nocov + nosero" = "data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_noseroprevalence.rds"
)

#------------------------------------------------------------------------------
# LOOKUP TABLES AND DATA
#------------------------------------------------------------------------------

#' District lookup table (128 districts, Stan order)
#'
#' @return Tibble: district_idx, idadmin1, idadmin2, admin1, admin2,
#'         district_idx_in_prov, region, admin1_label (factor, west to east)
load_district_lookup <- function() {
  read_csv("data/raw/admin2_list.csv", show_col_types = FALSE) %>%
    janitor::clean_names() %>%
    filter(admin1 %in% PROVINCES_NAME) %>%
    group_by(admin1) %>%
    mutate(district_idx_in_prov = row_number()) %>%
    ungroup() %>%
    mutate(district_idx = row_number()) %>%
    select(district_idx, idadmin1, idadmin2, admin1, admin2, district_idx_in_prov, region) %>%
    mutate(admin1_label = factor(PROVINCE_LABELS[admin1], levels = PROVINCE_ORDER))
}

#' Total population by district and year (2016–2024)
#'
#' @param district_lookup Output of load_district_lookup()
#' @return Tibble: district_idx, idadmin1, idadmin2, admin1, admin2, year, pop
load_population <- function(district_lookup) {
  bind_rows(readRDS("data/raw/pop_age_simplegrowth_2009_2024.rds")) %>%
    inner_join(district_lookup %>% select(district_idx, idadmin1, idadmin2, admin1, admin2),
               by = "idadmin2") %>%
    filter(year %in% YEARS_DATA) %>%
    group_by(district_idx, idadmin1, idadmin2, admin1, admin2, year) %>%
    summarise(pop = sum(pop), .groups = "drop")
}

#' Reported cases by district and year (2016–2024)
#'
#' @param district_lookup Output of load_district_lookup()
#' @return Tibble: district_idx, idadmin2, admin1, admin1_label, year, cases
load_cases <- function(district_lookup) {
  read_excel("data/raw/dengue-total-yearly-admin2.xlsx") %>%
    filter(year %in% YEARS_DATA) %>%
    inner_join(district_lookup %>% select(district_idx, idadmin2, admin1_label), by = "idadmin2") %>%
    select(district_idx, idadmin2, admin1, admin1_label, year, cases)
}

#' Mean reported incidence per 100,000 by district (2016–2024)
#'
#' @param cases Output of load_cases()
#' @param pop   Output of load_population()
#' @return Tibble: district_idx, mean_incidence, incidence_rank (1 = highest)
load_incidence_district <- function(cases, pop) {
  cases %>%
    left_join(pop %>% select(district_idx, year, pop), by = c("district_idx", "year")) %>%
    group_by(district_idx) %>%
    summarise(mean_incidence = mean(cases / pop * 1e5, na.rm = TRUE), .groups = "drop") %>%
    mutate(incidence_rank = rank(-mean_incidence, ties.method = "first"))
}

#' Incidence-based priority with matched K
#'
#' The K highest-incidence districts, where K is the number of districts the
#' model prioritises (so both approaches select the same number of districts).
#'
#' @param incidence Output of load_incidence_district()
#' @param K         Number of districts to select
#' @return Logical vector aligned with incidence$district_idx
incidence_top_k <- function(incidence, K) {
  incidence$incidence_rank <= K
}

#' District and province shapefiles for Java-Bali
#'
#' @param district_lookup Output of load_district_lookup()
#' @return List: district_sf (joined to the lookup), province_sf
load_shapefiles <- function(district_lookup) {
  district_sf <- sf::st_read("data/shapefiles/admin2/admin2.shp", quiet = TRUE) %>%
    mutate(idadmin2 = A2C_BPS) %>%
    inner_join(district_lookup, by = "idadmin2")
  province_sf <- sf::st_read("data/shapefiles/admin1/admin1_38.shp", quiet = TRUE) %>%
    filter(region == "JAVA & BALI")
  list(district_sf = district_sf, province_sf = province_sf)
}

#' Seroprevalence surveys in seroprev_study_data_bali.xlsx
#'
#' 2014 national survey (fitted, 22 sites) plus Kota Yogyakarta 2016 and
#' Kota Denpasar 2020 (held out). Wilson 95% intervals for the observed data.
#'
#' `year` is the survey year as recorded (used in labels); `survey_year` is the
#' year used for model predictions under the start-of-year convention (exposure
#' runs to the end of survey_year - 1), placed near the middle of fieldwork:
#'   Kota Yogyakarta baseline: fieldwork end 2015 / start 2016   -> 2016
#'   Kota Denpasar adults:     fieldwork July 2020 – June 2021   -> 2021
#'   2014 national survey:     fieldwork October–November 2014    -> 2015 (an argument,
#'                             which must match the survey_year in the fitted Stan data)
#'
#' @param district_lookup      Output of load_district_lookup()
#' @param national_survey_year survey_year of the fitted 2014 national survey in the Stan data
#' @return Tibble per survey age group with district_idx, study_id, survey_year,
#'         age_mid, seroprev, seroprev_lower, seroprev_upper
load_sero_surveys <- function(district_lookup, national_survey_year = 2015) {
  read_excel("data/raw/seroprev_study_data_bali.xlsx") %>%
    inner_join(district_lookup %>% select(admin2, district_idx, admin1, admin1_label),
               by = "admin2") %>%
    mutate(
      age_mid        = (age_lo + age_up) / 2,
      study_id       = paste0(admin2, "_", year),
      survey_year    = case_when(study_id == "KOTA DENPASAR_2020" ~ 2021,
                                 year == 2014 ~ national_survey_year,
                                 TRUE ~ year),
      seroprev_lower = binom.confint(pos, tests, methods = "wilson")$lower,
      seroprev_upper = binom.confint(pos, tests, methods = "wilson")$upper
    )
}

#' Held-out serosurveys for out-of-sample validation (Fig 7B)
#'
#' Kota Yogyakarta 2016 baseline and Kota Denpasar 2020 adults (from
#' seroprev_study_data_bali.xlsx), plus the Yogyakarta AWED 2018–19 survey
#' (untreated + intervention clusters pooled) and phase 5 2023–24 survey
#' (data/raw/sero_wolbachia_yogyakarta.xls). Two-year surveys use the start of their second
#' year as survey_year (exposure runs to the end of the first year, roughly the
#' middle of fieldwork): AWED 2018–19 -> 2019, phase 5 2023–24 -> 2024.
#' None of these enter the likelihood; both districts have aggregate cases only.
#'
#' @param sero_surveys    Output of load_sero_surveys()
#' @param district_lookup Output of load_district_lookup()
#' @return Tibble per age group with district_idx, year, study_label, seroprev and Wilson CI
load_heldout_surveys <- function(sero_surveys, district_lookup) {
  wolbachia <- read_excel("data/raw/sero_wolbachia_yogyakarta.xls") %>%
    filter(group != "baseline") %>%   # baseline = the 2016 survey already in the xlsx
    separate(age2y, into = c("age_lo", "age_up"), sep = "-", convert = TRUE) %>%
    mutate(year   = if_else(group == "phase 5", 2024, 2019),
           survey_year = year,
           survey = if_else(group == "phase 5", "post-Wolbachia", "AWED")) %>%
    group_by(year, survey_year, survey, age_lo, age_up) %>%
    summarise(tests = sum(n), pos = sum(seropos), .groups = "drop") %>%
    mutate(admin2 = "KOTA YOGYAKARTA")

  sero_surveys %>%
    filter(study_id %in% c("KOTA YOGYAKARTA_2016", "KOTA DENPASAR_2020")) %>%
    select(admin2, year, survey_year, age_lo, age_up, tests, pos) %>%
    mutate(survey = if_else(admin2 == "KOTA YOGYAKARTA", "baseline", "adults")) %>%
    bind_rows(wolbachia) %>%
    left_join(district_lookup %>% select(admin2, district_idx), by = "admin2") %>%
    mutate(
      seroprev       = pos / tests,
      age_mid        = (age_lo + age_up) / 2,
      seroprev_lower = binom.confint(pos, tests, methods = "wilson")$lower,
      seroprev_upper = binom.confint(pos, tests, methods = "wilson")$upper,
      study_label    = paste0(str_to_title(admin2), " ", year, " (", survey, ")")
    )
}
