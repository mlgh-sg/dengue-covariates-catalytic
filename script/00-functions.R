#==============================================================================
# SHARED HELPER FUNCTIONS
# Dengue Hierarchical Catalytic Model Project
#==============================================================================
#
# This file contains all shared functions used across the project.
# Functions are organized by category:
#   1. Plotting Theme and Color Scales
#   2. Data Preparation Functions
#   3. Posterior Extraction Functions (Real Data)
#   4. Posterior Extraction Functions (Synthetic Data)
#   5. Seroprevalence Simulation Functions
#   6. Validation Functions
#   7. Raster Alignment Functions (for covariate preparation)
#   8. Utility Functions
#
#==============================================================================

#==============================================================================
# 1. PLOTTING THEME AND COLOR SCALES
#==============================================================================

#' Publication-ready ggplot2 theme
#'
#' A clean, professional theme suitable for academic publications.
#' Features include white background, minimal gridlines, and bold axis titles.
#'
#' @param base_size Base font size (default: 12)
#' @param base_family Font family (default: "sans")
#' @return A ggplot2 theme object
#' @source https://rpubs.com/koundy/71792
#'
#' @examples
#' ggplot(mtcars, aes(mpg, wt)) + geom_point() + theme_Publication()
theme_Publication <- function(base_size = 12, base_family = "sans") {
  library(grid)
  library(ggthemes)
  (theme_foundation(base_size = base_size, base_family = base_family)
    + theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      text = element_text(),
      panel.background = element_rect(colour = NA, fill = "white"),
      plot.background = element_rect(colour = NA),
      panel.border = element_rect(colour = NA),
      axis.title = element_text(face = "bold", size = rel(1)),
      axis.title.y = element_text(angle = 90, vjust = 2),
      axis.title.x = element_text(vjust = -0.2),
      axis.text = element_text(),
      axis.line = element_line(colour = "black"),
      axis.ticks = element_line(),
      panel.grid.major = element_line(colour = "#f0f0f0"),
      panel.grid.minor = element_blank(),
      legend.key = element_rect(colour = NA),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.key.size = unit(0.5, "cm"),
      legend.margin = unit(0, "cm"),
      legend.title = element_text(face = "italic"),
      plot.margin = unit(c(1.5, 1.0, 1.0, 1.0), "mm"),
      strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
      strip.text = element_text(face = "bold")
    ))
}

#' Colorblind-friendly discrete fill scale
#'
#' A discrete fill scale using a colorblind-friendly 9-color palette.
#'
#' @param ... Additional arguments passed to discrete_scale()
#' @return A ggplot2 scale object
#'
#' @examples
#' ggplot(mtcars, aes(factor(cyl), fill = factor(cyl))) +
#'   geom_bar() + scale_fill_Publication()
scale_fill_Publication <- function(...) {
  library(scales)
  discrete_scale(
    "fill", "Publication",
    manual_pal(values = c(
      "#386cb0", "#fdb462", "#7fc97f", "#ef3b2c", "#662506",
      "#a6cee3", "#fb9a99", "#984ea3", "#ffff33"
    )), ...
  )
}

#' Colorblind-friendly discrete colour scale
#'
#' A discrete colour scale using a colorblind-friendly 9-color palette.
#'
#' @param ... Additional arguments passed to discrete_scale()
#' @return A ggplot2 scale object
#'
#' @examples
#' ggplot(mtcars, aes(mpg, wt, colour = factor(cyl))) +
#'   geom_point() + scale_colour_Publication()
scale_colour_Publication <- function(...) {
  library(scales)
  discrete_scale(
    "colour", "Publication",
    manual_pal(values = c(
      "#386cb0", "#fdb462", "#7fc97f", "#ef3b2c", "#662506",
      "#a6cee3", "#fb9a99", "#984ea3", "#ffff33"
    )), ...
  )
}

#==============================================================================
# 2. DATA PREPARATION FUNCTIONS
#==============================================================================

#' Prepare seroprevalence survey data for Stan model
#'
#' Transforms seroprevalence survey data into the format required by the Stan model,
#' handling multiple surveys with different age groupings (ragged array structure).
#'
#' @param sero_data A data frame with columns: study_id, district_idx, year,
#'   age_lo, age_up, tests, pos
#' @return A list containing Stan-ready data:
#'   - n_surveys: Number of surveys
#'   - survey_district: District index for each survey
#'   - survey_year: Year of each survey
#'   - nA_sero: Number of age groups per survey
#'   - nA_sero_max: Maximum age groups across surveys
#'   - sero_positive: Array of positive counts [n_surveys, nA_sero_max]
#'   - sero_n: Array of sample sizes [n_surveys, nA_sero_max]
#'   - seroLims: Array of age limits [n_surveys, 2, nA_sero_max]
prepare_seroprevalence_data <- function(sero_data) {
  required_cols <- c("study_id", "district_idx", "year", "age_lo", "age_up", "tests", "pos")
  if (!all(required_cols %in% names(sero_data))) {
    stop(paste("Missing columns. Required:", paste(required_cols, collapse = ", ")))
  }

  surveys <- sero_data %>%
    distinct(study_id, district_idx, year) %>%
    mutate(survey_idx = row_number()) %>%
    arrange(survey_idx)

  n_surveys <- nrow(surveys)
  survey_district <- surveys$district_idx
  survey_year <- surveys$year

  nA_sero_list <- list()
  sero_positive_list <- list()
  sero_n_list <- list()
  seroLims_lower <- list()
  seroLims_upper <- list()
  nA_sero_max <- 0

  for (i in 1:n_surveys) {
    survey_data <- sero_data %>%
      filter(
        study_id == surveys$study_id[i],
        district_idx == surveys$district_idx[i],
        year == surveys$year[i]
      ) %>%
      arrange(age_lo)

    n_ages <- nrow(survey_data)
    nA_sero_list[[i]] <- n_ages
    nA_sero_max <- max(nA_sero_max, n_ages)
    seroLims_lower[[i]] <- survey_data$age_lo
    seroLims_upper[[i]] <- survey_data$age_up
    sero_positive_list[[i]] <- survey_data$pos
    sero_n_list[[i]] <- survey_data$tests
  }

  sero_positive_array <- array(0, dim = c(n_surveys, nA_sero_max))
  sero_n_array <- array(0, dim = c(n_surveys, nA_sero_max))
  seroLims_array <- array(0, dim = c(n_surveys, 2, nA_sero_max))

  for (s in 1:n_surveys) {
    n_ages <- nA_sero_list[[s]]
    sero_positive_array[s, 1:n_ages] <- sero_positive_list[[s]]
    sero_n_array[s, 1:n_ages] <- sero_n_list[[s]]
    seroLims_array[s, 1, 1:n_ages] <- seroLims_lower[[s]]
    seroLims_array[s, 2, 1:n_ages] <- seroLims_upper[[s]]
  }

  result <- list(
    n_surveys = n_surveys,
    survey_district = survey_district,
    survey_year = survey_year,
    nA_sero = unlist(nA_sero_list),
    nA_sero_max = nA_sero_max,
    sero_positive = sero_positive_array,
    sero_n = sero_n_array,
    seroLims = seroLims_array
  )

  cat("Seroprevalence data summary:\n")
  cat("  Number of surveys:", n_surveys, "\n")
  cat("  Max age groups per survey:", nA_sero_max, "\n")
  cat("  Total age groups across surveys:", sum(unlist(nA_sero_list)), "\n")
  cat("  Total samples:", sum(sero_n_array), "\n")
  cat("  Total seropositive:", sum(sero_positive_array), "\n")

  return(result)
}

#' Spread population in age bands uniformly to single-year ages
#'
#' Census population is reported in age bands (e.g. 0-4, 5-9, ..., 75+). The Stan
#' model weights expected cases by population at single-year ages 0-99
#' (`pop_age`), so each band's population is divided equally among its ages.
#' Open-ended bands (e.g. "75+") are spread up to `max_age`.
#'
#' @param pop_bands Data frame with columns age_min, age_max (inclusive; NA for an
#'   open-ended band) and pop, plus any identifier columns (e.g. district, year)
#' @param max_age Oldest single-year age in the model (default 99)
#' @return Data frame with the identifier columns, age (0..max_age) and pop
#'   (population at that single-year age; ages not covered by any band get 0)
expand_pop_single_age <- function(pop_bands, max_age = 99) {
  id_cols <- setdiff(names(pop_bands), c("age_min", "age_max", "pop"))
  pop_bands %>%
    mutate(age_max = pmin(coalesce(age_max, max_age), max_age)) %>%
    filter(age_min <= max_age) %>%
    mutate(age = map2(age_min, age_max, seq), pop = pop / (age_max - age_min + 1)) %>%
    select(all_of(id_cols), age, pop) %>%
    unnest(age) %>%
    complete(!!!syms(id_cols), age = 0:max_age, fill = list(pop = 0)) %>%
    arrange(across(all_of(id_cols)), age)
}

#' Build the Stan population array by single-year age
#'
#' @param pop_single_age Output of expand_pop_single_age(), with columns
#'   district, year, age, pop (district and year named by the arguments below)
#' @param districts Vector of district identifiers in Stan district order
#' @param years Vector of years in Stan time order
#' @param district_col,year_col Names of the district and year columns
#' @return Array pop_age[nD, nT, 100]: population at age a in entry a + 1 (ages 0-99)
build_pop_age_array <- function(pop_single_age, districts, years,
                                district_col = "district", year_col = "year") {
  pop_age <- array(0, dim = c(length(districts), length(years), 100))
  d_idx <- match(pop_single_age[[district_col]], districts)
  t_idx <- match(pop_single_age[[year_col]], years)
  keep  <- !is.na(d_idx) & !is.na(t_idx) & pop_single_age$age <= 99
  pop_age[cbind(d_idx[keep], t_idx[keep], pop_single_age$age[keep] + 1)] <- pop_single_age$pop[keep]
  missing <- setdiff(districts, pop_single_age[[district_col]])
  if (length(missing) > 0) stop("No population data for districts: ", paste(missing, collapse = ", "))
  pop_age
}

#' Prepare covariates for Stan model input
#'
#' Creates Stan-ready covariate arrays, handling cases where covariates
#' may not be included (creates dummy arrays of zeros).
#'
#' @param X_prov Province-level covariate array [n_covariates, nT, nP] or NULL
#' @param X_dist District-level covariate array [n_covariates, nT, nD] or NULL
#' @param surv_cap_prov Province surveillance capacity vector or NULL
#' @param surv_cap_dist District surveillance capacity vector or NULL
#' @param nT_total_max Maximum number of time points
#' @param nD_total Total number of districts
#' @param nP Number of provinces
#' @return A list with Stan-ready covariate data
prepare_stan_covariates <- function(X_prov = NULL,
                                    X_dist = NULL,
                                    surv_cap_prov = NULL,
                                    surv_cap_dist = NULL,
                                    nT_total_max,
                                    nD_total,
                                    nP) {
  n_X_prov <- if (is.null(X_prov)) 0 else dim(X_prov)[1]
  n_X_dist <- if (is.null(X_dist)) 0 else dim(X_dist)[1]

  n_X_prov_dim <- max(1, n_X_prov)
  n_X_dist_dim <- max(1, n_X_dist)

  X_prov_array <- if (n_X_prov == 0) {
    array(0, dim = c(1, nT_total_max, nP))
  } else {
    X_prov
  }

  X_dist_array <- if (n_X_dist == 0) {
    array(0, dim = c(1, nT_total_max, nD_total))
  } else {
    X_dist
  }

  surv_cap_prov_array <- if (is.null(surv_cap_prov)) rep(0, nP) else surv_cap_prov
  surv_cap_dist_array <- if (is.null(surv_cap_dist)) rep(0, nD_total) else surv_cap_dist

  return(list(
    n_X_prov = n_X_prov,
    n_X_dist = n_X_dist,
    n_X_prov_dim = n_X_prov_dim,
    n_X_dist_dim = n_X_dist_dim,
    X_prov = X_prov_array,
    X_dist = X_dist_array,
    surv_cap_prov = surv_cap_prov_array,
    surv_cap_dist = surv_cap_dist_array
  ))
}

#==============================================================================
# 3. POSTERIOR EXTRACTION FUNCTIONS (REAL DATA)
#==============================================================================

#' Summarize posterior predicted cases for real data
#'
#' Extracts and summarizes posterior predicted cases from model output,
#' handling both age-stratified and aggregate case data.
#'
#' @param data_input Stan data list used for model fitting
#' @param posterior_output Model output containing summary statistics
#' @param provinces Vector of province names in the analysis
#' @return A list with:
#'   - cases_by_age: Tibble of age-stratified case predictions
#'   - cases_total: Tibble of aggregate case predictions
summarise_posterior_cases <- function(data_input, posterior_output, provinces) {
  nT_total <- data_input$nT_total
  nA <- data_input$nA
  age_stratified <- data_input$age_stratified
  nD_total <- data_input$nD_total

  year_dist <- 2016:2024

  age_groups_list <- list()
  age_groups_list[[9]] <- c(
    "1-4 yo", "5-9 yo", "10-14 yo", "15-19 yo", "20-44 yo",
    "45-54 yo", "55-64 yo", "65-74 yo", ">=75 yo"
  )
  age_groups_list[[4]] <- c("1-4 yo", "5-14 yo", "15-44 yo", ">=45 yo")

  cases_by_age_posterior_list <- list()
  cases_total_posterior_list <- list()

  for (d in 1:nD_total) {
    cases_by_age_list <- list()
    cases_total_list <- list()

    admin1_name <- admin2_list %>%
      filter(admin1 %in% provinces) %>%
      arrange(idadmin2) %>%
      slice(d) %>%
      pull(admin1)

    admin2_name <- admin2_list %>%
      filter(admin1 %in% provinces) %>%
      arrange(idadmin2) %>%
      slice(d) %>%
      pull(admin2)

    for (t in 1:nT_total) {
      if (age_stratified[d, t] == 0) {
        variable_total_name <- paste0("Ecases\\[", d, ",", t, ",")
        model_total_values <- posterior_output$summary %>%
          filter(grepl(variable_total_name, variable)) %>%
          dplyr::select(median, q5, q95) %>%
          summarise(median = sum(median), q5 = sum(q5), q95 = sum(q95)) %>%
          as.numeric()

        cases_total_list[[t]] <-
          tibble(
            admin1 = admin1_name,
            admin2 = admin2_name,
            year = year_dist[t],
            cases = data_input$cases_total[d, t],
            Ecases_median = model_total_values[1],
            Ecases_lo = model_total_values[2],
            Ecases_up = model_total_values[3]
          )
      } else {
        cases_by_age_list[[t]] <- list()

        for (a in 1:nA[d]) {
          variable_by_age_name <- paste0("cases_pred_by_age[", d, ",", t, ",", a, "]")
          model_by_age_values <- posterior_output$summary %>%
            filter(variable == variable_by_age_name) %>%
            dplyr::select(median, q5, q95) %>%
            as.numeric()

          age_groups_prov <- age_groups_list[[nA[d]]]

          cases_by_age_list[[t]][[a]] <-
            tibble(
              admin1 = admin1_name,
              admin2 = admin2_name,
              year = year_dist[t],
              age_group = age_groups_prov[a],
              cases = data_input$cases_by_age[d, t, a],
              Ecases_median = model_by_age_values[1],
              Ecases_lo = model_by_age_values[2],
              Ecases_up = model_by_age_values[3]
            )
        }
      }
    }

    if (sum(age_stratified) == length(year_dist)) {
      cases_by_age_posterior_list[[d]] <- bind_rows(cases_by_age_list)
      cases_total_posterior_list[[d]] <- NULL
    } else if (sum(age_stratified) == 0) {
      cases_by_age_posterior_list[[d]] <- NULL
      cases_total_posterior_list[[d]] <- bind_rows(cases_total_list)
    } else {
      cases_by_age_posterior_list[[d]] <- bind_rows(cases_by_age_list)
      cases_total_posterior_list[[d]] <- bind_rows(cases_total_list)
    }
  }

  return(list(
    cases_by_age = bind_rows(cases_by_age_posterior_list),
    cases_total = bind_rows(cases_total_posterior_list)
  ))
}

#' Extract time-varying FOI posterior for real data
#'
#' Extracts posterior summaries (median, 90% CI) for force of infection (lam_t).
#'
#' @param data_input Stan data list
#' @param model_output Model output with summary statistics
#' @param provinces Vector of province names
#' @param years_prov Vector of years in the study period
#' @return Tibble with FOI estimates by district and year (multiplied by 4 for total FOI)
lam_t_extract <- function(data_input, model_output, provinces, years_prov) {
  nD_total <- data_input$nD_total
  nT_total <- data_input$nT_total
  province_idx <- data_input$province_idx
  nP <- data_input$nP

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- admin2_list %>%
      filter(admin1 == provinces[p]) %>%
      pull(admin2)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  lam_t_list <- list()
  for (d in 1:nD_total) {
    lam_t_list[[d]] <- list()
    for (t in 1:nT_total) {
      variable_name <- paste0("lam_t[", d, ",", t, "]")
      model_values <- model_output$summary %>%
        filter(variable == variable_name) %>%
        dplyr::select(median, q5, q95) %>%
        as.numeric()

      lam_t_list[[d]][[t]] <- tibble(
        admin1 = provinces[province_idx[d]],
        admin2 = admin2_names_prov_combined[d],
        year = years_prov[t],
        FOI_median = model_values[1] * 4,
        FOI_lo = model_values[2] * 4,
        FOI_up = model_values[3] * 4
      )
    }
  }

  bind_rows(lam_t_list)
}

#' Extract historical FOI posterior for real data
#'
#' Extracts posterior summaries for historical FOI (recent varying + constant periods).
#'
#' @param data_input Stan data list
#' @param model_output Model output with summary statistics
#' @param provinces Vector of province names
#' @param years_recent_prov Vector of years for recent historical period
#' @param years_constant_prov Vector of years for constant historical period
#' @return Tibble with historical FOI estimates (multiplied by 4 for total FOI)
lam_H_extract <- function(data_input, model_output, provinces,
                          years_recent_prov, years_constant_prov) {
  nD_total <- data_input$nD_total
  province_idx <- data_input$province_idx
  nP <- data_input$nP

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- admin2_list %>%
      filter(admin1 == provinces[p]) %>%
      pull(admin2)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  lam_H_recent_list <- list()
  for (d in 1:nD_total) {
    lam_H_recent_list[[d]] <- list()
    for (t in 1:10) {
      variable_name <- paste0("lam_H_recent[", d, ",", t, "]")
      model_values <- model_output$summary %>%
        filter(variable == variable_name) %>%
        dplyr::select(median, q5, q95) %>%
        as.numeric()

      lam_H_recent_list[[d]][[t]] <- tibble(
        admin1 = provinces[province_idx[d]],
        admin2 = admin2_names_prov_combined[d],
        year = years_recent_prov[t],
        FOI_median = model_values[1] * 4,
        FOI_lo = model_values[2] * 4,
        FOI_up = model_values[3] * 4
      )
    }
  }
  lam_H_recent_df <- bind_rows(lam_H_recent_list)

  lam_H_constant_list <- list()
  for (d in 1:nD_total) {
    model_values <- model_output$summary %>%
      filter(variable == "lam_H_constant") %>%
      dplyr::select(median, q5, q95) %>%
      as.numeric()

    lam_H_constant_list[[d]] <- tibble(
      admin1 = provinces[province_idx[d]],
      admin2 = admin2_names_prov_combined[d],
      year = years_constant_prov,
      FOI_median = model_values[1] * 4,
      FOI_lo = model_values[2] * 4,
      FOI_up = model_values[3] * 4
    )
  }
  lam_H_constant_df <- bind_rows(lam_H_constant_list)

  bind_rows(lam_H_recent_df, lam_H_constant_df) %>% arrange(year)
}

#' Extract reporting rate posterior for real data
#'
#' Extracts posterior summaries for district-level reporting rates (rho).
#'
#' @param data_input Stan data list
#' @param model_output Model output with summary statistics
#' @param provinces Vector of province names
#' @return Tibble with reporting rate estimates by district
rho_extract <- function(data_input, model_output, provinces) {
  nD_total <- data_input$nD_total
  nP <- data_input$nP
  province_idx <- data_input$province_idx

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- admin2_list %>%
      filter(admin1 == provinces[p]) %>%
      pull(admin2)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  rho_list <- list()
  for (d in 1:nD_total) {
    model_values <- model_output$summary %>%
      filter(variable == paste0("rho[", d, "]")) %>%
      dplyr::select(median, q5, q95) %>%
      as.numeric()

    rho_list[[d]] <- tibble(
      admin1 = provinces[province_idx[d]],
      admin2 = admin2_names_prov_combined[d],
      rho_median = model_values[1],
      rho_lo = model_values[2],
      rho_up = model_values[3]
    )
  }

  bind_rows(rho_list)
}

#' Extract gamma (relative reporting) posterior for real data
#'
#' Extracts posterior summaries for primary infection relative reporting (gamma).
#'
#' @param data_input Stan data list
#' @param model_output Model output with summary statistics
#' @param provinces Vector of province names
#' @return Tibble with gamma estimates by district
gamma_extract <- function(data_input, model_output, provinces) {
  nD_total <- data_input$nD_total
  nP <- data_input$nP
  province_idx <- data_input$province_idx

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- admin2_list %>%
      filter(admin1 == provinces[p]) %>%
      pull(admin2)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  gamma_list <- list()
  for (d in 1:nD_total) {
    model_values <- model_output$summary %>%
      filter(variable == paste0("gamma[", d, "]")) %>%
      dplyr::select(median, q5, q95) %>%
      as.numeric()

    gamma_list[[d]] <- tibble(
      admin1 = provinces[province_idx[d]],
      admin2 = admin2_names_prov_combined[d],
      gamma_median = model_values[1],
      gamma_lo = model_values[2],
      gamma_up = model_values[3]
    )
  }

  bind_rows(gamma_list)
}

#==============================================================================
# 4. POSTERIOR EXTRACTION FUNCTIONS (SYNTHETIC DATA)
#==============================================================================

#' Summarize posterior predicted cases for synthetic data
#'
#' Extracts and summarizes posterior predicted cases from model output
#' for synthetic data scenarios. Uses synthetic_data_complete for district mapping.
#'
#' @param data_input Stan data list used for model fitting
#' @param posterior_output Model output containing summary statistics
#' @param provinces Vector of province IDs in the analysis
#' @return A list with cases_by_age and cases_total tibbles
summarise_posterior_cases_scenario <- function(data_input, posterior_output, provinces) {
  nT_total <- data_input$nT_total
  nA <- data_input$nA
  age_stratified <- data_input$age_stratified
  nD_total <- data_input$nD_total

  year_dist <- 2016:2024

  age_groups_list <- list()
  age_groups_list[[9]] <- c(
    "1-4 yo", "5-9 yo", "10-14 yo", "15-19 yo", "20-44 yo",
    "45-54 yo", "55-64 yo", "65-74 yo", ">=75 yo"
  )
  age_groups_list[[4]] <- c("1-4 yo", "5-14 yo", "15-44 yo", ">=45 yo")
  age_groups_list[[1]] <- c("1-99 yo")

  cases_by_age_posterior_list <- list()
  cases_total_posterior_list <- list()

  for (d in 1:nD_total) {
    cases_by_age_list <- list()
    cases_total_list <- list()

    admin1_name <- synthetic_data_complete$district_structure %>%
      filter(province_id %in% provinces) %>%
      arrange(district_id) %>%
      slice(d) %>%
      pull(province_id)

    admin2_name <- synthetic_data_complete$district_structure %>%
      filter(province_id %in% provinces) %>%
      arrange(district_id) %>%
      slice(d) %>%
      pull(district_id)

    for (t in 1:nT_total) {
      if (age_stratified[d, t] == 0) {
        variable_total_name <- paste0("Ecases\\[", d, ",", t, ",")
        model_total_values <- posterior_output$summary %>%
          filter(grepl(variable_total_name, variable)) %>%
          dplyr::select(median, q5, q95) %>%
          summarise(median = sum(median), q5 = sum(q5), q95 = sum(q95)) %>%
          as.numeric()

        cases_total_list[[t]] <-
          tibble(
            admin1 = admin1_name,
            admin2 = admin2_name,
            year = year_dist[t],
            cases = data_input$cases_total[d, t],
            Ecases_median = model_total_values[1],
            Ecases_lo = model_total_values[2],
            Ecases_up = model_total_values[3]
          )
      } else {
        cases_by_age_list[[t]] <- list()

        for (a in 1:nA[d]) {
          variable_by_age_name <- paste0("cases_pred_by_age[", d, ",", t, ",", a, "]")
          model_by_age_values <- posterior_output$summary %>%
            filter(variable == variable_by_age_name) %>%
            dplyr::select(median, q5, q95) %>%
            as.numeric()

          age_groups_prov <- age_groups_list[[nA[d]]]

          cases_by_age_list[[t]][[a]] <-
            tibble(
              admin1 = admin1_name,
              admin2 = admin2_name,
              year = year_dist[t],
              age_group = age_groups_prov[a],
              cases = data_input$cases_by_age[d, t, a],
              Ecases_median = model_by_age_values[1],
              Ecases_lo = model_by_age_values[2],
              Ecases_up = model_by_age_values[3]
            )
        }
      }
    }

    if (sum(age_stratified) == length(year_dist)) {
      cases_by_age_posterior_list[[d]] <- bind_rows(cases_by_age_list)
      cases_total_posterior_list[[d]] <- NULL
    } else if (sum(age_stratified) == 0) {
      cases_by_age_posterior_list[[d]] <- NULL
      cases_total_posterior_list[[d]] <- bind_rows(cases_total_list)
    } else {
      cases_by_age_posterior_list[[d]] <- bind_rows(cases_by_age_list)
      cases_total_posterior_list[[d]] <- bind_rows(cases_total_list)
    }
  }

  return(list(
    cases_by_age = bind_rows(cases_by_age_posterior_list),
    cases_total = bind_rows(cases_total_posterior_list)
  ))
}

#' Extract time-varying FOI posterior for synthetic data
#'
#' @param data_input Stan data list
#' @param model_output Model output with summary statistics
#' @param provinces Vector of province IDs
#' @param years_prov Vector of years in the study period
#' @return Tibble with FOI estimates (multiplied by 4 for total FOI)
lam_t_extract_scenario <- function(data_input, model_output, provinces, years_prov) {
  nD_total <- data_input$nD_total
  nT_total <- data_input$nT_total
  province_idx <- data_input$province_idx
  nP <- data_input$nP

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- synthetic_data_complete$district_structure %>%
      filter(province_id == provinces[p]) %>%
      pull(district_id)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  lam_t_list <- list()
  for (d in 1:nD_total) {
    lam_t_list[[d]] <- list()
    for (t in 1:nT_total) {
      variable_name <- paste0("lam_t[", d, ",", t, "]")
      model_values <- model_output$summary %>%
        filter(variable == variable_name) %>%
        dplyr::select(median, q5, q95) %>%
        as.numeric()

      lam_t_list[[d]][[t]] <- tibble(
        admin1 = provinces[province_idx[d]],
        admin2 = admin2_names_prov_combined[d],
        year = years_prov[t],
        FOI_median = model_values[1] * 4,
        FOI_lo = model_values[2] * 4,
        FOI_up = model_values[3] * 4
      )
    }
  }

  bind_rows(lam_t_list)
}

#' Extract historical FOI posterior for synthetic data
#'
#' @param data_input Stan data list
#' @param model_output Model output with summary statistics
#' @param provinces Vector of province IDs
#' @param years_recent_prov Vector of years for recent historical period
#' @param years_constant_prov Vector of years for constant historical period
#' @return Tibble with historical FOI estimates (multiplied by 4 for total FOI)
lam_H_extract_scenario <- function(data_input, model_output, provinces,
                                   years_recent_prov, years_constant_prov) {
  nD_total <- data_input$nD_total
  province_idx <- data_input$province_idx
  nP <- data_input$nP

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- synthetic_data_complete$district_structure %>%
      filter(province_id == provinces[p]) %>%
      pull(district_id)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  lam_H_recent_list <- list()
  for (d in 1:nD_total) {
    lam_H_recent_list[[d]] <- list()
    for (t in 1:10) {
      variable_name <- paste0("lam_H_recent[", d, ",", t, "]")
      model_values <- model_output$summary %>%
        filter(variable == variable_name) %>%
        dplyr::select(median, q5, q95) %>%
        as.numeric()

      lam_H_recent_list[[d]][[t]] <- tibble(
        admin1 = provinces[province_idx[d]],
        admin2 = admin2_names_prov_combined[d],
        year = years_recent_prov[t],
        FOI_median = model_values[1] * 4,
        FOI_lo = model_values[2] * 4,
        FOI_up = model_values[3] * 4
      )
    }
  }
  lam_H_recent_df <- bind_rows(lam_H_recent_list)

  lam_H_constant_list <- list()
  for (d in 1:nD_total) {
    model_values <- model_output$summary %>%
      filter(variable == "lam_H_constant") %>%
      dplyr::select(median, q5, q95) %>%
      as.numeric()

    lam_H_constant_list[[d]] <- tibble(
      admin1 = provinces[province_idx[d]],
      admin2 = admin2_names_prov_combined[d],
      year = years_constant_prov,
      FOI_median = model_values[1] * 4,
      FOI_lo = model_values[2] * 4,
      FOI_up = model_values[3] * 4
    )
  }
  lam_H_constant_df <- bind_rows(lam_H_constant_list)

  bind_rows(lam_H_recent_df, lam_H_constant_df) %>% arrange(year)
}

#' Extract reporting rate posterior for synthetic data
#'
#' @param data_input Stan data list
#' @param model_output Model output with summary statistics
#' @param provinces Vector of province IDs
#' @return Tibble with reporting rate estimates by district
rho_extract_scenario <- function(data_input, model_output, provinces) {
  nD_total <- data_input$nD_total
  nP <- data_input$nP
  province_idx <- data_input$province_idx

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- synthetic_data_complete$district_structure %>%
      filter(province_id == provinces[p]) %>%
      pull(district_id)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  rho_list <- list()
  for (d in 1:nD_total) {
    model_values <- model_output$summary %>%
      filter(variable == paste0("rho[", d, "]")) %>%
      dplyr::select(median, q5, q95) %>%
      as.numeric()

    rho_list[[d]] <- tibble(
      admin1 = provinces[province_idx[d]],
      admin2 = admin2_names_prov_combined[d],
      rho_median = model_values[1],
      rho_lo = model_values[2],
      rho_up = model_values[3]
    )
  }

  bind_rows(rho_list)
}

#' Extract gamma (relative reporting) posterior for synthetic data
#'
#' @param data_input Stan data list
#' @param model_output Model output with summary statistics
#' @param provinces Vector of province IDs
#' @return Tibble with gamma estimates by district
gamma_extract_scenario <- function(data_input, model_output, provinces) {
  nD_total <- data_input$nD_total
  nP <- data_input$nP
  province_idx <- data_input$province_idx

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- synthetic_data_complete$district_structure %>%
      filter(province_id == provinces[p]) %>%
      pull(district_id)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  gamma_list <- list()
  for (d in 1:nD_total) {
    model_values <- model_output$summary %>%
      filter(variable == paste0("gamma[", d, "]")) %>%
      dplyr::select(median, q5, q95) %>%
      as.numeric()

    gamma_list[[d]] <- tibble(
      admin1 = provinces[province_idx[d]],
      admin2 = admin2_names_prov_combined[d],
      gamma_median = model_values[1],
      gamma_lo = model_values[2],
      gamma_up = model_values[3]
    )
  }

  bind_rows(gamma_list)
}

#' Extract FOI posterior samples for synthetic data
#'
#' Extracts individual posterior samples (not summaries) for FOI.
#' Useful for derived quantities like seroprevalence simulation.
#'
#' @param data_input Stan data list
#' @param model_output_draws Posterior draws array from cmdstanr
#' @param samples_idx Indices of samples to extract
#' @param provinces Vector of province IDs
#' @param years_prov Vector of years in the study period
#' @return Tibble with individual posterior samples for each district-year
lam_t_extract_posterior_samples_scenario <- function(data_input, model_output_draws,
                                                     samples_idx, provinces, years_prov) {
  nD_total <- data_input$nD_total
  nT_total <- data_input$nT_total
  province_idx <- data_input$province_idx
  nP <- data_input$nP

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- synthetic_data_complete$district_structure %>%
      filter(province_id == provinces[p]) %>%
      pull(district_id)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  lam_t_list <- list()
  for (d in 1:nD_total) {
    lam_t_list[[d]] <- list()
    for (t in 1:nT_total) {
      variable_name <- paste0("lam_t[", d, ",", t, "]")
      model_values <- as.vector(model_output_draws[, , variable_name])[samples_idx]
      lam_t_list[[d]][[t]] <- tibble(
        admin1 = provinces[province_idx[d]],
        admin2 = admin2_names_prov_combined[d],
        year = years_prov[t],
        samples_no = 1:length(samples_idx),
        FOI_per_serotype = model_values
      )
    }
  }

  bind_rows(lam_t_list)
}

#' Extract historical FOI posterior samples for synthetic data
#'
#' @param data_input Stan data list
#' @param model_output_draws Posterior draws array from cmdstanr
#' @param samples_idx Indices of samples to extract
#' @param provinces Vector of province IDs
#' @param years_recent_prov Vector of years for recent historical period
#' @param years_constant_prov Vector of years for constant historical period
#' @return Tibble with individual posterior samples for historical FOI
lam_H_extract_posterior_samples_scenario <- function(data_input, model_output_draws,
                                                     samples_idx, provinces,
                                                     years_recent_prov, years_constant_prov) {
  nD_total <- data_input$nD_total
  province_idx <- data_input$province_idx
  nP <- data_input$nP

  admin2_names_prov_list <- list()
  for (p in 1:nP) {
    admin2_names_prov_list[[p]] <- synthetic_data_complete$district_structure %>%
      filter(province_id == provinces[p]) %>%
      pull(district_id)
  }
  admin2_names_prov_combined <- unlist(admin2_names_prov_list)

  lam_H_recent_list <- list()
  for (d in 1:nD_total) {
    lam_H_recent_list[[d]] <- list()
    for (t in 1:10) {
      variable_name <- paste0("lam_H_recent[", d, ",", t, "]")
      model_values <- as.vector(model_output_draws[, , variable_name])[samples_idx]
      lam_H_recent_list[[d]][[t]] <- tibble(
        admin1 = provinces[province_idx[d]],
        admin2 = admin2_names_prov_combined[d],
        year = years_recent_prov[t],
        samples_no = 1:length(samples_idx),
        FOI_per_serotype = model_values
      )
    }
  }
  lam_H_recent_df <- bind_rows(lam_H_recent_list)

  lam_H_constant_list <- list()
  for (d in 1:nD_total) {
    model_values <- as.vector(model_output_draws[, , "lam_H_constant"])[samples_idx]

    lam_H_constant_list[[d]] <- tibble(
      admin1 = provinces[province_idx[d]],
      admin2 = admin2_names_prov_combined[d],
      year = rep(years_constant_prov, each = length(samples_idx)),
      samples_no = rep(1:length(samples_idx), length(years_constant_prov)),
      FOI_per_serotype = rep(model_values, length(years_constant_prov))
    )
  }
  lam_H_constant_df <- bind_rows(lam_H_constant_list)

  bind_rows(lam_H_recent_df, lam_H_constant_df) %>% arrange(year)
}

#==============================================================================
# 5. SEROPREVALENCE SIMULATION FUNCTIONS
#==============================================================================

#' Simulate seroprevalence from historical FOI
#'
#' Simulates age-specific seroprevalence using the catalytic model
#' with historical FOI estimates (from O'Driscoll et al. formulation).
#'
#' @param foi Vector of per-serotype FOI values (most recent first)
#' @return Vector of seroprevalence by age
simseroprev_hist <- function(foi) {
  susc <- mono <- vector()

  for (i in 1:100) {
    if (i > length(foi)) {
      sum_foi <- sum(foi[1:length(foi)]) / 4
    } else {
      sum_foi <- sum(foi[1:i]) / 4
    }
    susc[i] <- exp(-4 * sum_foi)
    mono[i] <- 4 * exp(-3 * sum_foi) * (1 - exp(-sum_foi))
  }

  seroprev <- 1 - as.numeric(susc)
  return(seroprev[1:length(foi)])
}

#' Generate seroprevalence estimates from posterior samples
#'
#' Generates seroprevalence predictions with uncertainty from posterior
#' FOI samples for a specific survey year and age groups.
#'
#' @param posterior_samples Posterior draws array
#' @param survey_year Year of the survey
#' @param age_lower Vector of lower age bounds for age groups
#' @param age_upper Vector of upper age bounds for age groups
#' @param seed Random seed for reproducibility
#' @param year_surv_data Vector of years in surveillance data
#' @param year_recent Vector of years in recent historical period
#' @param district_idx District index for extraction
#' @return List with seroprevalence by age group and by single year of age
generate_seroprev <- function(posterior_samples, survey_year, age_lower, age_upper,
                              seed = 12345, year_surv_data, year_recent, district_idx) {
  n_samples <- 500
  sample_index <- sample(1:4000, n_samples)
  year_oldest <- survey_year - max(age_upper) + 1
  year_to_extract <- survey_year:year_oldest
  age_to_extract <- 1:max(age_upper)

  if (max(year_to_extract) < min(year_surv_data)) {
    lam_t_idx <- NA
  } else {
    lam_t_idx <- rev(which(year_surv_data %in% year_surv_data[year_surv_data <= survey_year]))
  }

  lam_H_recent_idx <- which(year_recent %in% year_to_extract)

  if (sum(year_to_extract < min(year_recent)) > 0) {
    lam_H_constant_rep <- sum(year_to_extract < min(year_recent))
  } else {
    lam_H_constant_rep <- 0
  }

  if (sum(is.na(lam_t_idx))) {
    lam_t_samples <- NULL
  } else {
    n_lam_t <- length(lam_t_idx)
    lam_t_samples <- matrix(NA, nrow = n_samples, ncol = n_lam_t)
    for (i in seq_len(n_lam_t)) {
      param_name <- paste0("lam_t[", district_idx, ",", i, "]")
      lam_t_samples[, i] <- as.vector(posterior_samples[, , param_name])[sample_index] * 4
    }
  }

  if (identical(lam_H_recent_idx, integer(0))) {
    lam_H_recent_samples <- NULL
  } else {
    n_lam_H_recent <- length(lam_H_recent_idx)
    lam_H_recent_samples <- matrix(NA, nrow = n_samples, ncol = n_lam_H_recent)
    for (i in seq_len(n_lam_H_recent)) {
      param_name <- paste0("lam_H_recent[", district_idx, ",", i, "]")
      lam_H_recent_samples[, i] <- as.vector(posterior_samples[, , param_name])[sample_index] * 4
    }
  }

  if (lam_H_constant_rep == 0) {
    lam_H_constant_samples <- NULL
  } else {
    lam_H_constant_samples <- matrix(NA, nrow = n_samples, ncol = lam_H_constant_rep)
    for (i in seq_len(lam_H_constant_rep)) {
      param_name <- "lam_H_constant"
      lam_H_constant_samples[, i] <- as.vector(posterior_samples[, , param_name])[sample_index] * 4
    }
  }

  foi_samples <- cbind(lam_t_samples, lam_H_recent_samples, lam_H_constant_samples)

  seroprev_estim_byage <- matrix(NA, nrow = n_samples, ncol = length(age_to_extract))
  for (j in seq_len(n_samples)) {
    seroprev_estim_byage[j, ] <- simseroprev_hist(foi_samples[j, ])
  }

  seroprev_estim_byagegroup <- matrix(NA, nrow = n_samples, ncol = length(age_lower))
  for (i in seq_len(length(age_lower))) {
    seroprev_estim_byage_subset <- seroprev_estim_byage[, age_lower[i]:age_upper[i]]
    if (is.vector(seroprev_estim_byage_subset)) {
      seroprev_estim_byagegroup[, i] <- seroprev_estim_byage_subset
    } else {
      seroprev_estim_byagegroup[, i] <- rowMeans(seroprev_estim_byage_subset)
    }
  }

  seroprev_estim_byagegroup_summary_list <- list()
  for (i in seq_len(length(age_lower))) {
    seroprev_estim_byagegroup_summary_list[[i]] <-
      tibble(
        district_idx = district_idx,
        age_lo = age_lower[i],
        age_up = age_upper[i],
        age_mid = (age_lower[i] + age_upper[i]) / 2,
        seroprev_median = median(seroprev_estim_byagegroup[, i]),
        seroprev_lo = quantile(seroprev_estim_byagegroup[, i], probs = 0.05),
        seroprev_up = quantile(seroprev_estim_byagegroup[, i], probs = 0.95)
      )
  }
  seroprev_estim_byagegroup_summary <- bind_rows(seroprev_estim_byagegroup_summary_list)

  seroprev_estim_byage_summary_list <- list()
  for (i in seq_len(length(age_to_extract))) {
    seroprev_estim_byage_summary_list[[i]] <-
      tibble(
        district_idx = district_idx,
        age = age_to_extract[i],
        seroprev_median = median(seroprev_estim_byage[, i]),
        seroprev_lo = quantile(seroprev_estim_byage[, i], probs = 0.05),
        seroprev_up = quantile(seroprev_estim_byage[, i], probs = 0.95)
      )
  }
  seroprev_estim_byage_summary <- bind_rows(seroprev_estim_byage_summary_list)

  return(list(
    seroprev_byagegroup = seroprev_estim_byagegroup_summary,
    seroprev_byage = seroprev_estim_byage_summary
  ))
}

#' Simulate seroprevalence by single year of age
#'
#' Uses the catalytic model to compute seroprevalence for each age
#' based on cumulative FOI exposure since birth.
#'
#' @param foi_vector Vector of per-serotype FOI values
#' @param year_vector Vector of corresponding years
#' @param age_range Age range to simulate (default: 0:99)
#' @param n_serotypes Number of serotypes (default: 4)
#' @return Tibble with seroprevalence by year and age
simulate_seroprev_byage <- function(foi_vector,
                                    year_vector,
                                    age_range = 0:99,
                                    n_serotypes = 4) {
  if (length(foi_vector) != length(year_vector)) {
    stop("foi_vector and year_vector must have the same length")
  }

  ord <- order(year_vector)
  foi_vector <- foi_vector[ord]
  year_vector <- year_vector[ord]

  results <- tibble()

  for (t in seq_along(year_vector)) {
    current_year <- year_vector[t]

    for (age in age_range) {
      birth_year <- current_year - age
      exposure_years <- year_vector >= birth_year & year_vector <= current_year
      cumulative_foi <- sum(foi_vector[exposure_years])
      prob_susceptible <- exp(-n_serotypes * cumulative_foi)
      seroprevalence <- 1 - prob_susceptible

      results <- bind_rows(
        results,
        tibble(
          year = current_year,
          age = age,
          seroprevalence = seroprevalence,
          susceptible = prob_susceptible
        )
      )
    }
  }

  return(results)
}

#' Simulate seroprevalence from posterior FOI samples
#'
#' Generates seroprevalence predictions with full uncertainty propagation
#' from posterior FOI samples across all ages and years.
#'
#' @param foi_posterior_df Tibble with columns: year, samples_no, FOI_per_serotype
#' @param age_range Age range to simulate (default: 0:99)
#' @param n_serotypes Number of serotypes (default: 4)
#' @param credible_interval Width of credible interval (default: 0.95)
#' @return Tibble with seroprevalence summaries by year and age
simulate_seroprev_posterior <- function(foi_posterior_df,
                                        age_range = 0:99,
                                        n_serotypes = 4,
                                        credible_interval = 0.95) {
  required_cols <- c("year", "samples_no", "FOI_per_serotype")
  if (!all(required_cols %in% names(foi_posterior_df))) {
    stop(paste(
      "foi_posterior_df must contain columns:",
      paste(required_cols, collapse = ", ")
    ))
  }

  unique_samples <- unique(foi_posterior_df$samples_no)
  n_samples <- length(unique_samples)

  message(paste("Running simulation for", n_samples, "posterior samples..."))

  all_results <- tibble()

  for (sample_id in unique_samples) {
    sample_data <- foi_posterior_df %>%
      filter(samples_no == sample_id) %>%
      arrange(year)

    foi_vector <- sample_data$FOI_per_serotype
    year_vector <- sample_data$year

    sample_results <- simulate_seroprev_byage(
      foi_vector = foi_vector,
      year_vector = year_vector,
      age_range = age_range,
      n_serotypes = n_serotypes
    )

    sample_results <- sample_results %>%
      mutate(samples_no = sample_id)

    all_results <- bind_rows(all_results, sample_results)
  }

  lower_q <- (1 - credible_interval) / 2
  upper_q <- 1 - lower_q

  summary_results <- all_results %>%
    group_by(year, age) %>%
    summarise(
      seroprevalence_median = median(seroprevalence),
      seroprevalence_lower = quantile(seroprevalence, lower_q),
      seroprevalence_upper = quantile(seroprevalence, upper_q),
      susceptible_median = median(susceptible),
      susceptible_lower = quantile(susceptible, lower_q),
      susceptible_upper = quantile(susceptible, upper_q),
      n_samples = n(),
      .groups = "drop"
    )

  return(summary_results)
}

#==============================================================================
# 6. VALIDATION FUNCTIONS
#==============================================================================

#' Validate FOI and reporting rate parameter recovery
#'
#' Calculates bias, RMSE, and coverage for FOI and reporting rate
#' parameter recovery from synthetic data experiments.
#'
#' @param model_draws Posterior draws from cmdstanr
#' @param scenario_name Name of the scenario for labeling
#' @return List with foi_summary, rho_summary, foi_rmse, rho_rmse tibbles
validation_foi_reporting <- function(model_draws, scenario_name) {
  # FOI validation
  lam_t_posterior_median <- as_draws_df(model_draws) %>%
    select(starts_with("lam_t")) %>%
    pivot_longer(
      cols = everything(),
      names_to = "param",
      values_to = "posterior_sample"
    ) %>%
    mutate(
      param_clean = str_remove(param, "lam_t"),
      param_clean = str_remove_all(param_clean, "[\\[\\]\\.]")
    ) %>%
    separate(param_clean,
      into = c("district", "year"),
      sep = ",",
      remove = FALSE
    ) %>%
    mutate(
      district = as.integer(district),
      year = as.integer(year)
    ) %>%
    select(district, year, posterior_sample) %>%
    group_by(district, year) %>%
    summarise(
      posterior_median = median(posterior_sample),
      posterior_lower = quantile(posterior_sample, 0.025),
      posterior_upper = quantile(posterior_sample, 0.975),
      .groups = "drop"
    )

  foi_validation <- lam_t_posterior_median %>%
    rename(year_idx = year, district_id = district) %>%
    left_join(
      synthetic_data_complete$true_params$district_foi %>%
        dplyr::select(province_id, district_id, year_idx, year, true_value = lam_t)
    ) %>%
    mutate(
      bias = posterior_median - true_value,
      abs_bias = abs(bias),
      squared_error = bias^2,
      ci_contains_true = (posterior_lower <= true_value) & (true_value <= posterior_upper)
    )

  foi_summary <- foi_validation %>%
    group_by(province_id) %>%
    summarise(
      n_parameters = n(),
      median_bias = median(bias),
      mean_bias = mean(bias),
      sd_bias = sd(bias),
      median_abs_bias = median(abs_bias),
      mean_abs_bias = mean(abs_bias),
      rmse = sqrt(mean(squared_error)),
      coverage_95_ci = mean(ci_contains_true, na.rm = TRUE) * 100,
      .groups = "drop"
    ) %>%
    mutate(scenario = scenario_name)

  foi_rmse <- foi_validation %>%
    summarise(
      n_parameters = n(),
      rmse = sqrt(mean(squared_error)),
      .groups = "drop"
    )

  # Reporting rate validation
  rho_posterior_median <- as_draws_df(model_draws) %>%
    select(starts_with("rho[") | starts_with("rho.")) %>%
    pivot_longer(
      cols = everything(),
      names_to = "param",
      values_to = "posterior_sample"
    ) %>%
    mutate(
      param_clean = str_remove(param, "rho"),
      param_clean = str_remove_all(param_clean, "[\\[\\],\\.]"),
      district_id = as.integer(param_clean)
    ) %>%
    select(district_id, posterior_sample) %>%
    group_by(district_id) %>%
    summarise(
      posterior_median = median(posterior_sample),
      posterior_lower = quantile(posterior_sample, 0.025),
      posterior_upper = quantile(posterior_sample, 0.975),
      posterior_sd = sd(posterior_sample),
      .groups = "drop"
    )

  rho_validation <- rho_posterior_median %>%
    left_join(
      synthetic_data_complete$true_params$reporting_params %>%
        rename(true_value = rho) %>%
        dplyr::select(-gamma),
      by = "district_id"
    ) %>%
    mutate(
      bias = posterior_median - true_value,
      abs_bias = abs(bias),
      squared_error = bias^2,
      relative_error = bias / true_value,
      abs_relative_error = abs(relative_error),
      ci_contains_true = (posterior_lower <= true_value) & (true_value <= posterior_upper)
    )

  rho_summary <- rho_validation %>%
    group_by(province_id) %>%
    summarise(
      n_parameters = n(),
      median_bias = median(bias),
      mean_bias = mean(bias),
      sd_bias = sd(bias),
      median_abs_bias = median(abs_bias),
      mean_abs_bias = mean(abs_bias),
      rmse = sqrt(mean(squared_error)),
      median_relative_error = median(relative_error),
      mean_abs_relative_error = mean(abs_relative_error),
      coverage_95_ci = mean(ci_contains_true, na.rm = TRUE) * 100,
      .groups = "drop"
    ) %>%
    mutate(scenario = scenario_name)

  rho_rmse <- rho_validation %>%
    summarise(
      n_parameters = n(),
      rmse = sqrt(mean(squared_error)),
      .groups = "drop"
    )

  return(list(
    foi_summary = foi_summary,
    rho_summary = rho_summary,
    foi_rmse = foi_rmse,
    rho_rmse = rho_rmse
  ))
}

#==============================================================================
# 7. UTILITY FUNCTIONS
#==============================================================================

#' Logit transformation
#'
#' Converts a probability to log-odds scale.
#'
#' @param p Probability value (0 < p < 1)
#' @return Log-odds value
logit <- function(p) {
  log(p / (1 - p))
}
