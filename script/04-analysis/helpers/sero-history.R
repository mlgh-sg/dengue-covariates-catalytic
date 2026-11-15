#==============================================================================
# SEROPREVALENCE FROM POSTERIOR DRAWS — shared history reconstruction
#==============================================================================
#
# One implementation of "cumulative FOI → seroprevalence" for every analysis
# script (real and synthetic). Replaces the per-script loops that read the
# shared lam_H_constant and used a random subset of 500 draws.
#
# FOI eras (per-serotype FOI; seroprevalence = 1 - exp(-4 * cumulative FOI)):
#   surveillance years (first_year .. last_year)  -> lam_t[d, t]
#   10 years before the data (first_year-10 .. first_year-1)
#                                                  -> lam_H_recent[d, k], k = first_year - year
#   earlier years                                  -> lam_H_constant_d[d]
#                                                     (falls back to the shared lam_H_constant
#                                                      if a fit has no district-specific values)
#
# Survey timing — ONE convention everywhere (Stan model, synthetic generator, CLAUDE.md):
#   a survey in year Y happens at the START of year Y; age A = Y - birth year;
#   exposure years are Y-A .. Y-1.
#   "End of year Y" (e.g. the policy target "sero9 at the end of 2024", or the
#   synthetic Fig 2A x-axis 2016-2024) is the same as survey year Y + 1:
#   use end_of_year(Y). For age 9 at the end of 2024: exposure 2016-2024.
#
# All functions use ALL posterior draws, so results are deterministic.
#
# Provides:
#   extract_foi_history()   — pull lam_t / lam_H_recent / constant era into arrays (once per fit)
#   exposure_years()        — calendar years of exposure for an age at a survey year
#   end_of_year()           — survey year equivalent to the end of calendar year Y (Y + 1)
#   foi_draws_year()        — FOI draws for one district and one calendar year
#   seroprev_draws()        — seroprevalence draws for one district, survey year and age
#   seroprev_draws_age_band() — same, averaged over a survey age band
#   summarise_vec()         — median / q5 / q95 of a draw vector (90% CrI)
#   predict_survey_seroprev() — predicted seroprevalence (90% CrI) for every survey age group
#   predict_heldout_curves()  — predicted single-age curves for the held-out surveys
#
# Usage:
#   source("script/04-analysis/helpers/sero-history.R")
#   hist <- extract_foi_history(fit$draws, nD = stan_data$nD_total)
#   s    <- seroprev_draws(hist, d = 3, survey_year = end_of_year(2024), age = 9)
#   summarise_vec(s)
#
#==============================================================================

library(posterior)

#' Extract the FOI history from posterior draws into arrays
#'
#' @param draws      draws object from a fit (fit$draws)
#' @param nD         Number of districts (stan_data$nD_total)
#' @param years_data Surveillance years covered by lam_t (default 2016:2024)
#' @param n_recent   Number of district-specific history years (lam_H_recent; default 10)
#' @return List with
#'   lam_t     [draws × nD × nT] array,
#'   lam_H_recent [draws × nD × n_recent] array (k = 1 is the year before the data),
#'   lam_const [draws × nD] matrix (constant era),
#'   const_source ("lam_H_constant_d" or "lam_H_constant"), years_data, n_recent
extract_foi_history <- function(draws, nD, years_data = 2016:2024, n_recent = 10) {
  nT <- length(years_data)

  # Constant era: district-specific lam_H_constant_d if present, else the shared lam_H_constant
  has_const_d  <- any(grepl("^lam_H_constant_d\\[", variables(draws)))
  const_source <- if (has_const_d) "lam_H_constant_d" else "lam_H_constant"
  if (!has_const_d) {
    message("extract_foi_history(): no lam_H_constant_d in this fit; ",
            "using the shared lam_H_constant for the constant era")
  }

  mat <- as_draws_matrix(subset_draws(
    draws, variable = c("lam_t", "lam_H_recent", const_source)
  ))
  n_draws <- nrow(mat)

  # Column names in order d fastest, then t, so the array fills as [draw, d, t]
  lam_t_cols <- sprintf("lam_t[%d,%d]", rep(seq_len(nD), nT), rep(seq_len(nT), each = nD))
  rec_cols   <- sprintf("lam_H_recent[%d,%d]",
                        rep(seq_len(nD), n_recent), rep(seq_len(n_recent), each = nD))

  lam_t     <- array(unclass(mat[, lam_t_cols]), dim = c(n_draws, nD, nT))
  lam_H_rec <- array(unclass(mat[, rec_cols]),   dim = c(n_draws, nD, n_recent))

  lam_const <- if (has_const_d) {
    unclass(mat[, sprintf("lam_H_constant_d[%d]", seq_len(nD)), drop = FALSE])
  } else {
    matrix(as.vector(mat[, "lam_H_constant"]), nrow = n_draws, ncol = nD)
  }
  dim(lam_const) <- c(n_draws, nD)

  list(lam_t = lam_t, lam_H_recent = lam_H_rec, lam_const = lam_const,
       const_source = const_source, years_data = years_data, n_recent = n_recent)
}

#' Calendar years of exposure for a given age at a given survey year
#'
#' Survey at the start of `survey_year`: exposure years survey_year-age .. survey_year-1.
#'
#' @param survey_year Survey (or target) year
#' @param age         Age in completed years (>= 1)
#' @return Integer vector of length `age`
exposure_years <- function(survey_year, age) {
  (survey_year - age):(survey_year - 1)
}

#' Survey year equivalent to the end of calendar year Y
#'
#' @param year Calendar year (e.g. 2024 for "end of 2024")
#' @return year + 1
end_of_year <- function(year) year + 1

#' FOI draws for one district in one calendar year
#'
#' @param hist Output of extract_foi_history()
#' @param d    District index
#' @param year Calendar year
#' @return Numeric vector of FOI draws (per serotype)
foi_draws_year <- function(hist, d, year) {
  first_year <- min(hist$years_data)
  last_year  <- max(hist$years_data)
  if (year > last_year) {
    stop("foi_draws_year(): year ", year, " is after the last data year (", last_year, ")")
  }
  if (year >= first_year) {
    hist$lam_t[, d, year - first_year + 1]
  } else if (year >= first_year - hist$n_recent) {
    hist$lam_H_recent[, d, first_year - year]
  } else {
    hist$lam_const[, d]
  }
}

#' Seroprevalence draws for one district, survey year and age
#'
#' @param hist        Output of extract_foi_history()
#' @param d           District index
#' @param survey_year Survey year (start of year); use end_of_year(Y) for the end of Y
#' @param age         Age in completed years
#' @return Numeric vector of seroprevalence draws
seroprev_draws <- function(hist, d, survey_year, age) {
  yrs    <- exposure_years(survey_year, age)
  cum    <- Reduce(`+`, lapply(yrs, function(y) foi_draws_year(hist, d, y)))
  1 - exp(-4 * cum)
}

#' Seroprevalence draws averaged over an age group (survey age bands)
#'
#' Computes seroprevalence at each single age from ceiling(age_lo) to floor(age_up)
#' and averages them per draw (unweighted, as in the previous analysis). An age band
#' narrower than one year uses its rounded midpoint.
#'
#' @param hist        Output of extract_foi_history()
#' @param d           District index
#' @param survey_year Survey year (start of year)
#' @param age_lo      Lower age of the band
#' @param age_up      Upper age of the band
#' @return Numeric vector of seroprevalence draws
seroprev_draws_age_band <- function(hist, d, survey_year, age_lo, age_up) {
  ages <- seq(ceiling(age_lo), floor(age_up))
  if (length(ages) == 0) ages <- round((age_lo + age_up) / 2)
  Reduce(`+`, lapply(ages, function(a) seroprev_draws(hist, d, survey_year, a))) / length(ages)
}

#' Median and 90% CrI of a draw vector
#'
#' @param x Numeric vector of draws
#' @return One-row tibble: median, q5, q95
summarise_vec <- function(x) {
  q <- stats::quantile(x, c(0.5, 0.05, 0.95), names = FALSE)
  tibble::tibble(median = q[1], q5 = q[2], q95 = q[3])
}

#' Predicted seroprevalence for every observed survey age group
#'
#' Uses each survey's survey_year (model timing near the middle of fieldwork; see
#' load_sero_surveys()) and averages single-age predictions over the age band.
#'
#' @param hist         Output of extract_foi_history()
#' @param sero_surveys Survey age groups with district_idx, survey_year, age_lo, age_up
#'                     (load_sero_surveys())
#' @return sero_surveys with pred_median, pred_q5, pred_q95 added
predict_survey_seroprev <- function(hist, sero_surveys) {
  sero_surveys |>
    dplyr::mutate(pred = purrr::pmap(list(district_idx, survey_year, age_lo, age_up),
                                     function(d, y, lo, up) {
      summarise_vec(seroprev_draws_age_band(hist, d, y, lo, up))
    })) |>
    tidyr::unnest(pred) |>
    dplyr::rename(pred_median = median, pred_q5 = q5, pred_q95 = q95)
}

#' Predicted single-age seroprevalence curves for the held-out surveys
#'
#' One curve per survey over its observed age range (capped at max_age).
#'
#' @param hist             Output of extract_foi_history()
#' @param heldout_observed Held-out survey age groups (load_heldout_surveys())
#' @param max_age          Oldest age to predict (default 70; Denpasar adults)
#' @return Tibble: study_label, admin2, district_idx, year, survey_year, age,
#'         pred_median, pred_q5, pred_q95
predict_heldout_curves <- function(hist, heldout_observed, max_age = 70) {
  heldout_observed |>
    dplyr::group_by(study_label, admin2, district_idx, year, survey_year) |>
    dplyr::summarise(age_min = min(age_lo), age_max = min(max(age_up), max_age),
                     .groups = "drop") |>
    dplyr::arrange(admin2 == "KOTA DENPASAR", year) |>
    dplyr::mutate(curve = purrr::pmap(list(district_idx, survey_year, age_min, age_max),
                                      function(d, y, a0, a1) {
      purrr::map_dfr(seq(a0, a1),
                     ~ dplyr::mutate(summarise_vec(seroprev_draws(hist, d, y, .x)), age = .x))
    })) |>
    dplyr::select(study_label, admin2, district_idx, year, survey_year, curve) |>
    tidyr::unnest(curve) |>
    dplyr::rename(pred_median = median, pred_q5 = q5, pred_q95 = q95)
}
