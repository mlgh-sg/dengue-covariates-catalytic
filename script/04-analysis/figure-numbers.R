#==============================================================================
# FIGURE AND TABLE NUMBERS — single source of truth
#==============================================================================
#
# Every analysis script saves its outputs through save_fig() / save_table()
# using a short KEY (e.g. "prior_sensitivity_check"). The number shown in the
# file name (fig3_, figS13_, tableS1_) is looked up here, so renumbering the
# manuscript only requires editing the vectors below.
#
# Output file names: <prefix><number>_<key>.<ext>
#   main figures:          figures/main/fig<N>_<key>.pdf / .png
#   supplementary figures: figures/supplementary/figS<N>_<key>.pdf / .png
#   supplementary tables:  output/tables/tableS<N>_<key>.csv
#
# Usage (from the project root):
#   source("script/04-analysis/figure-numbers.R")
#   save_fig(p, "prior_sensitivity_check", width = 17.8, height = 14)
#
#==============================================================================

# Main manuscript figures (key -> number)
MAIN_FIGURES <- c(
  parameter_recovery          = 1,   # synthetic validation (het10)
  temporal_validation         = 2,   # synthetic validation (het10)
  study_overview              = 3,   # real data
  fundamental_estimates       = 4,
  foi_patterns                = 5,
  reporting_rate              = 6,
  seroprevalence              = 7,
  prioritisation_misalignment = 8
)

# Supplementary figures (key -> number)
# Numbered in order of first citation in the manuscript.
SUPP_FIGURES <- c(
  het_level_comparison                = 1,   # synthetic: het10 vs het50/90 (Results, synthetic)
  cri_width_analysis                  = 2,   # synthetic, no sero (het10)
  parameter_recovery_sero2014         = 3,   # synthetic, sero2014 (het10)
  sero_covariate_recovery_sero2014    = 4,
  parameter_recovery_sero2019         = 5,   # synthetic, sero2019 (het10)
  sero_covariate_recovery_sero2019    = 6,
  sero_comparison                     = 7,   # no sero vs 2014 vs 2019 (het10)
  noise_covariate_robustness          = 8,   # synthetic, noise covariate (het10)
  somecov_rmse_coverage               = 9,   # synthetic, partial covariates (het10)
  somecov_foi_rho_correlation         = 10,
  somecov_coef_recovery               = 11,
  sero_sites_2014                     = 12,  # real: age curves at the 22 fitted 2014 sites (with Fig 7A)
  prioritisation_misalignment_lenient = 13,  # real: lenient prioritisation (with Fig 8)
  sero_calibration_models             = 14,  # real: Fig 7A/B across the 4 models (model comparison)
  foi_upper_bound_check               = 15,  # real (Methods, FOI specification)
  prior_sensitivity_check             = 16   # real (Methods, AR(2) and reporting rate priors)
)

# Supplementary tables (key -> number)
SUPP_TABLES <- c(
  loo_comparison_cases     = 1,   # real: LOO comparison (Results, model comparison)
  sampler_diagnostics_real = 2    # real: MCMC diagnostics (Methods, computational implementation)
)

#------------------------------------------------------------------------------
# Helpers
#------------------------------------------------------------------------------

#' Build the output path stem for a figure key
#'
#' @param key Figure key (a name in MAIN_FIGURES or SUPP_FIGURES)
#' @return Path without extension, e.g. "figures/supplementary/figS13_prior_sensitivity_check"
fig_stem <- function(key) {
  if (key %in% names(MAIN_FIGURES)) {
    file.path("figures/main", paste0("fig", MAIN_FIGURES[[key]], "_", key))
  } else if (key %in% names(SUPP_FIGURES)) {
    file.path("figures/supplementary", paste0("figS", SUPP_FIGURES[[key]], "_", key))
  } else {
    stop("Unknown figure key '", key, "'. Add it to script/04-analysis/figure-numbers.R")
  }
}

#' Save a figure as PDF (dpi 300) and PNG (dpi 600) under its numbered name
#'
#' @param plot   ggplot / patchwork object
#' @param key    Figure key (see MAIN_FIGURES / SUPP_FIGURES)
#' @param width  Width in cm (Science Advances double column = 17.8)
#' @param height Height in cm
#' @param out_dir Optional folder overriding figures/main or figures/supplementary
#'                (e.g. figures/het-validation/het25 for sensitivity runs); the
#'                numbered file name is kept
#' @return Invisibly, the path stem used
save_fig <- function(plot, key, width = 17.8, height, out_dir = NULL, ...) {
  stem <- fig_stem(key)
  if (!is.null(out_dir)) stem <- file.path(out_dir, basename(stem))
  dir.create(dirname(stem), showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(paste0(stem, ".pdf"), plot, width = width, height = height,
                  dpi = 300, units = "cm", ...)
  ggplot2::ggsave(paste0(stem, ".png"), plot, width = width, height = height,
                  dpi = 600, units = "cm", ...)
  invisible(stem)
}

#' Save a supplementary table as CSV under its numbered name
#'
#' @param df  Data frame to write
#' @param key Table key (see SUPP_TABLES)
#' @return Invisibly, the file path
save_table <- function(df, key) {
  if (!key %in% names(SUPP_TABLES)) {
    stop("Unknown table key '", key, "'. Add it to script/04-analysis/figure-numbers.R")
  }
  path <- file.path("output/tables", paste0("tableS", SUPP_TABLES[[key]], "_", key, ".csv"))
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(df, path, row.names = FALSE)
  invisible(path)
}
