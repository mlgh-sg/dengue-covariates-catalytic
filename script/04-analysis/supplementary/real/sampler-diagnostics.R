#==============================================================================
# TABLE S2: SAMPLER DIAGNOSTICS OF THE REAL-DATA FITS (Java-Bali)
#==============================================================================
#
# One row per fitted model (4 real-data scenarios) summarising MCMC convergence:
#   - max R-hat and min bulk / tail ESS over all saved quantities
#   - divergent transitions and max-treedepth hits (summed over chains)
#   - E-BFMI per chain (min and range across the 4 chains)
#
# Values are read from the summary and diagnostic_summary() saved by fit_model()
# in script/03-model-run/00-config.R; nothing is recomputed from the draws.
#
# INPUTS:  output/fits/real/fit_proper_model_*_java_bali_*.rds
# OUTPUTS: output/tables/tableS2_sampler_diagnostics_real.csv (all columns)
#          output/tables/tableS2_sampler_diagnostics_real_manuscript.csv (essential columns, formatted)
#==============================================================================

library(tidyverse)
source("script/04-analysis/figure-numbers.R")

# Real-data model scenarios (file suffix -> label), in manuscript order
real_models <- c(
  covariates_java_bali_seroprevalence     = "Full model",
  nocovariates_java_bali_seroprevalence   = "Seroprevalence only",
  covariates_java_bali_noseroprevalence   = "Covariates only",
  nocovariates_java_bali_noseroprevalence = "Case data only"
)

#' Summarise convergence diagnostics for one saved fit
#'
#' @param suffix File suffix of the fit in output/fits/real/
#' @param label  Model label used in the output table
#' @return One-row tibble of diagnostics
summarise_fit_diagnostics <- function(suffix, label) {
  fit  <- readRDS(file.path("output/fits/real", paste0("fit_proper_model_", suffix, ".rds")))
  summ <- fit$summary
  diag <- fit$diagnostics
  ebfmi <- diag$ebfmi

  out <- tibble(
    model              = label,
    max_rhat           = max(summ$rhat, na.rm = TRUE),
    n_rhat_above_1.01  = sum(summ$rhat > 1.01, na.rm = TRUE),
    min_ess_bulk       = min(summ$ess_bulk, na.rm = TRUE),
    min_ess_tail       = min(summ$ess_tail, na.rm = TRUE),
    n_divergent        = sum(diag$num_divergent),
    n_max_treedepth    = sum(diag$num_max_treedepth),
    ebfmi_min          = min(ebfmi),
    ebfmi_max          = max(ebfmi),
    n_chains_ebfmi_0.3 = sum(ebfmi < 0.3)
  )
  rm(fit); gc()
  out
}

diagnostics_table <- imap_dfr(real_models, ~ summarise_fit_diagnostics(.y, .x))

diagnostics_path <- save_table(diagnostics_table, "sampler_diagnostics_real")
print(diagnostics_table, width = Inf)

# Manuscript version of Table S2: essential columns only, formatted for pasting.
# Model names follow Table S1 / Fig S14 (Seroprevalence only = No covariates,
# Covariates only = No seroprevalence).
diagnostics_manuscript <- diagnostics_table %>%
  transmute(
    Model                          = recode(model,
                                            "Seroprevalence only" = "No covariates",
                                            "Covariates only"     = "No seroprevalence"),
    `Max R̂`                        = sprintf("%.3f", max_rhat),
    `Min bulk ESS`                 = sprintf("%.0f", min_ess_bulk),
    `Min tail ESS`                 = sprintf("%.0f", min_ess_tail),
    `Divergent transitions`        = n_divergent,
    `E-BFMI (range across chains)` = sprintf("%.2f–%.2f", ebfmi_min, ebfmi_max)
  )
write_csv(diagnostics_manuscript, sub("\\.csv$", "_manuscript.csv", diagnostics_path))
print(diagnostics_manuscript, width = Inf)
