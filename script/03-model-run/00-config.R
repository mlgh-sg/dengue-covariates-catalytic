#==============================================================================
# MODEL RUN CONFIGURATION
# Shared settings and helper function for all model fitting scripts
#==============================================================================

library(cmdstanr)

# Set parallel cores
options(mc.cores = 4)

#------------------------------------------------------------------------------
# PATHS
#------------------------------------------------------------------------------

MODEL_FILE <- "model/bayesian-hierarchical-catalytic-model-covariates.stan"

#------------------------------------------------------------------------------
# SAMPLING PARAMETERS
#------------------------------------------------------------------------------

SAMPLING_PARAMS <- list(
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 2000,
  iter_sampling = 2000,
  refresh = 200,
  adapt_delta = 0.95,
  max_treedepth = 12
)

#------------------------------------------------------------------------------
# HELPER FUNCTION
#------------------------------------------------------------------------------

#' Fit Stan model and save results
#'
#' @param data_path Path to Stan data RDS file
#' @param output_path Path to save output RDS file
#' @param model Compiled cmdstan model (if NULL, compiles from MODEL_FILE)
#' @return Invisibly returns the output list
fit_model <- function(data_path, output_path, model = NULL) {


  # Compile model if not provided
  if (is.null(model)) {
    cat("Compiling Stan model...\n")
    model <- cmdstan_model(MODEL_FILE)
    cat("Model compiled.\n\n")
  }

  # Load data
  cat("Loading data:", basename(data_path), "\n")
  data_list <- readRDS(data_path)
  cat("  Provinces:", data_list$nP, "\n")
  cat("  Districts:", data_list$nD_total, "\n")
  cat("  Years:", data_list$nT_total, "\n")
  if (!is.null(data_list$n_surveys)) {
    cat("  Seroprevalence surveys:", data_list$n_surveys, "\n")
  }
  cat("\n")

  # Sample
  cat("Sampling posterior...\n")
  stanfit <- model$sample(
    data = data_list,
    chains = SAMPLING_PARAMS$chains,
    parallel_chains = SAMPLING_PARAMS$parallel_chains,
    iter_warmup = SAMPLING_PARAMS$iter_warmup,
    iter_sampling = SAMPLING_PARAMS$iter_sampling,
    refresh = SAMPLING_PARAMS$refresh,
    adapt_delta = SAMPLING_PARAMS$adapt_delta,
    max_treedepth = SAMPLING_PARAMS$max_treedepth
  )

  # Extract results
  cat("Extracting results...\n")
  output_list <- list(
    draws = stanfit$draws(),
    summary = stanfit$summary(),
    diagnostics = stanfit$diagnostic_summary(),
    metadata = stanfit$metadata(),
    model_code = stanfit$code()
  )

  # Save
  saveRDS(output_list, output_path)
  cat("Saved to:", output_path, "\n\n")

  # Print diagnostics
  cat("Diagnostics:\n")
  print(stanfit$diagnostic_summary())
  cat("\n")

  invisible(output_list)
}
