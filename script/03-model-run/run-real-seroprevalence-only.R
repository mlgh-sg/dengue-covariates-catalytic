#==============================================================================
# REAL DATA: Seroprevalence only (no covariates + seroprevalence)
#==============================================================================

source("script/03-model-run/00-config.R")

fit_model(
  data_path = "data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_seroprevalence.rds",
  output_path = "output/fits/real/fit_proper_model_nocovariates_java_bali_seroprevalence.rds"
)
