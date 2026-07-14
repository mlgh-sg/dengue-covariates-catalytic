#==============================================================================
# REAL DATA: Covariates only (covariates + no seroprevalence)
#==============================================================================

source("script/03-model-run/00-config.R")

fit_model(
  data_path = "data/stan/real/stan_data_hierarchical_covariates_all_java_bali_noseroprevalence.rds",
  output_path = "output/fits/real/fit_proper_model_covariates_java_bali_noseroprevalence.rds"
)
