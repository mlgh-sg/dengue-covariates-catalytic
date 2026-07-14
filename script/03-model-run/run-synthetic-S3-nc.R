#==============================================================================
# SYNTHETIC DATA: S3-nc (2 provinces x 9 groups + 3 provinces x 4 groups, no covariates)
#==============================================================================

source("script/03-model-run/00-config.R")

fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_3_nocovariates.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_3_nocovariates.rds"
)
