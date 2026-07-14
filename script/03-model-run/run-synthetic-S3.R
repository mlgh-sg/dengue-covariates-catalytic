#==============================================================================
# SYNTHETIC DATA: S3 (2 provinces x 9 groups + 3 provinces x 4 groups, with covariates)
#==============================================================================

source("script/03-model-run/00-config.R")

fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_3.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_3.rds"
)
