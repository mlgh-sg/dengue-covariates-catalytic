library(cmdstanr)

options(mc.cores = 4)

# S3-nc (2 provinces x 9 age groups, 3 provinces x 4 age groups, no covariates) — seroprevalence 2014

data_list <- readRDS("proj/dengue_catalytic_covariates/data/with_sero/stan_data_scenario_3_nocovariates_sero2014.rds")

model <- cmdstan_model("proj/dengue_catalytic_covariates/model/bayesian-hierarchical-catalytic-model-covariates.stan")

stanfit <- model$sample(
  data             = data_list,
  chains           = 4,
  parallel_chains  = 4,
  iter_warmup      = 2000,
  iter_sampling    = 2000,
  refresh          = 200,
  adapt_delta      = 0.95,
  max_treedepth    = 12
)

output_list <- list(
  draws       = stanfit$draws(),
  summary     = stanfit$summary(),
  diagnostics = stanfit$diagnostic_summary(),
  metadata    = stanfit$metadata(),
  model_code  = stanfit$code()
)

saveRDS(output_list, "proj/dengue_catalytic_covariates/output/with_sero/fit_proper_scenario_3_nocovariates_sero2014.rds")
