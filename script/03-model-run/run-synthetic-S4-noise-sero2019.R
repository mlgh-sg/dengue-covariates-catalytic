library(cmdstanr)

options(mc.cores = 4)

# S4 (1 province: 9 age groups, 1: 4 age groups, 3: aggregate only) — noise covariate, seroprevalence 2019

data_list <- readRDS("proj/dengue_catalytic_covariates/data/noise/stan_data_scenario_4_noise_sero2019.rds")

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

saveRDS(output_list, "proj/dengue_catalytic_covariates/output/noise/fit_proper_scenario_4_noise_sero2019.rds")
