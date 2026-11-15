#==============================================================================
# TABLE S1: LOO / ELPD COMPARISON OF THE FOUR REAL-DATA MODELS
#==============================================================================
#
# Pointwise log-likelihoods are computed after fitting with CmdStan's standalone
# generated quantities (model/...-gq.stan), using the saved posterior draws.
# No sampling, so this runs locally; each model takes a few minutes per 1,000 draws.
#
# Three comparisons:
#   (A) case data only       — all 4 models (Table S1)
#   (B) seroprevalence only  — the 2 models with sero in the likelihood
#   (C) joint (case + sero)  — the 2 models with sero in the likelihood
# Observation units: each cases_by_age[d,t,a] (age-stratified district-years),
# each cases_total[d,t] (aggregate district-years), each sero_positive[s,a].
#
# HOW TO RUN: open the RStudio project and Source this file, or run it section by
# section. For a quick test set THIN to a large value (e.g. 80 = 100 draws); for the
# results use THIN = 1 (all draws) or a small value. Results are cached, so
# re-running with RECOMPUTE = FALSE only rebuilds the tables.
#
# Disk: standalone GQ writes every transformed parameter (incl. Ecases) for every
# draw — roughly 0.5 GB of CSV per 1,000 draws per model, in R's temp folder; each
# model's CSVs are removed from the temp folder once its log-likelihoods are read.
#
# INPUTS:  output/fits/real/fit_proper_model_*.rds, data/stan/real/*.rds
#          model/bayesian-hierarchical-catalytic-model-covariates-gq.stan
# OUTPUTS: output/cache/loo_real.rds (loo objects)
#          output/tables/tableS1_loo_comparison_cases.csv (all columns)
#          output/tables/tableS1_loo_comparison_cases_manuscript.csv (essential columns, formatted)
#          output/tables/loo_comparison_joint.csv, loo_comparison_sero.csv
#          output/tables/loo_pareto_k_summary.csv
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETTINGS
#------------------------------------------------------------------------------

library(cmdstanr)
library(loo)

source("script/04-analysis/helpers/real-data-setup.R")   # MODEL_LABELS, REAL_FIT_FILES, REAL_STAN_FILES
source("script/04-analysis/figure-numbers.R")            # save_table()

THIN       <- 1     # keep every THIN-th draw per chain: 80 = 100 draws (test), 1 = all 8,000
N_CORES    <- 4      # chains run in parallel in generate_quantities(); cores for loo()
RECOMPUTE  <- FALSE   # TRUE = run the GQ again; FALSE = reuse the cached loo objects
CACHE_FILE <- "output/cache/loo_real.rds"
GQ_MODEL   <- "model/bayesian-hierarchical-catalytic-model-covariates-gq.stan"

FIT_FILES  <- REAL_FIT_FILES
STAN_FILES <- REAL_STAN_FILES

PARETO_K_BAD <- 0.7  # Pareto k above this = unreliable PSIS estimate for that observation

#------------------------------------------------------------------------------
# 1. POINTWISE LOG-LIKELIHOODS VIA STANDALONE GQ (cached as loo objects)
#------------------------------------------------------------------------------

#' Names of the log-likelihood entries that correspond to real observations
#'
#' The GQ arrays are padded with 0 for unused cells (missing district-years,
#' age groups beyond nA[d], unused survey age groups).
#'
#' @param sd Stan data list
#' @return List of character vectors: cases (age-stratified + aggregate), sero
loglik_names <- function(sd) {
  cells <- expand_grid(d = seq_len(sd$nD_total), t = seq_len(sd$nT_total)) %>%
    mutate(type = sd$age_stratified[cbind(d, t)])
  age_cells <- cells %>%
    filter(type == 1) %>%
    mutate(a = map(d, ~ seq_len(sd$nA[.x]))) %>%
    unnest(a)
  cases <- c(sprintf("log_lik_age[%d,%d,%d]", age_cells$d, age_cells$t, age_cells$a),
             with(filter(cells, type == 0), sprintf("log_lik_total[%d,%d]", d, t)))
  sero <- if (sd$n_surveys > 0) {
    unlist(lapply(seq_len(sd$n_surveys),
                  function(s) sprintf("log_lik_sero[%d,%d]", s, seq_len(sd$nA_sero[s]))))
  } else character(0)
  list(cases = cases, sero = sero)
}

#' PSIS-LOO from a draws_array of log-likelihoods (relative efficiency by chain)
psis_loo <- function(ll_draws) {
  ll    <- unclass(as_draws_array(ll_draws))   # [iteration, chain, observation]
  r_eff <- relative_eff(exp(ll), cores = N_CORES)
  loo(ll, r_eff = r_eff, cores = N_CORES)
}

if (RECOMPUTE || !file.exists(CACHE_FILE)) {
  gq_model   <- cmdstan_model(GQ_MODEL)                       # compiles only if needed
  par_names  <- names(gq_model$variables()$parameters)        # parameter blocks to pass in
  available  <- FIT_FILES[file.exists(FIT_FILES)]
  if (length(available) < length(FIT_FILES)) {
    warning("Skipping missing fits: ", paste(names(FIT_FILES)[!file.exists(FIT_FILES)], collapse = ", "))
  }

  loo_results <- imap(available, function(path, model) {
    message("GQ for ", MODEL_LABELS[[model]], " (thin = ", THIN, ")")
    sd     <- readRDS(STAN_FILES[[model]])
    draws  <- readRDS(path)$draws %>%
      subset_draws(variable = par_names) %>%
      thin_draws(thin = THIN)

    gq <- gq_model$generate_quantities(fitted_params = draws, data = sd,
                                       parallel_chains = N_CORES,
                                       output_dir = tempdir())
    nm      <- loglik_names(sd)
    ll_case <- gq$draws(variables = nm$cases)
    ll_sero <- if (length(nm$sero) > 0) gq$draws(variables = nm$sero) else NULL
    file.remove(gq$output_files())   # large CSVs in R's temp folder

    out <- list(n_draws = ndraws(ll_case), n_case_obs = length(nm$cases),
                n_sero_obs = length(nm$sero),
                cases = psis_loo(ll_case))
    if (!is.null(ll_sero)) {
      out$sero  <- psis_loo(ll_sero)
      out$joint <- psis_loo(bind_draws(ll_case, ll_sero, along = "variable"))
    }
    out
  })
  attr(loo_results, "thin") <- THIN

  dir.create(dirname(CACHE_FILE), showWarnings = FALSE, recursive = TRUE)
  saveRDS(loo_results, CACHE_FILE)
} else {
  loo_results <- readRDS(CACHE_FILE)
}

#------------------------------------------------------------------------------
# 2. COMPARISONS AND TABLES
#------------------------------------------------------------------------------

#' One row per model: ELPD, SE, p_loo, LOOIC, Pareto k, the difference to the
#' best model (elpd_diff, se_diff from loo_compare), and the same difference
#' restricted to observations with Pareto k <= PARETO_K_BAD (*_k_ok)
loo_table <- function(loos) {
  names(loos) <- MODEL_LABELS[names(loos)]
  cmp <- loo_compare(loos)
  imap_dfr(loos, function(l, model) {
    k <- l$diagnostics$pareto_k
    tibble(model       = model,
           elpd_loo    = l$estimates["elpd_loo", "Estimate"],
           elpd_loo_se = l$estimates["elpd_loo", "SE"],
           p_loo       = l$estimates["p_loo", "Estimate"],
           looic       = l$estimates["looic", "Estimate"],
           n_obs       = length(k),
           n_k_bad     = sum(k > PARETO_K_BAD),
           pct_k_bad   = 100 * mean(k > PARETO_K_BAD))
  }) %>%
    left_join(tibble(model = rownames(cmp), elpd_diff = cmp[, "elpd_diff"], se_diff = cmp[, "se_diff"]),
              by = "model") %>%
    mutate(diff_over_se = if_else(se_diff > 0, elpd_diff / se_diff, NA_real_)) %>%
    arrange(desc(elpd_loo)) %>%
    left_join(k_ok_diff(loos), by = "model")
}

#' Difference to the best model using only observations with reliable PSIS
#' estimates (Pareto k <= PARETO_K_BAD in both models), as a robustness check
#' that the ELPD differences are not driven by high-k observations
#'
#' @param loos Named list of psis_loo objects (names = model labels)
#' @return Tibble: model, n_obs_k_ok, elpd_diff_k_ok, se_diff_k_ok
k_ok_diff <- function(loos) {
  best <- names(loos)[which.max(map_dbl(loos, ~ .x$estimates["elpd_loo", "Estimate"]))]
  imap_dfr(loos, function(l, model) {
    keep <- l$diagnostics$pareto_k <= PARETO_K_BAD &
            loos[[best]]$diagnostics$pareto_k <= PARETO_K_BAD
    d <- l$pointwise[keep, "elpd_loo"] - loos[[best]]$pointwise[keep, "elpd_loo"]
    tibble(model          = model,
           n_obs_k_ok     = sum(keep),
           elpd_diff_k_ok = sum(d),
           se_diff_k_ok   = if (model == best) 0 else sqrt(sum(keep) * var(d)))
  })
}

loo_cases <- map(loo_results, "cases")
loo_sero  <- compact(map(loo_results, "sero"))
loo_joint <- compact(map(loo_results, "joint"))

table_cases <- loo_table(loo_cases)
table_sero  <- if (length(loo_sero)  > 1) loo_table(loo_sero)  else NULL
table_joint <- if (length(loo_joint) > 1) loo_table(loo_joint) else NULL

cat("\nDraws per model:", loo_results[[1]]$n_draws, "(thin =", attr(loo_results, "thin"), ")\n")
cat("\n(A) Case data, all models:\n");          print(table_cases, width = Inf)
cat("\n(B) Seroprevalence, sero models:\n");    print(table_sero,  width = Inf)
cat("\n(C) Joint case + sero, sero models:\n"); print(table_joint, width = Inf)

# Pareto k distribution (case data), for the supplement text
pareto_summary <- imap_dfr(loo_cases, function(l, model) {
  k <- l$diagnostics$pareto_k
  tibble(model = MODEL_LABELS[[model]], n_obs = length(k),
         k_good = sum(k <= 0.5), k_ok = sum(k > 0.5 & k <= PARETO_K_BAD),
         k_bad = sum(k > PARETO_K_BAD & k <= 1), k_very_bad = sum(k > 1))
})
print(pareto_summary)

table_cases_path <- save_table(table_cases, "loo_comparison_cases")

# Manuscript version of Table S1: essential columns only, formatted for pasting
fmt_num <- function(x, digits = 1) formatC(x, format = "f", digits = digits, big.mark = ",")
fmt_diff <- function(est, se) if_else(se == 0, "0", paste0(fmt_num(est), " (", fmt_num(se), ")"))

table_cases_manuscript <- table_cases %>%
  transmute(
    Model                             = model,
    `ELPD (SE)`                       = paste0(fmt_num(elpd_loo), " (", fmt_num(elpd_loo_se), ")"),
    `ΔELPD (SE)`                      = fmt_diff(elpd_diff, se_diff),
    `ΔELPD, Pareto k ≤ 0.7 (SE)`      = fmt_diff(elpd_diff_k_ok, se_diff_k_ok),
    `Pareto k > 0.7 (%)`              = fmt_num(pct_k_bad)
  )
write_csv(table_cases_manuscript, sub("\\.csv$", "_manuscript.csv", table_cases_path))
print(table_cases_manuscript, width = Inf)

write_csv(pareto_summary, "output/tables/loo_pareto_k_summary.csv")
if (!is.null(table_joint)) write_csv(table_joint, "output/tables/loo_comparison_joint.csv")
if (!is.null(table_sero))  write_csv(table_sero,  "output/tables/loo_comparison_sero.csv")
