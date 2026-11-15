#==============================================================================
# PARALLEL MODEL RUNS — HETEROGENEITY SCENARIOS
#==============================================================================
#
# Runs all model fits for the between-district heterogeneity validation.
# Each job is one Stan fit (one data file → one output .rds).
#
# USAGE:
#   Set GROUP and N_PARALLEL below, then source or Rscript this file.
#
# GROUP options (a group, or a finer subgroup for staggered runs):
#   "het-base"       — S1–S4 ± covariates for het90, het50, het10 (24 jobs)
#   "hetXX-base"     — base jobs for one level, XX = 90 | 50 | 10 (8 jobs)
#   "hetXX-sero"     — sero2014 + sero2019 variants for one level (16 jobs)
#   "hetXX-sero2014" — sero2014 variants only (8 jobs); "hetXX-sero2019" likewise
#   "het10-noise"    — noise-covariate variants (het10 only, 12 jobs)
#   "hetXX-somecov"  — S1–S4 with partial covariates for one level (4 jobs)
#   "all"            — all 96 jobs
# N_PARALLEL:
#   Number of fits to run simultaneously via parallel::mclapply.
#   Each fit already uses 4 chains (4 cores), so N_PARALLEL = 4 → 16 cores.
#   Set N_PARALLEL = 1 for sequential execution (safe on laptops).
#
# OUTPUT:
#   output/fits/synthetic/heterogeneity_XX/fit_*.rds
#
#==============================================================================

#------------------------------------------------------------------------------
# USER SETTINGS — edit these OR pass as command-line args:
#   Rscript run-het-parallel.R <GROUP> <N_PARALLEL>
#   e.g. Rscript run-het-parallel.R het-base 4
#------------------------------------------------------------------------------

GROUP      <- "het-base"   # e.g. "het-base" | "het10-base" | "het10-sero" | "het10-noise" | "het10-somecov" | "all"
N_PARALLEL <- 4            # fits to run simultaneously (1 = sequential)
SEED       <- 21126        # Stan seed used for every fit (change to rerun with a different seed)

# Override with command-line arguments if provided
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) GROUP      <- args[1]
if (length(args) >= 2) N_PARALLEL <- as.integer(args[2])

#------------------------------------------------------------------------------
# SETUP
#------------------------------------------------------------------------------

source("script/03-model-run/00-config.R")
library(parallel)
library(tidyverse)

# Create output directories
for (het in c("90", "50", "10")) {
  dir.create(file.path("output/fits/synthetic", paste0("heterogeneity_", het)),
             showWarnings = FALSE, recursive = TRUE)
}
# Subdirectories for sero/noise fits are created inside make_sero_jobs / make_noise_jobs

#------------------------------------------------------------------------------
# JOB TABLE — every fit defined as (label, data_path, output_path, group)
#------------------------------------------------------------------------------

make_base_jobs <- function(het) {
  data_dir   <- file.path("data/stan/synthetic",   paste0("heterogeneity_", het))
  output_dir <- file.path("output/fits/synthetic", paste0("heterogeneity_", het))

  scenarios <- c("1", "2", "3", "4",
                 "1_nocovariates", "2_nocovariates", "3_nocovariates", "4_nocovariates")

  tibble(
    label       = paste0("het", het, "_S", scenarios),
    data_path   = file.path(data_dir,   paste0("stan_data_scenario_", scenarios, ".rds")),
    output_path = file.path(output_dir, paste0("fit_scenario_",        scenarios, ".rds")),
    group       = "het-base",
    subgroup    = paste0("het", het, "-base")
  )
}

make_somecov_jobs <- function(het) {
  data_dir   <- file.path("data/stan/synthetic",   paste0("heterogeneity_", het))
  output_dir <- file.path("output/fits/synthetic", paste0("heterogeneity_", het))

  scenarios <- paste0(1:4, "_somecovariates")

  tibble(
    label       = paste0("het", het, "_S", scenarios),
    data_path   = file.path(data_dir,   paste0("stan_data_scenario_", scenarios, ".rds")),
    output_path = file.path(output_dir, paste0("fit_scenario_",        scenarios, ".rds")),
    group       = paste0("het", het, "-somecov"),
    subgroup    = paste0("het", het, "-somecov")
  )
}

make_sero_jobs <- function(het) {
  data_dir   <- sprintf("data/stan/synthetic/heterogeneity_%s/with_sero", het)
  output_dir <- sprintf("output/fits/synthetic/heterogeneity_%s/with_sero", het)

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  scenarios  <- c("1", "2", "3", "4", "1_nocovariates", "2_nocovariates",
                  "3_nocovariates", "4_nocovariates")
  sero_years <- c("sero2014", "sero2019")

  expand.grid(scenario = scenarios, sero = sero_years, stringsAsFactors = FALSE) %>%
    as_tibble() %>%
    mutate(
      label       = paste0("het", het, "_S", scenario, "_", sero),
      data_path   = file.path(data_dir,
                              paste0("stan_data_scenario_", scenario, "_", sero, ".rds")),
      output_path = file.path(output_dir,
                              paste0("fit_scenario_", scenario, "_", sero, ".rds")),
      group       = paste0("het", het, "-sero"),
      subgroup    = paste0("het", het, "-", sero)
    ) %>%
    select(label, data_path, output_path, group, subgroup)
}

make_noise_jobs <- function(het) {
  data_dir   <- sprintf("data/stan/synthetic/heterogeneity_%s/noise", het)
  output_dir <- sprintf("output/fits/synthetic/heterogeneity_%s/noise", het)

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  scenarios   <- c("1", "2", "3", "4")
  sero_suffix <- c("", "_sero2014", "_sero2019")
  sero_label  <- c("nosero", "sero2014", "sero2019")

  expand.grid(scenario = scenarios,
              sero_idx = seq_along(sero_suffix),
              stringsAsFactors = FALSE) %>%
    as_tibble() %>%
    mutate(
      suf         = sero_suffix[sero_idx],
      slab        = sero_label[sero_idx],
      label       = paste0("het", het, "_S", scenario, "_noise_", slab),
      data_path   = file.path(data_dir,
                              paste0("stan_data_scenario_", scenario, "_noise", suf, ".rds")),
      output_path = file.path(output_dir,
                              paste0("fit_scenario_", scenario, "_noise", suf, ".rds")),
      group       = paste0("het", het, "-noise"),
      subgroup    = paste0("het", het, "-noise")
    ) %>%
    select(label, data_path, output_path, group, subgroup)
}

all_jobs <- bind_rows(
  make_base_jobs("90"),
  make_base_jobs("50"),
  make_sero_jobs("50"),
  make_sero_jobs("90"),
  make_somecov_jobs("90"),
  make_somecov_jobs("50"),
  # het10: main design, close to the real-data covariate share (~0.07)
  make_base_jobs("10"),
  make_sero_jobs("10"),
  make_noise_jobs("10"),
  make_somecov_jobs("10")
)

#------------------------------------------------------------------------------
# FILTER TO SELECTED GROUP
#------------------------------------------------------------------------------

if (GROUP == "all") {
  jobs <- all_jobs
} else {
  jobs <- all_jobs %>% filter(group == GROUP | subgroup == GROUP)
}
if (nrow(jobs) == 0) stop("No jobs match GROUP = '", GROUP, "'")
stopifnot(all(file.exists(jobs$data_path)))

cat(sprintf("\n=== Heterogeneity model runs ===\n"))
cat(sprintf("Group:      %s\n", GROUP))
cat(sprintf("Jobs:       %d\n", nrow(jobs)))
cat(sprintf("Parallel:   %d simultaneous fits\n", N_PARALLEL))
cat(sprintf("Seed:       %d\n", SAMPLING_PARAMS$seed))
cat(sprintf("Cores est.: %d (N_PARALLEL × 4 chains)\n\n", N_PARALLEL * 4))

print(jobs %>% select(label, group))
cat("\n")

#------------------------------------------------------------------------------
# COMPILE MODEL ONCE (shared across all parallel workers via closure)
#------------------------------------------------------------------------------

cat("Compiling Stan model...\n")
model <- cmdstan_model(MODEL_FILE)
cat("Model compiled.\n\n")

#------------------------------------------------------------------------------
# RUN JOBS
#------------------------------------------------------------------------------

run_one_job <- function(job_row) {
  tryCatch({
    cat(sprintf("[%s] Starting\n", job_row$label))
    fit_model(
      data_path   = job_row$data_path,
      output_path = job_row$output_path,
      model       = model
    )
    cat(sprintf("[%s] Done\n", job_row$label))
    list(label = job_row$label, status = "success", error = NULL)
  }, error = function(e) {
    cat(sprintf("[%s] FAILED: %s\n", job_row$label, conditionMessage(e)))
    list(label = job_row$label, status = "error", error = conditionMessage(e))
  })
}

# Split into list of single-row tibbles for mclapply
job_list <- split(jobs, seq_len(nrow(jobs)))

results <- mclapply(job_list, run_one_job, mc.cores = N_PARALLEL)

#------------------------------------------------------------------------------
# SUMMARY
#------------------------------------------------------------------------------

cat("\n=== Run summary ===\n")
for (r in results) {
  cat(sprintf("  %-45s %s\n", r$label, r$status))
}

n_success <- sum(sapply(results, function(r) r$status == "success"))
n_error   <- sum(sapply(results, function(r) r$status == "error"))
cat(sprintf("\nCompleted: %d/%d  |  Errors: %d\n", n_success, nrow(jobs), n_error))

if (n_error > 0) {
  cat("\nFailed jobs:\n")
  for (r in results[sapply(results, function(r) r$status == "error")]) {
    cat(sprintf("  %s: %s\n", r$label, r$error))
  }
}
