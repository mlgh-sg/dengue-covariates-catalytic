#==============================================================================
# FIGURES S9–S11: PARTIAL COVARIATE MISSPECIFICATION (het10)
#==============================================================================
#
# Robustness to omitting some of the covariates that generated the data.
# Three covariate levels per data scenario (S1–S4), no serosurvey:
#   Full — all data-generating covariates (province: rainfall, temperature;
#          district: urbanisation, pop. density, humidity)
#   Some — temperature (province) and humidity (district) omitted; rainfall,
#          urbanisation and pop. density kept (same coefficient indices as Full)
#   None — no covariates
#
#   Fig S9  — RMSE and 90% CrI coverage of FOI, reporting rate and sero9
#             (end of 2024) by scenario and covariate level; metric definitions
#             and RMSE axes as main Fig 1C
#   Fig S10 — posterior cross-district correlation between mean FOI (2016–2024)
#             and reporting rate, by covariate level, for all districts,
#             age-stratified districts and aggregate-only districts (S4);
#             line = correlation in the true parameters
#   Fig S11 — recovery of the three retained FOI coefficients, Full vs Some
#
# All posterior draws are used (deterministic); intervals are 90% CrI.
#
# HOW TO RUN: open the RStudio project and Source this file. Run
# main/synthetic-validation-het10.R first (it writes the Full / None metrics).
# The first run (or RECOMPUTE = TRUE) loads the somecov and base fits and takes
# a few minutes; later runs read the caches and take seconds.
#
# INPUTS:  output/tables/het-validation/synthetic_validation_metrics_het10.rds (Full, None)
#          output/fits/synthetic/heterogeneity_10/fit_scenario_<N>[_nocovariates|_somecovariates].rds
#          output/synthetic_dengue_data_all_scenarios_het10.rds (true parameters)
# OUTPUTS: output/tables/het-validation/synthetic_validation_metrics_het10_somecov.rds (cache)
#          output/cache/somecov_foi_rho_correlation_het10.rds (cache)
#          figures/supplementary/figS9_somecov_rmse_coverage.pdf / .png
#          figures/supplementary/figS10_somecov_foi_rho_correlation.pdf / .png
#          figures/supplementary/figS11_somecov_coef_recovery.pdf / .png
#          output/tables/somecov_robustness_metrics.csv
#          output/tables/somecov_foi_rho_correlation.csv
#          output/tables/somecov_coef_recovery.csv
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETUP
#------------------------------------------------------------------------------

source("script/04-analysis/helpers/synthetic-helpers.R")   # loading and metrics
source("script/04-analysis/figure-numbers.R")              # save_fig()
library(posterior)
library(patchwork)

HET          <- "10"
RECOMPUTE    <- FALSE   # TRUE = recompute the somecov metrics and the FOI–rho correlations
OUT_DIR      <- NULL    # NULL = figures/supplementary; set a folder for test runs
TABLE_DIR    <- "output/tables"
METRICS_BASE <- "output/tables/het-validation/synthetic_validation_metrics_het10.rds"
METRICS_SOME <- "output/tables/het-validation/synthetic_validation_metrics_het10_somecov.rds"
CORR_CACHE   <- "output/cache/somecov_foi_rho_correlation_het10.rds"

COV_LEVELS  <- c("Full", "Some", "None")
COV_COLOURS <- c("Full" = "#386cb0", "Some" = "#fdb462", "None" = "#ef3b2c")
SCENARIOS   <- c("S1", "S2", "S3", "S4")
SCENARIO_LABELS <- c("S1" = "S1\n(5×9 ages)", "S2" = "S2\n(5×4 ages)",
                     "S3" = "S3\n(mixed)",    "S4" = "S4\n(+ aggregate)")
METRIC_LEVELS <- c("FOI", "Reporting rate", "Seroprevalence (age 9)")

# Fixed RMSE axes, as main Fig 1C (main/synthetic-validation-het10.R, RMSE_AXIS_MAX).
# The axes start at 0 and are extended (never clipped) if a value exceeds the limit.
RMSE_AXIS_MAX <- c("FOI" = 0.02, "Reporting rate" = 0.3, "Seroprevalence (age 9)" = 0.1)

# Retained FOI covariates (present in both the Full and Some fits, same index)
RETAINED <- c("alpha_X_prov[1]" = "Rainfall (province)",
              "alpha_X_dist[1]" = "Urbanisation (district)",
              "alpha_X_dist[2]" = "Pop. density (district)")

FIG_WIDTH <- 17.8   # cm

#------------------------------------------------------------------------------
# 1. METRICS: FULL / NONE (from the Fig 1–2 script) AND SOME (cached)
#------------------------------------------------------------------------------

tp <- load_het_truth(HET)

if (!file.exists(METRICS_BASE)) stop("Run main/synthetic-validation-het10.R first: ", METRICS_BASE)
m_base <- readRDS(METRICS_BASE)

if (!RECOMPUTE && file.exists(METRICS_SOME)) {
  m_some <- readRDS(METRICS_SOME)
} else {
  m_some <- compute_synthetic_validation(HET, "somecov", tp, sero_ages = 9)
  saveRDS(m_some, METRICS_SOME)
}

# Scenario labels "S1", "S1-nc", "S1-some" -> scenario + covariate level
split_scenario <- function(df) {
  df %>%
    mutate(scenario  = as.character(scenario),
           cov_level = case_when(str_ends(scenario, "-nc")   ~ "None",
                                 str_ends(scenario, "-some") ~ "Some",
                                 TRUE                        ~ "Full"),
           scenario  = str_remove(scenario, "-nc$|-some$"))
}

# One row per scenario x covariate level x metric (same definitions as Fig 1C)
metrics <- map_dfr(list(m_base, m_some), function(m) {
  bind_rows(
    m$foi_sum           %>% select(scenario, rmse, coverage)                 %>% mutate(metric = "FOI"),
    m$rho_sum           %>% select(scenario, rmse = relative_rmse, coverage) %>% mutate(metric = "Reporting rate"),
    m$seroprev_sum_2024 %>% select(scenario, rmse, coverage)                 %>% mutate(metric = "Seroprevalence (age 9)")
  )
}) %>%
  split_scenario() %>%
  mutate(scenario  = factor(scenario, levels = SCENARIOS),
         cov_level = factor(cov_level, levels = COV_LEVELS),
         metric    = factor(metric, levels = METRIC_LEVELS))

metrics %>%
  pivot_wider(names_from = metric, values_from = c(rmse, coverage)) %>%
  arrange(scenario, cov_level) %>%
  write_csv(file.path(TABLE_DIR, "somecov_robustness_metrics.csv"))

#------------------------------------------------------------------------------
# 2. FIGURE S9: RMSE AND COVERAGE BY COVARIATE LEVEL
#------------------------------------------------------------------------------

# Invisible points at the fixed RMSE axis maximum of each facet
rmse_axis <- tibble(metric = factor(names(RMSE_AXIS_MAX), levels = METRIC_LEVELS),
                    rmse = RMSE_AXIS_MAX, scenario = factor("S1", levels = SCENARIOS))

# Top: RMSE (FOI absolute, reporting rate relative, sero9 absolute)
figS9_rmse <- metrics %>%
  ggplot(aes(x = scenario, y = rmse, colour = cov_level, group = cov_level)) +
  geom_blank(data = rmse_axis, inherit.aes = FALSE, aes(x = scenario, y = rmse)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  expand_limits(y = 0) +
  facet_wrap(~metric, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = COV_COLOURS) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "RMSE", colour = "Covariates", tag = "A") +
  theme(strip.text = element_text(size = 9))

# Bottom: 90% CrI coverage (dashed line = nominal 90%)
figS9_cov <- metrics %>%
  ggplot(aes(x = scenario, y = coverage, colour = cov_level, group = cov_level)) +
  geom_hline(yintercept = 90, linetype = "dashed", colour = "gray40", linewidth = 0.4) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  facet_wrap(~metric, ncol = 3) +
  scale_colour_manual(values = COV_COLOURS) +
  scale_y_continuous(limits = c(0, 100)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Coverage (%)", colour = "Covariates", tag = "B") +
  theme(strip.text = element_text(size = 9))

figS9 <- figS9_rmse / figS9_cov +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

print(figS9)
save_fig(figS9, "somecov_rmse_coverage", width = FIG_WIDTH, height = 14, out_dir = OUT_DIR)

#------------------------------------------------------------------------------
# 3. POSTERIOR FOI–RHO CORRELATION (cached; all draws)
#------------------------------------------------------------------------------

# For each draw: Pearson correlation across districts between the district's mean
# FOI over 2016–2024 and its reporting rate, for all districts, age-stratified
# districts and aggregate-only districts (any age-stratified year = age-stratified)
foi_rho_correlation <- function(fit_path, data_path) {
  dat  <- readRDS(data_path)
  dr   <- readRDS(fit_path)$draws
  nD   <- dat$nD_total
  nT   <- dat$nT_total
  lam  <- unclass(as_draws_matrix(subset_draws(dr, variable = "lam_t")))
  rho  <- unclass(as_draws_matrix(subset_draws(dr, variable = "rho")))[, sprintf("rho[%d]", 1:nD)]
  mean_foi <- sapply(1:nD, function(d) rowMeans(lam[, sprintf("lam_t[%d,%d]", d, 1:nT), drop = FALSE]))

  agestrat <- apply(dat$age_stratified, 1, function(r) any(r == 1))
  row_cor  <- function(x, y) {   # per-draw correlation across the selected districts
    if (ncol(x) < 3) return(rep(NA_real_, nrow(x)))
    x <- x - rowMeans(x); y <- y - rowMeans(y)
    rowSums(x * y) / sqrt(rowSums(x^2) * rowSums(y^2))
  }
  tibble(draw           = seq_len(nrow(rho)),
         `All districts`  = row_cor(mean_foi, rho),
         `Age-stratified` = row_cor(mean_foi[, agestrat, drop = FALSE], rho[, agestrat, drop = FALSE]),
         `Aggregate-only` = row_cor(mean_foi[, !agestrat, drop = FALSE], rho[, !agestrat, drop = FALSE]))
}

if (!RECOMPUTE && file.exists(CORR_CACHE)) {
  corr_draws <- readRDS(CORR_CACHE)
} else {
  jobs <- bind_rows(het_jobs(HET, "base"), het_jobs(HET, "somecov")) %>%
    filter(file.exists(fit_path))
  corr_draws <- pmap_dfr(jobs, function(scenario, data_path, fit_path, ...) {
    message("FOI–rho correlation: ", scenario)
    foi_rho_correlation(fit_path, data_path) %>% mutate(scenario = scenario)
  })
  dir.create(dirname(CORR_CACHE), showWarnings = FALSE, recursive = TRUE)
  saveRDS(corr_draws, CORR_CACHE)
}

corr_long <- corr_draws %>%
  pivot_longer(c(`All districts`, `Age-stratified`, `Aggregate-only`),
               names_to = "district_group", values_to = "correlation") %>%
  filter(!is.na(correlation)) %>%
  split_scenario() %>%
  mutate(scenario       = factor(scenario, levels = SCENARIOS),
         cov_level      = factor(cov_level, levels = COV_LEVELS),
         district_group = factor(district_group,
                                 levels = c("All districts", "Age-stratified", "Aggregate-only")))

corr_summary <- corr_long %>%
  group_by(scenario, cov_level, district_group) %>%
  summarise(median = median(correlation),
            q5 = quantile(correlation, 0.05), q95 = quantile(correlation, 0.95),
            .groups = "drop")
write_csv(corr_summary, file.path(TABLE_DIR, "somecov_foi_rho_correlation.csv"))

# True correlation (true mean FOI 2016–2024 vs true rho), per scenario and group;
# the age-stratified / aggregate split comes from each scenario's Stan data
true_district <- tp$district_foi %>%
  group_by(district_id) %>%
  summarise(mean_foi = mean(lam_t), .groups = "drop") %>%
  left_join(tp$reporting_params %>% select(district_id, rho), by = "district_id") %>%
  arrange(district_id)

true_corr <- het_jobs(HET, "base") %>%
  filter(covariates == "full") %>%
  pmap_dfr(function(scenario, data_path, ...) {
    agestrat <- apply(readRDS(data_path)$age_stratified, 1, function(r) any(r == 1))
    safe_cor <- function(keep) if (sum(keep) < 3) NA_real_ else
      cor(true_district$mean_foi[keep], true_district$rho[keep])
    tibble(scenario = scenario,
           district_group = c("All districts", "Age-stratified", "Aggregate-only"),
           true_corr = c(safe_cor(rep(TRUE, length(agestrat))), safe_cor(agestrat), safe_cor(!agestrat)))
  }) %>%
  filter(!is.na(true_corr)) %>%
  mutate(scenario       = factor(scenario, levels = SCENARIOS),
         district_group = factor(district_group, levels = levels(corr_long$district_group)))

#------------------------------------------------------------------------------
# 4. FIGURE S10: FOI–RHO CORRELATION
#------------------------------------------------------------------------------

# Posterior correlation between district mean FOI and reporting rate
# (violins over draws; dashed = 0; purple line = correlation in the true parameters)
figS10 <- corr_long %>%
  ggplot(aes(x = cov_level, y = correlation, fill = cov_level)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "gray40", linewidth = 0.4) +
  geom_hline(data = true_corr, aes(yintercept = true_corr),
             colour = "purple", linewidth = 0.6) +
  geom_violin(scale = "width", alpha = 0.8, linewidth = 0.3) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.4) +
  facet_grid(district_group ~ scenario, labeller = labeller(scenario = SCENARIO_LABELS)) +
  scale_fill_manual(values = COV_COLOURS) +
  scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Posterior correlation: mean FOI vs reporting rate", fill = "Covariates") +
  theme(legend.position = "bottom", strip.text = element_text(size = 9),
        axis.title.y = element_text(size = 9))

print(figS10)
save_fig(figS10, "somecov_foi_rho_correlation", width = FIG_WIDTH, height = 16, out_dir = OUT_DIR)

#------------------------------------------------------------------------------
# 5. FIGURE S11: RECOVERY OF THE RETAINED COEFFICIENTS
#------------------------------------------------------------------------------

true_retained <- true_covariate_table(tp) %>%
  filter(parameter %in% names(RETAINED)) %>%
  mutate(param_label = factor(RETAINED[parameter], levels = RETAINED))

coef_recovery <- bind_rows(m_base$cov_val, m_some$cov_val) %>%
  filter(parameter %in% names(RETAINED)) %>%
  select(scenario, parameter, median, q5, q95, true_value, bias, in_ci) %>%
  split_scenario() %>%
  mutate(scenario    = factor(scenario, levels = SCENARIOS),
         cov_level   = factor(cov_level, levels = c("Full", "Some")),
         param_label = factor(RETAINED[parameter], levels = RETAINED))

write_csv(coef_recovery %>% arrange(param_label, scenario, cov_level),
          file.path(TABLE_DIR, "somecov_coef_recovery.csv"))

# Retained coefficients with all covariates vs with two omitted (dashed = truth)
figS11 <- coef_recovery %>%
  ggplot(aes(x = scenario, y = median, ymin = q5, ymax = q95,
             colour = cov_level, shape = cov_level)) +
  geom_hline(data = true_retained, aes(yintercept = true_value),
             linetype = "dashed", colour = "gray40", linewidth = 0.5) +
  geom_pointrange(position = position_dodge(width = 0.5), linewidth = 0.5, fatten = 3) +
  facet_wrap(~param_label, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = COV_COLOURS[c("Full", "Some")]) +
  scale_shape_manual(values = c("Full" = 16, "Some" = 17)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Coefficient estimate (90% CrI)", colour = "Covariates", shape = "Covariates") +
  theme(legend.position = "bottom", strip.text = element_text(size = 9))

print(figS11)
save_fig(figS11, "somecov_coef_recovery", width = FIG_WIDTH, height = 10, out_dir = OUT_DIR)
