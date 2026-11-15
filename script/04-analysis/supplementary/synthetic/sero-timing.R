#==============================================================================
# FIGURES S2–S5: SYNTHETIC VALIDATION WITH SEROPREVALENCE DATA (het10)
#==============================================================================
#
# Same validation as main Fig 1–2, repeated for the het10 fits that also use a
# synthetic serosurvey:
#   sero2014 — survey at the end of 2014 (before the surveillance data start)
#   sero2019 — survey at the end of 2019 (inside the surveillance window)
# Each variant has scenarios S1–S4, with and without covariates (8 fits).
#
#   Fig S3 / S5: parameter recovery & metrics (as Fig 1), sero2014 / sero2019
#   Fig S4 / S6: seroprevalence over time, by age, and covariate recovery
#                (as Fig 2), sero2014 / sero2019
#
# Seroprevalence at "year Y" = end of year Y (exposure up to and including Y);
# see helpers/sero-history.R for the convention.
#
# HOW TO RUN: open the RStudio project (dengue-hierarchical-catalytic-model.Rproj)
# and Source this file, or run it section by section.
#
# INPUTS:
#   output/fits/synthetic/heterogeneity_10/with_sero/fit_scenario_*_sero20YY.rds   (16 fits)
#   data/stan/synthetic/heterogeneity_10/with_sero/stan_data_scenario_*_sero20YY.rds
#   output/synthetic_dengue_data_all_scenarios_het10.rds                            (truth)
#
# OUTPUTS:
#   figures/supplementary/figS3_parameter_recovery_sero2014.pdf / .png
#   figures/supplementary/figS4_sero_covariate_recovery_sero2014.pdf / .png
#   figures/supplementary/figS5_parameter_recovery_sero2019.pdf / .png
#   figures/supplementary/figS6_sero_covariate_recovery_sero2019.pdf / .png
#   output/tables/het-validation/synthetic_validation_metrics_het10_sero20YY.rds
#     (metrics reused by the comparison with the no-sero fits, Fig S7)
#
# RUNTIME: about 1 minute (loading 16 fits + seroprevalence from all draws)
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETUP
#------------------------------------------------------------------------------

source("script/04-analysis/helpers/synthetic-helpers.R")   # loading and metrics
source("script/04-analysis/figure-numbers.R")              # save_fig()
library(patchwork)
library(cowplot)                                            # get_legend()

HET         <- "10"                          # heterogeneity level (as main Fig 1–2)
VARIANTS    <- c("sero2014", "sero2019")     # serosurvey timing variants
SERO_AGES   <- c(5, 9, 15)                   # ages shown in panel B of the Fig 2-style figure
METRICS_DIR <- "output/tables/het-validation"

# Figure sizes (cm), same as main Fig 1–2
FIG_WIDTH   <- 17.8
FIG1_HEIGHT <- 22
FIG2_HEIGHT <- 16.5

# Colours of the three metrics (RMSE / coverage panels), and short strip labels that fit
METRIC_COLOURS      <- c("FOI" = "#386cb0", "Reporting rate" = "#fdb462",
                         "Seroprevalence" = "#7fc97f")
METRIC_STRIP_LABELS <- c("FOI" = "FOI", "Reporting rate" = "Reporting\nrate",
                         "Seroprevalence" = "Seroprev")

# Fixed RMSE axes, so Fig S3–S6 and main Fig 1–2 (main/synthetic-validation-het10.R)
# can be compared by eye. KEEP IDENTICAL in both scripts. The axes start at 0 and
# are extended (never clipped) if a value exceeds the limit.
RMSE_AXIS_MAX <- c("FOI" = 0.02, "Reporting rate" = 0.3,   # panel C, per facet
                   "Seroprevalence" = 0.1)
SERO9_RMSE_AXIS_MAX <- 0.1                                  # sero9 RMSE by year (panel A)

# Covariate labels for the coefficient panel
COV_LABELS <- c(
  "Rainfall (prov)"     = "Rainfall\n(province)",
  "Temperature (prov)"  = "Temperature\n(province)",
  "Urbanisation (dist)" = "Urbanisation\n(district)",
  "Pop. density (dist)" = "Pop. density\n(district)",
  "Humidity (dist)"     = "Humidity\n(district)",
  "Surveillance (prov)" = "Surveillance\n(province)",
  "Surveillance (dist)" = "Surveillance\n(district)"
)

#------------------------------------------------------------------------------
# 1. METRICS FOR BOTH VARIANTS
#------------------------------------------------------------------------------

tp      <- load_het_truth(HET)
metrics <- set_names(VARIANTS) %>%
  map(~ compute_synthetic_validation(HET, .x, tp, sero_ages = SERO_AGES))

dir.create(METRICS_DIR, showWarnings = FALSE, recursive = TRUE)
for (v in VARIANTS) {
  cat("\n", v, "\n", sep = "")
  print(metrics[[v]]$validation_summary)
  saveRDS(metrics[[v]], file.path(METRICS_DIR,
                                  sprintf("synthetic_validation_metrics_het%s_%s.rds", HET, v)))
}

#------------------------------------------------------------------------------
# 2. FIGURES S2–S5 (one pair per variant)
#------------------------------------------------------------------------------

for (v in VARIANTS) {
  m <- metrics[[v]]

  #--- Fig S3 / S5: parameter recovery & metrics (as Fig 1) -------------------

  # Panel A: FOI, true vs estimated (total FOI = 4 x per-serotype lam_t)
  figa_with_legend <- m$foi_val %>%
    mutate(province_label = PROVINCE_LABELS[as.character(province_id)]) %>%
    ggplot(aes(x = true_foi * 4, y = median * 4, color = province_label)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
    geom_linerange(aes(ymin = q5 * 4, ymax = q95 * 4), alpha = 0.2, linewidth = 0.3) +
    geom_point(alpha = 0.5, size = 0.6) +
    facet_wrap(~scenario, nrow = 4, ncol = 2) +
    scale_colour_Publication() +
    xlim(0, 0.4) + ylim(0, 0.4) +
    theme_Publication(base_size = 11) +
    labs(x = "True FOI", y = "Estimated FOI (posterior median)", color = "Province", tag = "A") +
    theme(legend.position = "bottom", legend.key.size = unit(0.3, "cm"),
          strip.text = element_text(size = 8.5))

  province_legend <- get_legend(figa_with_legend)
  figa            <- figa_with_legend + theme(legend.position = "none")

  # Panel B: reporting rate, true vs estimated
  figb <- m$rho_val %>%
    mutate(province_label = PROVINCE_LABELS[as.character(province_id)]) %>%
    ggplot(aes(x = true_rho, y = median, color = province_label)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
    geom_linerange(aes(ymin = q5, ymax = q95), alpha = 0.3, linewidth = 0.4) +
    geom_point(alpha = 0.6, size = 1) +
    facet_wrap(~scenario, nrow = 4, ncol = 2) +
    scale_colour_Publication() +
    xlim(0, 0.45) + ylim(0, 0.45) +
    theme_Publication(base_size = 11) +
    labs(x = "True reporting rate", y = "Estimated reporting rate (posterior median)",
         color = "Province", tag = "B") +
    theme(legend.position = "none", strip.text = element_text(size = 8.5))

  # Panels C–D data: one row per scenario x metric (FOI RMSE absolute, rho RMSE relative)
  metric_summary <- bind_rows(
    m$foi_sum           %>% select(scenario, rmse, coverage)                 %>% mutate(parameter = "FOI"),
    m$rho_sum           %>% select(scenario, rmse = relative_rmse, coverage) %>% mutate(parameter = "Reporting rate"),
    m$seroprev_sum_2024 %>% select(scenario, rmse, coverage)                 %>% mutate(parameter = "Seroprevalence")
  ) %>%
    mutate(parameter = factor(parameter, levels = names(METRIC_COLOURS)),
           scenario  = factor(scenario, levels = m$scenario_levels))

  # Panel C: RMSE by scenario
  figc <- metric_summary %>%
    ggplot(aes(x = scenario, y = rmse, fill = parameter)) +
    geom_col(width = 0.7) +
    # invisible points at the fixed axis maximum of each facet (RMSE_AXIS_MAX)
    geom_blank(data = tibble(parameter = names(RMSE_AXIS_MAX), rmse = RMSE_AXIS_MAX,
                             scenario = factor(m$scenario_levels[1], levels = m$scenario_levels)),
               inherit.aes = FALSE, aes(x = scenario, y = rmse)) +
    scale_fill_manual(values = METRIC_COLOURS) +
    scale_x_discrete(limits = rev) +
    scale_y_continuous(labels = scales::label_number(drop0trailing = TRUE)) +
    coord_flip() +
    facet_wrap(~parameter, scales = "free_x", labeller = as_labeller(METRIC_STRIP_LABELS)) +
    theme_Publication(base_size = 11) +
    labs(x = NULL, y = "RMSE", tag = "C") +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(size = 8.5))

  # Panel D: 90% CrI coverage by scenario (dashed line = nominal 90%)
  figd <- metric_summary %>%
    ggplot(aes(x = scenario, y = coverage, fill = parameter)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = 90, linetype = "dashed", color = "red", linewidth = 0.5) +
    scale_fill_manual(values = METRIC_COLOURS) +
    scale_x_discrete(limits = rev) +
    coord_flip() +
    facet_wrap(~parameter, labeller = as_labeller(METRIC_STRIP_LABELS)) +
    ylim(0, 100) +
    theme_Publication(base_size = 11) +
    labs(x = NULL, y = "Coverage (%)", tag = "D") +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(size = 8.5))

  fig_recovery <- (figa | figb) / province_legend / (figc | figd) +
    plot_layout(heights = c(1, 0.04, 0.45))

  save_fig(fig_recovery, paste0("parameter_recovery_", v), width = FIG_WIDTH, height = FIG1_HEIGHT)

  #--- Fig S4 / S6: seroprevalence over time, by age, covariates (as Fig 2) ---

  # Panel A: sero9 RMSE by year (end of each data year)
  fig_sa <- m$sero_val_ages %>%
    filter(age == 9) %>%
    group_by(scenario, year) %>%
    summarise(rmse = sqrt(mean(bias^2)), .groups = "drop") %>%
    ggplot(aes(x = year, y = rmse, color = scenario)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.5) +
    expand_limits(y = c(0, SERO9_RMSE_AXIS_MAX)) +   # fixed axis, shared with main Fig 2A
    scale_colour_Publication() +
    scale_x_continuous(breaks = seq(2016, 2024, 2)) +
    theme_Publication(base_size = 11) +
    labs(x = "Year", y = "RMSE (seroprevalence, age 9)", color = "Scenario", tag = "A") +
    theme(aspect.ratio = 1, legend.position = "bottom", legend.box = "vertical",
          legend.key.size = unit(0.3, "cm"),
          axis.title.y = element_text(size = 9))

  # Panel B: seroprevalence at ages 5, 9, 15 at the end of 2024
  fig_sb <- m$sero_val_ages %>%
    filter(year == 2024) %>%
    mutate(age_label = factor(paste("Age", age), levels = paste("Age", SERO_AGES))) %>%
    ggplot(aes(x = true_seroprev, y = seroprev_median, color = age_label)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
    geom_linerange(aes(ymin = seroprev_q5, ymax = seroprev_q95), alpha = 0.3, linewidth = 0.4) +
    geom_point(alpha = 0.7, size = 1.2) +
    facet_wrap(~scenario, nrow = 2, ncol = 4) +
    scale_color_manual(values = c("Age 5" = "#386cb0", "Age 9" = "#fdb462", "Age 15" = "#7fc97f")) +
    scale_x_continuous(labels = scales::percent) +
    scale_y_continuous(labels = scales::percent) +
    coord_fixed() +
    theme_Publication(base_size = 11) +
    labs(x = "True seroprevalence", y = "Estimated seroprevalence", color = NULL, tag = "B") +
    theme(strip.text = element_text(size = 9), legend.position = "bottom",
          legend.key.size = unit(0.3, "cm"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.title.y = element_text(size = 9))

  # Panel C: covariate coefficients, estimates (90% CrI) and true values (triangles)
  cov_colours <- c(setNames(c("#386cb0", "#fdb462", "#7fc97f", "#ef3b2c"), m$cov_scenarios),
                   "True value" = "black")

  cov_plot_data <- bind_rows(
    m$cov_val %>%
      select(scenario, param_label, type, median, q5, q95) %>%
      mutate(scenario = as.character(scenario), estimate_type = "Estimated"),
    m$true_covariates %>%
      distinct(param_label, type, true_value) %>%
      mutate(scenario = "True value", median = true_value, q5 = true_value, q95 = true_value,
             estimate_type = "True")
  ) %>%
    mutate(scenario    = factor(scenario, levels = names(cov_colours)),
           param_label = factor(COV_LABELS[param_label], levels = COV_LABELS))

  fig_sc <- cov_plot_data %>%
    ggplot(aes(x = param_label, y = median, color = scenario, shape = estimate_type)) +
    geom_hline(yintercept = 0, linetype = 2, color = "red", linewidth = 0.3) +
    geom_point(position = position_dodge(0.7), size = 2.5) +
    geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.3,
                  position = position_dodge(0.7), linewidth = 0.4) +
    facet_grid(. ~ type, scales = "free_x", space = "free_x") +
    scale_color_manual(values = cov_colours) +
    scale_shape_manual(values = c("Estimated" = 16, "True" = 17), guide = "none") +
    theme_Publication(base_size = 11) +
    labs(x = NULL, y = "Coefficient estimate (standardised)", color = NULL, tag = "C") +
    theme(legend.position = "bottom", strip.text = element_text(size = 9),
          axis.title.y = element_text(size = 9))

  fig_sero <- (fig_sa | fig_sb) / fig_sc + plot_layout(heights = c(0.8, 1))

  save_fig(fig_sero, paste0("sero_covariate_recovery_", v), width = FIG_WIDTH, height = FIG2_HEIGHT)
}
