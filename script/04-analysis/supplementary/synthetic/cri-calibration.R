#==============================================================================
# FIGURE S2: CREDIBLE INTERVAL CALIBRATION (het10)
#==============================================================================
#
# Separates the two reasons coverage can be off in main Fig 1D: intervals that
# are too narrow (overconfident) versus estimates that are biased. For each
# scenario (S1–S4, with and without covariates) and each quantity, per unit:
#   CrI width = q95 - q5          (90% CrI)
#   |bias|    = |median - truth|
#   coverage  = truth inside the 90% CrI
# Units: FOI = district-year (per-serotype lam_t), reporting rate = district,
# seroprevalence = district at age 9, end of 2024.
#
# Layout: 3 x 3 grid — rows = quantity, columns = mean CrI width, mean |bias|,
# coverage (dashed line = nominal 90%); colour = with / without covariates.
#
# HOW TO RUN: open the RStudio project (dengue-hierarchical-catalytic-model.Rproj)
# and Source this file, or run it section by section.
#
# INPUTS (metrics written by main/synthetic-validation-het10.R; recomputed here
# if missing or if RECOMPUTE = TRUE):
#   output/tables/het-validation/synthetic_validation_metrics_het10.rds
#
# OUTPUTS:
#   figures/supplementary/figS2_cri_width_analysis.pdf / .png
#
# RUNTIME: a few seconds from the cached metrics (about 30 seconds if recomputed)
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETUP
#------------------------------------------------------------------------------

source("script/04-analysis/helpers/synthetic-helpers.R")   # loading and metrics
source("script/04-analysis/figure-numbers.R")              # save_fig()

HET          <- "10"
RECOMPUTE    <- FALSE                        # TRUE = recompute metrics from the fits
METRICS_FILE <- "output/tables/het-validation/synthetic_validation_metrics_het10.rds"

# Strip labels are plotmath strings (facets use label_parsed), so the Greek
# letters also survive in the PDF: text in double quotes, lambda / rho = symbols,
# bold() = strip font
QUANTITY_LABELS <- c(foi  = 'bold("FOI ("*lambda*")")',
                     rho  = 'bold("Reporting rate ("*rho*")")',
                     sero = 'bold("Sero9 (end of 2024)")')
METRIC_LABELS   <- c(mean_width    = 'bold("Mean 90% CrI width")',
                     mean_abs_bias = 'bold("Mean |bias|")',
                     coverage      = 'bold("Coverage (%)")')
COV_COLOURS     <- c("With covariates" = "#386cb0", "Without covariates" = "#fdb462")

# Figure size (cm)
FIG_WIDTH  <- 17.8
FIG_HEIGHT <- 16

#------------------------------------------------------------------------------
# 1. LOAD (OR RECOMPUTE) THE METRICS
#------------------------------------------------------------------------------

if (!RECOMPUTE && file.exists(METRICS_FILE)) {
  m <- readRDS(METRICS_FILE)
} else {
  m <- compute_synthetic_validation(HET, "base", load_het_truth(HET))
  saveRDS(m, METRICS_FILE)
}

#------------------------------------------------------------------------------
# 2. CrI WIDTH, |BIAS| AND COVERAGE PER UNIT, THEN SUMMARISED BY SCENARIO
#------------------------------------------------------------------------------

calibration_units <- bind_rows(
  m$foi_val %>%
    transmute(scenario, quantity = "foi", width = q95 - q5,
              abs_bias = abs(median - true_foi), in_ci),
  m$rho_val %>%
    transmute(scenario, quantity = "rho", width = q95 - q5,
              abs_bias = abs(median - true_rho), in_ci),
  m$sero_val_ages %>%
    filter(age == 9, year == 2024) %>%
    transmute(scenario, quantity = "sero", width = seroprev_q95 - seroprev_q5,
              abs_bias = abs(bias), in_ci)
)

calibration_summary <- calibration_units %>%
  group_by(scenario, quantity) %>%
  summarise(mean_width    = mean(width),
            mean_abs_bias = mean(abs_bias),
            coverage      = mean(in_ci) * 100,
            .groups = "drop") %>%
  mutate(covariates = ifelse(grepl("-nc$", scenario), "Without covariates", "With covariates"))

print(calibration_summary %>% arrange(quantity, scenario), n = Inf)

#------------------------------------------------------------------------------
# 3. FIGURE S2: 3 x 3 GRID
#------------------------------------------------------------------------------

plot_data <- calibration_summary %>%
  pivot_longer(c(mean_width, mean_abs_bias, coverage), names_to = "metric") %>%
  mutate(quantity = factor(QUANTITY_LABELS[quantity], levels = QUANTITY_LABELS),
         metric   = factor(METRIC_LABELS[metric],     levels = METRIC_LABELS),
         scenario = factor(scenario, levels = m$scenario_levels))

# Nominal 90% line, coverage panels only
nominal_line <- distinct(plot_data, quantity) %>%
  mutate(metric = factor(METRIC_LABELS[["coverage"]], levels = METRIC_LABELS))

figS1 <- plot_data %>%
  ggplot(aes(x = scenario, y = value, color = covariates, group = covariates)) +
  geom_hline(data = nominal_line, aes(yintercept = 90),
             linetype = "dashed", color = "gray40", linewidth = 0.4) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.6) +
  facet_wrap(quantity ~ metric, scales = "free_y",
             labeller = label_parsed) +   # two-line strips: quantity / metric
  scale_color_manual(values = COV_COLOURS) +
  scale_y_continuous(labels = scales::label_number(drop0trailing = TRUE)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = NULL, color = NULL) +
  theme(legend.position = "bottom", strip.text = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1))

save_fig(figS1, "cri_width_analysis", width = FIG_WIDTH, height = FIG_HEIGHT)
