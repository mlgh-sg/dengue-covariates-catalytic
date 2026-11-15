#==============================================================================
# FIGURE S7: VALUE OF SEROPREVALENCE DATA (het10) — no sero vs sero2014 vs sero2019
#==============================================================================
#
# Compares the het10 fits without serosurvey data (main Fig 1–2) with the fits
# that add a serosurvey at the end of 2014 or at the end of 2019 (Fig S3–S6).
#
#   (A) sero9 RMSE by year (end of 2016–2024), one panel per sero condition;
#       colour = scenario, line type = with / without covariates
#   (B) RMSE by scenario for FOI, reporting rate (relative) and sero9 (end of 2024)
#   (C) 90% CrI coverage by scenario for the same three quantities
#
# HOW TO RUN: open the RStudio project (dengue-hierarchical-catalytic-model.Rproj)
# and Source this file, or run it section by section.
#
# INPUTS (metrics written by the scripts below; recomputed here if missing or if
# RECOMPUTE = TRUE):
#   output/tables/het-validation/synthetic_validation_metrics_het10.rds           (main/synthetic-validation-het10.R)
#   output/tables/het-validation/synthetic_validation_metrics_het10_sero2014.rds  (supplementary/synthetic/sero-timing.R)
#   output/tables/het-validation/synthetic_validation_metrics_het10_sero2019.rds  (supplementary/synthetic/sero-timing.R)
#
# OUTPUTS:
#   figures/supplementary/figS7_sero_comparison.pdf / .png
#
# RUNTIME: a few seconds from the cached metrics (about 2 minutes if recomputed)
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETUP
#------------------------------------------------------------------------------

source("script/04-analysis/helpers/synthetic-helpers.R")   # loading and metrics
source("script/04-analysis/figure-numbers.R")              # save_fig()
library(patchwork)

HET         <- "10"
RECOMPUTE   <- FALSE                         # TRUE = recompute metrics from the fits
METRICS_DIR <- "output/tables/het-validation"

# Sero conditions: variant name (het_jobs) -> label, in display order
SERO_CONDITIONS <- c(base     = "No seroprevalence",
                     sero2014 = "Seroprevalence end of 2014",
                     sero2019 = "Seroprevalence end of 2019")
CONDITION_COLOURS <- setNames(c("#984ea3", "#386cb0", "#fdb462"), SERO_CONDITIONS)

METRIC_LEVELS <- c("FOI", "Reporting rate", "Seroprevalence")

# Figure size (cm)
FIG_WIDTH  <- 17.8
FIG_HEIGHT <- 20

#------------------------------------------------------------------------------
# 1. LOAD (OR RECOMPUTE) THE METRICS OF EACH CONDITION
#------------------------------------------------------------------------------

metrics_file <- function(variant) {
  file.path(METRICS_DIR, paste0("synthetic_validation_metrics_het", HET,
                                ifelse(variant == "base", "", paste0("_", variant)), ".rds"))
}

tp <- NULL
metrics <- map(set_names(names(SERO_CONDITIONS)), function(variant) {
  path <- metrics_file(variant)
  if (!RECOMPUTE && file.exists(path)) return(readRDS(path))
  if (is.null(tp)) tp <<- load_het_truth(HET)
  m <- compute_synthetic_validation(HET, variant, tp)
  saveRDS(m, path)
  m
})

scenario_levels <- metrics$base$scenario_levels   # S1, S1-nc, ..., S4-nc

#------------------------------------------------------------------------------
# 2. COMBINE ACROSS CONDITIONS
#------------------------------------------------------------------------------

# Sero9 RMSE by year (end of each data year)
sero9_by_year <- imap_dfr(metrics, function(m, variant) {
  m$sero_val_ages %>%
    filter(age == 9) %>%
    group_by(scenario, year) %>%
    summarise(rmse = sqrt(mean(bias^2)), .groups = "drop") %>%
    mutate(condition = SERO_CONDITIONS[[variant]])
}) %>%
  mutate(condition  = factor(condition, levels = SERO_CONDITIONS),
         scenario   = as.character(scenario),
         base_scen  = sub("-nc$", "", scenario),
         covariates = ifelse(grepl("-nc$", scenario), "Without covariates", "With covariates"))

# FOI / rho / sero9 (end of 2024) RMSE and coverage per scenario and condition
metric_summary <- imap_dfr(metrics, function(m, variant) {
  bind_rows(
    m$foi_sum           %>% select(scenario, rmse, coverage)                 %>% mutate(parameter = "FOI"),
    m$rho_sum           %>% select(scenario, rmse = relative_rmse, coverage) %>% mutate(parameter = "Reporting rate"),
    m$seroprev_sum_2024 %>% select(scenario, rmse, coverage)                 %>% mutate(parameter = "Seroprevalence")
  ) %>%
    mutate(condition = SERO_CONDITIONS[[variant]], scenario = as.character(scenario))
}) %>%
  mutate(condition = factor(condition, levels = SERO_CONDITIONS),
         parameter = factor(parameter, levels = METRIC_LEVELS),
         scenario  = factor(scenario, levels = scenario_levels))

print(metric_summary %>%
        filter(parameter == "Seroprevalence") %>%
        select(scenario, condition, rmse, coverage) %>%
        pivot_wider(names_from = condition, values_from = c(rmse, coverage)),
      width = Inf)

#------------------------------------------------------------------------------
# 3. FIGURE S7
#------------------------------------------------------------------------------

# Panel A: sero9 RMSE by year, one panel per sero condition
figA <- sero9_by_year %>%
  ggplot(aes(x = year, y = rmse, color = base_scen, linetype = covariates,
             group = scenario)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.1) +
  facet_wrap(~condition, nrow = 1) +
  scale_colour_Publication() +
  scale_linetype_manual(values = c("With covariates" = "solid", "Without covariates" = "dashed")) +
  scale_x_continuous(breaks = seq(2016, 2024, 2)) +
  theme_Publication(base_size = 11) +
  labs(x = "Year", y = "RMSE (seroprevalence, age 9)", color = "Scenario",
       linetype = NULL, tag = "A") +
  theme(legend.position = "bottom", legend.box = "vertical",   # scenario / covariate legends on separate rows
        legend.key.width = unit(0.8, "cm"),
        strip.text = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.y = element_text(size = 9))

# Panel B: RMSE by scenario (FOI absolute, reporting rate relative, sero9 end of 2024)
figB <- metric_summary %>%
  ggplot(aes(x = scenario, y = rmse, fill = condition)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~parameter, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = CONDITION_COLOURS) +
  scale_y_continuous(labels = scales::label_number(drop0trailing = TRUE)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "RMSE", fill = NULL, tag = "B") +
  theme(legend.position = "none", strip.text = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1))

# Panel C: 90% CrI coverage by scenario (dashed line = nominal 90%)
figC <- metric_summary %>%
  ggplot(aes(x = scenario, y = coverage, fill = condition)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_hline(yintercept = 90, linetype = "dashed", color = "gray30", linewidth = 0.4) +
  facet_wrap(~parameter, nrow = 1) +
  scale_fill_manual(values = CONDITION_COLOURS) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Coverage (%)", fill = NULL, tag = "C") +
  theme(legend.position = "bottom", strip.text = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1))

figS6 <- figA / figB / figC + plot_layout(heights = c(1, 0.8, 0.8))

save_fig(figS6, "sero_comparison", width = FIG_WIDTH, height = FIG_HEIGHT)
