#==============================================================================
# FIGURE S1: HETEROGENEITY LEVEL COMPARISON — het10 vs het50 vs het90
#==============================================================================
#
# Repeats the Fig 1–2 validation (base fits, no seroprevalence data) on synthetic
# data where the covariates explain ~10% (het10, main analysis), ~50% (het50) or
# ~90% (het90) of the between-district FOI variance, and compares them in the
# style of Fig S7:
#
#   (A) sero9 RMSE by year (end of 2016–2024), one panel per heterogeneity level;
#       colour = scenario, line type = with / without covariates
#   (B) RMSE by scenario for FOI, reporting rate (relative) and sero9 (end of 2024)
#   (C) 90% CrI coverage by scenario for the same three quantities
#   (D) covariate coefficient recovery (fits with covariates), estimates (90% CrI)
#       by heterogeneity level; black triangles = true values (same at every level)
#
# HOW TO RUN: open the RStudio project (dengue-hierarchical-catalytic-model.Rproj)
# and Source this file, or run it section by section.
#
# INPUTS:
#   output/fits/synthetic/heterogeneity_{10,50,90}/fit_scenario_*.rds   (8 base fits each)
#   output/synthetic_dengue_data_all_scenarios_het{10,50,90}.rds        (truth)
#   Metrics cache (written here if missing or if RECOMPUTE = TRUE; het10 is the
#   file written by main/synthetic-validation-het10.R):
#   output/tables/het-validation/synthetic_validation_metrics_het{10,50,90}.rds
#
# OUTPUTS:
#   figures/supplementary/figS1_het_level_comparison.pdf / .png
#
# RUNTIME: a few seconds from the cached metrics (about 1 minute per level if recomputed)
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETUP
#------------------------------------------------------------------------------

source("script/04-analysis/helpers/synthetic-helpers.R")   # loading and metrics
source("script/04-analysis/figure-numbers.R")              # save_fig()
library(patchwork)

RECOMPUTE   <- FALSE                         # TRUE = recompute metrics from the fits
METRICS_DIR <- "output/tables/het-validation"

# Heterogeneity levels: id -> label, in display order
HET_LEVELS  <- c("10" = "het10 (covariates ~10%)",
                 "50" = "het50 (covariates ~50%)",
                 "90" = "het90 (covariates ~90%)")
HET_COLOURS <- setNames(c("#984ea3", "#386cb0", "#fdb462"), HET_LEVELS)

METRIC_LEVELS <- c("FOI", "Reporting rate", "Seroprevalence")

# Figure size (cm)
FIG_WIDTH  <- 17.8
FIG_HEIGHT <- 27

#------------------------------------------------------------------------------
# 1. LOAD (OR RECOMPUTE) THE METRICS OF EACH HETEROGENEITY LEVEL
#------------------------------------------------------------------------------

metrics <- map(set_names(names(HET_LEVELS)), function(het) {
  path <- file.path(METRICS_DIR, paste0("synthetic_validation_metrics_het", het, ".rds"))
  if (!RECOMPUTE && file.exists(path)) return(readRDS(path))
  m <- compute_synthetic_validation(het, "base", load_het_truth(het))
  dir.create(METRICS_DIR, showWarnings = FALSE, recursive = TRUE)
  saveRDS(m, path)
  m
})

scenario_levels <- metrics[["10"]]$scenario_levels   # S1, S1-nc, ..., S4-nc
cov_scenarios   <- metrics[["10"]]$cov_scenarios     # S1, S2, S3, S4

#------------------------------------------------------------------------------
# 2. COMBINE ACROSS HETEROGENEITY LEVELS
#------------------------------------------------------------------------------

# Sero9 RMSE by year (end of each data year)
sero9_by_year <- imap_dfr(metrics, function(m, het) {
  m$sero_val_ages %>%
    filter(age == 9) %>%
    group_by(scenario, year) %>%
    summarise(rmse = sqrt(mean(bias^2)), .groups = "drop") %>%
    mutate(het_level = HET_LEVELS[[het]])
}) %>%
  mutate(het_level  = factor(het_level, levels = HET_LEVELS),
         scenario   = as.character(scenario),
         base_scen  = sub("-nc$", "", scenario),
         covariates = ifelse(grepl("-nc$", scenario), "Without covariates", "With covariates"))

# FOI / rho / sero9 (end of 2024) RMSE and coverage per scenario and level
metric_summary <- imap_dfr(metrics, function(m, het) {
  bind_rows(
    m$foi_sum           %>% select(scenario, rmse, coverage)                 %>% mutate(parameter = "FOI"),
    m$rho_sum           %>% select(scenario, rmse = relative_rmse, coverage) %>% mutate(parameter = "Reporting rate"),
    m$seroprev_sum_2024 %>% select(scenario, rmse, coverage)                 %>% mutate(parameter = "Seroprevalence")
  ) %>%
    mutate(het_level = HET_LEVELS[[het]], scenario = as.character(scenario))
}) %>%
  mutate(het_level = factor(het_level, levels = HET_LEVELS),
         parameter = factor(parameter, levels = METRIC_LEVELS),
         scenario  = factor(scenario, levels = scenario_levels))

# Covariate coefficient estimates per scenario and level
cov_labels <- c(
  "Rainfall (prov)"     = "Rainfall\n(province)",
  "Temperature (prov)"  = "Temperature\n(province)",
  "Urbanisation (dist)" = "Urbanisation\n(district)",
  "Pop. density (dist)" = "Pop. density\n(district)",
  "Humidity (dist)"     = "Humidity\n(district)",
  "Surveillance (prov)" = "Surveillance\n(province)",
  "Surveillance (dist)" = "Surveillance\n(district)"
)

cov_estimates <- imap_dfr(metrics, function(m, het) {
  m$cov_val %>%
    select(scenario, param_label, type, median, q5, q95, true_value, in_ci) %>%
    mutate(het_level = HET_LEVELS[[het]], scenario = as.character(scenario))
}) %>%
  mutate(het_level   = factor(het_level, levels = HET_LEVELS),
         scenario    = factor(scenario, levels = cov_scenarios),
         param_label = factor(cov_labels[param_label], levels = cov_labels))

# True values (identical across levels), one row per scenario panel
cov_truth <- cov_estimates %>% distinct(scenario, param_label, type, true_value)

# Numbers for the text
print(metric_summary %>%
        select(scenario, parameter, het_level, rmse, coverage) %>%
        pivot_wider(names_from = het_level, values_from = c(rmse, coverage)) %>%
        arrange(parameter, scenario),
      n = Inf, width = Inf)
print(cov_estimates %>%
        select(scenario, param_label, het_level, median, true_value, in_ci) %>%
        mutate(param_label = gsub("\n", " ", param_label)) %>%
        arrange(param_label, scenario, het_level),
      n = Inf, width = Inf)

#------------------------------------------------------------------------------
# 3. FIGURE S1
#------------------------------------------------------------------------------

# Panel A: sero9 RMSE by year, one panel per heterogeneity level
figA <- sero9_by_year %>%
  ggplot(aes(x = year, y = rmse, color = base_scen, linetype = covariates,
             group = scenario)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.1) +
  facet_wrap(~het_level, nrow = 1) +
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
  ggplot(aes(x = scenario, y = rmse, fill = het_level)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~parameter, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = HET_COLOURS) +
  scale_y_continuous(labels = scales::label_number(drop0trailing = TRUE)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "RMSE", fill = NULL, tag = "B") +
  theme(legend.position = "none", strip.text = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1))

# Panel C: 90% CrI coverage by scenario (dashed line = nominal 90%)
figC <- metric_summary %>%
  ggplot(aes(x = scenario, y = coverage, fill = het_level)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_hline(yintercept = 90, linetype = "dashed", color = "gray30", linewidth = 0.4) +
  facet_wrap(~parameter, nrow = 1) +
  scale_fill_manual(values = HET_COLOURS) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Coverage (%)", fill = NULL, tag = "C") +
  theme(legend.position = "bottom", strip.text = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1))

# Panel D: covariate coefficients by scenario (rows) and heterogeneity level (colour);
# black line = true value. FOI and reporting coefficients are drawn as two sub-panels
# so each has its own y-axis (the surveillance coefficients are ~5x larger).
plot_cov_panel <- function(cov_type, tag = NULL, show_strip_y = TRUE) {
  cov_estimates %>%
    filter(type == cov_type) %>%
    ggplot(aes(x = param_label, y = median, color = het_level)) +
    geom_hline(yintercept = 0, linetype = 2, color = "red", linewidth = 0.3) +
    geom_errorbar(data = cov_truth %>% filter(type == cov_type),
                  aes(x = param_label, ymin = true_value, ymax = true_value),
                  inherit.aes = FALSE, width = 0.8, color = "black", linewidth = 0.6) +
    geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.3,
                  position = position_dodge(0.6), linewidth = 0.4) +
    geom_point(position = position_dodge(0.6), size = 1.6) +
    facet_grid(scenario ~ type) +
    scale_color_manual(values = HET_COLOURS) +
    theme_Publication(base_size = 11) +
    labs(x = NULL, y = NULL, color = NULL, tag = tag) +
    theme(legend.position = "none", strip.text = element_text(size = 9),
          axis.text.x = element_text(size = 8),
          strip.text.y = if (show_strip_y) element_text(size = 9) else element_blank())
}

figD_foi <- plot_cov_panel("FOI", tag = "D", show_strip_y = FALSE) +
  labs(y = "Coefficient estimate (standardised)") +
  theme(axis.title.y = element_text(size = 9))
figD_rep <- plot_cov_panel("Reporting")

figD <- (figD_foi | figD_rep) + plot_layout(widths = c(5, 2))

figS14 <- figA / figB / figC / figD + plot_layout(heights = c(1, 0.8, 0.8, 1.9))

save_fig(figS14, "het_level_comparison", width = FIG_WIDTH, height = FIG_HEIGHT)
