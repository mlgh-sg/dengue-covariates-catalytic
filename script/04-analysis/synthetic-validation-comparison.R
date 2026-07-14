#==============================================================================
# SYNTHETIC VALIDATION — 3-WAY COMPARISON FIGURE (SUPPLEMENTARY)
#==============================================================================
#
# Compares validation metrics across three seroprevalence conditions:
#   - No seroprevalence (original)
#   - Seroprevalence 2014 (pre-surveillance)
#   - Seroprevalence 2019 (mid-surveillance)
#
# Prerequisites: run each analysis script first to generate the summary RDS:
#   source("script/04-analysis/synthetic-validation-analysis.R")
#   source("script/04-analysis/synthetic-validation-analysis-sero2014.R")
#   source("script/04-analysis/synthetic-validation-analysis-sero2019.R")
#
# Outputs:
#   figures/supplementary/figS6_sero_comparison.pdf / .png
#
# Lightweight — loads only pre-computed summary tables, no fit objects.
#
#==============================================================================

library(tidyverse)
library(patchwork)

source("script/00-functions.R")

scenario_levels <- c("S1", "S1-nc", "S2", "S2-nc", "S3", "S3-nc", "S4", "S4-nc")

sero_levels <- c("No seroprevalence", "Seroprevalence 2014", "Seroprevalence 2019")
sero_colors <- c(
  "No seroprevalence"    = "#984ea3",
  "Seroprevalence 2014"  = "#386cb0",
  "Seroprevalence 2019"  = "#fdb462"
)

#==============================================================================
# 1. LOAD PRE-COMPUTED SUMMARIES
#==============================================================================

cat("Loading validation summaries...\n")

s_nosero  <- readRDS("output/validation_summaries_nosero.rds")
s_sero14  <- readRDS("output/validation_summaries_sero2014.rds")
s_sero19  <- readRDS("output/validation_summaries_sero2019.rds")

#==============================================================================
# 2. COMBINE INTO LONG-FORMAT TABLES
#==============================================================================

# --- RMSE and Coverage (scenario-level) --------------------------------------

bind_metric_tables <- function(s_list, metric_name) {
  param_names <- c("FOI", "Reporting rate", "Seroprevalence")
  map_dfr(s_list, function(s) {
    bind_rows(
      s$foi_summary           %>% mutate(parameter = "FOI"),
      s$rho_summary           %>% mutate(parameter = "Reporting rate"),
      s$seroprev_summary_2024 %>% mutate(parameter = "Seroprevalence")
    ) %>%
      mutate(sero_condition = s$sero_condition)
  }) %>%
    mutate(
      scenario      = factor(scenario, levels = scenario_levels),
      sero_condition = factor(sero_condition, levels = sero_levels),
      parameter      = factor(parameter, levels = c("FOI", "Reporting rate", "Seroprevalence"))
    )
}

all_summaries <- bind_metric_tables(list(s_nosero, s_sero14, s_sero19))

# --- Temporal RMSE (scenario × year) -----------------------------------------

temporal_all <- bind_rows(
  s_nosero$seroprev_rmse_by_year %>% mutate(sero_condition = s_nosero$sero_condition),
  s_sero14$seroprev_rmse_by_year %>% mutate(sero_condition = s_sero14$sero_condition),
  s_sero19$seroprev_rmse_by_year %>% mutate(sero_condition = s_sero19$sero_condition)
) %>%
  mutate(
    scenario       = factor(scenario, levels = scenario_levels),
    sero_condition = factor(sero_condition, levels = sero_levels),
    cov_label      = if_else(grepl("-nc", as.character(scenario)),
                              "Without covariates", "With covariates")
  )

#==============================================================================
# 3. FIGURE
#==============================================================================

# --- Panel A: Temporal RMSE (seroprevalence age 9) ---------------------------
# Faceted by sero condition so within-condition scenario lines are readable

p_temporal <- temporal_all %>%
  ggplot(aes(x = year, y = rmse, color = as.character(scenario),
             linetype = cov_label, group = scenario)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.2) +
  scale_colour_Publication() +
  scale_linetype_manual(values = c("With covariates" = "solid",
                                    "Without covariates" = "dashed")) +
  scale_x_continuous(breaks = c(2016, 2019, 2022, 2024)) +
  facet_wrap(~sero_condition, nrow = 1) +
  labs(x = "Year", y = "RMSE (Seroprevalence, age 9)",
       color = "Scenario", linetype = NULL, tag = "A") +
  theme_Publication(base_size = 7) +
  theme(
    legend.position    = "bottom",
    legend.key.size    = unit(0.3, "cm"),
    strip.text         = element_text(size = 7),
    axis.text.x        = element_text(size = 6)
  )

# --- Panel B: RMSE by scenario and sero condition ----------------------------

p_rmse <- all_summaries %>%
  ggplot(aes(x = scenario, y = rmse, fill = sero_condition)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = sero_colors) +
  facet_wrap(~parameter, scales = "free_y", nrow = 1) +
  labs(x = "Scenario", y = "RMSE", fill = NULL, tag = "B") +
  theme_Publication(base_size = 7) +
  theme(
    legend.position = "bottom",
    legend.key.size = unit(0.3, "cm"),
    axis.text.x     = element_text(angle = 90, hjust = 1, size = 6),
    strip.text      = element_text(size = 7)
  )

# --- Panel C: Coverage by scenario and sero condition ------------------------

p_coverage <- all_summaries %>%
  ggplot(aes(x = scenario, y = coverage, fill = sero_condition)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_hline(yintercept = 90, linetype = "dashed", color = "gray30",
             linewidth = 0.4) +
  scale_fill_manual(values = sero_colors) +
  facet_wrap(~parameter, nrow = 1) +
  ylim(0, 100) +
  labs(x = "Scenario", y = "Coverage (%)", fill = NULL, tag = "C") +
  annotate("text", x = 0.6, y = 91.5, label = "90% nominal",
           size = 2, color = "gray30", hjust = 0) +
  theme_Publication(base_size = 7) +
  theme(
    legend.position = "bottom",
    legend.key.size = unit(0.3, "cm"),
    axis.text.x     = element_text(angle = 90, hjust = 1, size = 6),
    strip.text      = element_text(size = 7)
  )

# --- Combine -----------------------------------------------------------------

fig_comparison <- p_temporal / p_rmse / p_coverage +
  plot_layout(heights = c(1, 1, 1))

#==============================================================================
# 4. SAVE
#==============================================================================

dir.create("figures/supplementary", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/supplementary/figS6_sero_comparison.pdf",
       fig_comparison, width = 18.4, height = 20, dpi = 300, units = "cm")
ggsave("figures/supplementary/figS6_sero_comparison.png",
       fig_comparison, width = 18.4, height = 20, dpi = 300, units = "cm")

cat("Saved: figures/supplementary/figS6_sero_comparison.pdf / .png\n")
