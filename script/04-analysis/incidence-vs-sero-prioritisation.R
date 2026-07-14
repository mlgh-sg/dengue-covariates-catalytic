#==============================================================================
# VACCINATION PRIORITISATION: INCIDENCE-BASED VS MODEL-BASED SEROPREVALENCE
#==============================================================================
#
# Compares two approaches for identifying districts that meet the WHO dengue
# vaccination threshold (seroprevalence > 60% at age 9):
#
#   1. INCIDENCE-BASED: districts ranked by mean reported incidence rate
#      (2016-2024), classified by quantile into priority tiers
#
#   2. MODEL-BASED: districts classified using posterior seroprevalence at
#      age 9 (median sero9 > 60% AND probability > 60% threshold)
#
# The key insight is that incidence rate conflates transmission intensity
# with surveillance capacity, whereas sero9 provides a reporting-rate-
# independent measure of true cumulative exposure.
#
# Agreement analysis reveals:
#   - Model high / Incidence low: under-detected high-transmission areas
#     (would be MISSED by incidence-based prioritisation)
#   - Model low / Incidence high: surveillance artefacts — high reporting
#     but lower true seroprevalence (FALSE POSITIVES by incidence)
#
# OUTPUTS:
# --------
#   figures/exploratory/incidence_vs_sero_scatter.pdf/png
#   figures/exploratory/incidence_vs_sero_maps.pdf/png
#   output/tables/prioritisation_agreement.csv
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(cmdstanr)
library(posterior)
library(sf)
library(patchwork)
library(ggrepel)
library(readxl)

source("script/00-functions.R")

provinces_name <- c(
  "DKI JAKARTA", "JAWA BARAT", "JAWA TENGAH",
  "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI"
)

province_labels <- c(
  "DKI JAKARTA"                 = "Jakarta",
  "JAWA BARAT"                  = "West Java",
  "JAWA TENGAH"                 = "Central Java",
  "DAERAH ISTIMEWA YOGYAKARTA"  = "Yogyakarta",
  "JAWA TIMUR"                  = "East Java",
  "BANTEN"                      = "Banten",
  "BALI"                        = "Bali"
)

province_order <- c("Banten", "Jakarta", "West Java", "Central Java",
                    "Yogyakarta", "East Java", "Bali")

province_colors <- c(
  "Jakarta"      = "#386cb0",
  "West Java"    = "#fdb462",
  "Central Java" = "#7fc97f",
  "Yogyakarta"   = "#ef3b2c",
  "East Java"    = "#662506",
  "Banten"       = "#984ea3",
  "Bali"         = "#a6cee3"
)

years_data <- 2016:2024

# Prioritisation thresholds
WHO_SERO_THRESHOLD  <- 0.60   # WHO dengue vaccination threshold (sero9 > 60%)
INCIDENCE_QUANTILE  <- 0.50   # Top 25% of districts by incidence = high priority

#==============================================================================
# 1. LOAD DATA
#==============================================================================

cat("Loading data...\n")

admin2_list <- read_csv("data/raw/admin2_list.csv") %>% janitor::clean_names()

district_lookup <- admin2_list %>%
  filter(admin1 %in% provinces_name) %>%
  group_by(admin1) %>%
  mutate(district_idx_in_prov = row_number()) %>%
  ungroup() %>%
  mutate(district_idx = row_number()) %>%
  select(district_idx, idadmin1, idadmin2, admin1, admin2, district_idx_in_prov, region) %>%
  mutate(admin1_label = factor(province_labels[admin1], levels = province_order))

n_districts <- nrow(district_lookup)

# Total cases and population
data_total <- read_excel("data/raw/dengue-total-yearly-admin2.xlsx") %>%
  left_join(district_lookup)

pop_all <- bind_rows(readRDS("data/raw/pop_age_simplegrowth_2009_2024.rds")) %>%
  left_join(district_lookup) %>%
  filter(region == "JAVA & BALI", year %in% years_data) %>%
  group_by(district_idx, idadmin2, admin1, admin2, year) %>%
  summarise(pop = sum(pop), .groups = "drop")

# Shapefile
shapefile_path <- "data/shapefiles/admin2/admin2.shp"
if (file.exists(shapefile_path)) {
  district_sf <- st_read(shapefile_path) %>%
    mutate(idadmin2 = A2C_BPS) %>%
    left_join(district_lookup, by = "idadmin2") %>%
    filter(region == "JAVA & BALI")
  shapefile_available <- TRUE
} else {
  shapefile_available <- FALSE
  cat("  Shapefile not found — maps will be skipped.\n")
}

province_shapefile_path <- "data/shapefiles/admin1/admin1_38.shp"
province_sf <- st_read(province_shapefile_path) %>%
  filter(idadmin1 %in% district_lookup$idadmin1)

# Primary model fit (full model with covariates + seroprevalence)
cat("Loading model fit...\n")
primary_fit  <- readRDS("output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds")
primary_draws <- primary_fit$draws

cat("Data loaded.\n")

#==============================================================================
# 2. COMPUTE INCIDENCE-BASED PRIORITY
#==============================================================================

cat("Computing incidence-based priority...\n")

# Mean reported incidence rate per 100,000 per year, averaged 2016-2024
incidence_district <- data_total %>%
  filter(year %in% years_data) %>%
  filter(idadmin2 %in% district_lookup$idadmin2) %>% 
  left_join(pop_all, by = c("district_idx", "idadmin2", "admin1", "admin2", "year")) %>%
  group_by(district_idx, idadmin2, admin1, admin2) %>%
  summarise(
    mean_cases     = mean(cases, na.rm = TRUE),
    mean_pop       = mean(pop, na.rm = TRUE),
    mean_incidence = mean(cases / pop * 100000, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(district_lookup %>% select(district_idx, admin1_label), by = "district_idx") %>%
  mutate(
    # Quantile rank (1 = lowest, 0 = highest)
    incidence_quantile = percent_rank(mean_incidence),
    # Binary priority: top quartile = high priority
    incidence_priority = incidence_quantile >= INCIDENCE_QUANTILE
  )

cat(paste0("  High incidence districts (top 25%): ",
           sum(incidence_district$incidence_priority), " / ", n_districts, "\n"))

#==============================================================================
# 3. COMPUTE MODEL-BASED SERO9 PRIORITY
#==============================================================================

cat("Computing model-based sero9 estimates (this may take a few minutes)...\n")

sero9_estimates <- map_dfr(1:n_districts, function(d) {

  n_draws    <- ndraws(primary_draws)
  sample_idx <- sample(1:n_draws, min(2000, n_draws))

  foi_samples <- matrix(0, nrow = length(sample_idx), ncol = 9)

  for (age in 1:9) {
    exposure_year <- 2024 - 9 + age - 1

    if (exposure_year >= 2016 && exposure_year <= 2024) {
      year_idx   <- exposure_year - 2015
      param_name <- paste0("lam_t[", d, ",", year_idx, "]")
      foi_samples[, age] <- as.vector(primary_draws[, , param_name])[sample_idx]
    } else if (exposure_year >= 2006 && exposure_year <= 2015) {
      recent_idx <- 2016 - exposure_year
      param_name <- paste0("lam_H_recent[", d, ",", recent_idx, "]")
      foi_samples[, age] <- as.vector(primary_draws[, , param_name])[sample_idx]
    } else {
      foi_samples[, age] <- as.vector(primary_draws[, , "lam_H_constant"])[sample_idx]
    }
  }

  cumulative_foi   <- rowSums(foi_samples)
  seroprev_samples <- 1 - exp(-4 * cumulative_foi)

  tibble(
    district_idx   = d,
    seroprev_median = median(seroprev_samples),
    seroprev_lo95   = quantile(seroprev_samples, 0.025),
    seroprev_hi95   = quantile(seroprev_samples, 0.975),
    prob_above_60   = mean(seroprev_samples > WHO_SERO_THRESHOLD)
  )
}) %>%
  left_join(district_lookup, by = "district_idx") %>%
  mutate(
    admin1_label  = factor(province_labels[admin1], levels = province_order),
    # Model-based priority: median sero9 > 60% (WHO threshold)
    model_priority = seroprev_median > WHO_SERO_THRESHOLD
  )

cat(paste0("  Model high priority districts (median sero9 > 60%): ",
           sum(sero9_estimates$model_priority), " / ", n_districts, "\n"))

#==============================================================================
# 4. COMBINE AND CLASSIFY AGREEMENT
#==============================================================================

cat("Classifying agreement between approaches...\n")

# Merge the two prioritisation approaches
prioritisation <- sero9_estimates %>%
  left_join(
    incidence_district %>% select(district_idx, mean_incidence, incidence_quantile, incidence_priority),
    by = "district_idx"
  ) %>%
  mutate(
    agreement = case_when(
      model_priority  & incidence_priority  ~ "Both high priority",
      !model_priority & !incidence_priority ~ "Both low priority",
      model_priority  & !incidence_priority ~ "Model high, incidence low",
      !model_priority & incidence_priority  ~ "Model low, incidence high"
    ),
    agreement = factor(agreement, levels = c(
      "Both high priority",
      "Both low priority",
      "Model high, incidence low",
      "Model low, incidence high"
    ))
  )

# Agreement summary
agreement_summary <- prioritisation %>%
  count(agreement) %>%
  mutate(pct = round(100 * n / sum(n), 1))

cat("\nAgreement summary:\n")
print(agreement_summary)

#==============================================================================
# 5. FIGURES
#==============================================================================

# Agreement color palette
agreement_colors <- c(
  "Both high priority"       = "#1a9850",  # green  — clear priority
  "Both low priority"        = "#d3d3d3",  # light grey — clear non-priority
  "Model high, incidence low" = "#386cb0", # blue   — missed by incidence
  "Model low, incidence high" = "#ef3b2c"  # red    — false positive by incidence
)

#------------------------------------------------------------------------------
# Panel A: Scatter — incidence rate vs sero9 median, colored by agreement
#------------------------------------------------------------------------------

cat("Creating scatter plot...\n")

# Quantile thresholds for reference lines on scatter
incidence_threshold_val <- quantile(prioritisation$mean_incidence, INCIDENCE_QUANTILE)

fig_scatter <- prioritisation %>%
  ggplot(aes(x = mean_incidence, y = seroprev_median, color = agreement)) +
  # Threshold reference lines
  geom_vline(xintercept = incidence_threshold_val, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  geom_hline(yintercept = WHO_SERO_THRESHOLD, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  # Quadrant labels
  annotate("text", x = incidence_threshold_val * 1.6, y = 0.95,
           label = "Both high", size = 2.8, color = "#1a9850", fontface = "bold") +
  annotate("text", x = incidence_threshold_val * 0.25, y = 0.95,
           label = "Missed by incidence", size = 2.8, color = "#386cb0", fontface = "bold") +
  annotate("text", x = incidence_threshold_val * 1.6, y = 0.10,
           label = "False positive\nby incidence", size = 2.8, color = "#ef3b2c", fontface = "bold") +
  annotate("text", x = incidence_threshold_val * 0.25, y = 0.10,
           label = "Both low", size = 2.8, color = "gray40", fontface = "bold") +
  # Points
  geom_point(aes(shape = admin1_label), size = 2, alpha = 0.75) +
  scale_color_manual(values = agreement_colors, name = "Agreement") +
  scale_shape_manual(
    values = c("Banten" = 16, "Jakarta" = 17, "West Java" = 15,
               "Central Java" = 18, "Yogyakarta" = 8, "East Java" = 16, "Bali" = 17),
    name = "Province"
  ) +
  scale_x_continuous(labels = scales::comma, name = "Mean incidence rate (per 100,000) - in log",transform="log") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1),
                     name = "Median sero9 (model estimate)") +
  theme_Publication(base_size = 8) +
  labs(tag = "A") +
  theme(legend.position = "bottom",
        legend.box = "vertical",
        legend.key.size = unit(0.4, "cm"))

#------------------------------------------------------------------------------
# Panel B: Scatter — incidence quantile vs prob_above_60, colored by agreement
# (Both axes 0–1 scale for direct comparability)
#------------------------------------------------------------------------------

fig_scatter_quantile <- prioritisation %>%
  ggplot(aes(x = incidence_quantile, y = prob_above_60, color = agreement)) +
  geom_vline(xintercept = INCIDENCE_QUANTILE, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  geom_hline(yintercept = 0.50, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  geom_point(aes(shape = admin1_label), size = 2, alpha = 0.75) +
  scale_color_manual(values = agreement_colors, name = "Agreement") +
  scale_shape_manual(
    values = c("Banten" = 16, "Jakarta" = 17, "West Java" = 15,
               "Central Java" = 18, "Yogyakarta" = 8, "East Java" = 16, "Bali" = 17),
    name = "Province"
  ) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1),
                     name = "Incidence percentile rank") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1),
                     name = "P(sero9 > 60%)") +
  theme_Publication(base_size = 8) +
  labs(tag = "B") +
  theme(legend.position = "bottom",
        legend.box = "vertical",
        legend.key.size = unit(0.4, "cm"))

#------------------------------------------------------------------------------
# Panel C: Map of agreement (if shapefile available)
#------------------------------------------------------------------------------

if (shapefile_available) {

  fig_map_agreement <- district_sf %>%
    left_join(prioritisation %>% select(idadmin2, agreement), by = "idadmin2") %>%
    ggplot() +
    geom_sf(aes(fill = agreement), color = "white", size = 0.1) +
    geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
    scale_fill_manual(
      values = agreement_colors,
      name   = "Agreement",
      drop   = FALSE
    ) +
    theme_Publication(base_size = 8) +
    labs(tag = "C") +
    theme(
      legend.position  = "bottom",
      legend.box       = "vertical",
      legend.key.size  = unit(0.4, "cm"),
      axis.text.x      = element_blank(),
      axis.text.y      = element_blank(),
      axis.ticks       = element_blank(),
      panel.grid       = element_blank()
    ) +
    guides(fill = guide_legend(ncol = 2))

} else {

  fig_map_agreement <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "Agreement map\n(requires shapefile)", size = 4) +
    theme_void() + labs(tag = "C")

}

#------------------------------------------------------------------------------
# Panel D: Bar chart — districts by agreement category, faceted by province
#------------------------------------------------------------------------------

fig_bar_province <- prioritisation %>%
  count(admin1_label, agreement) %>%
  ggplot(aes(x = admin1_label, y = n, fill = agreement)) +
  geom_col(position = "stack", width = 0.7) +
  scale_fill_manual(values = agreement_colors, name = "Agreement") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 8)) +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Number of districts", tag = "D") +
  theme(
    legend.position = "bottom",
    legend.box      = "horizontal",
    legend.key.size = unit(0.4, "cm"),
    axis.text.x     = element_text(angle = 0, hjust = 0.5)
  ) +
  guides(fill = guide_legend(nrow = 2))

#==============================================================================
# 6. COMPOSE AND SAVE
#==============================================================================

cat("Composing figures...\n")

# Figure 1: Scatter plots (A | B)
fig_scatter_combined <- (fig_scatter | fig_scatter_quantile) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.box = "vertical")

ggsave("figures/exploratory/incidence_vs_sero_scatter.pdf",
       fig_scatter_combined, width = 18.4, height = 10, units = "cm")
ggsave("figures/exploratory/incidence_vs_sero_scatter.png",
       fig_scatter_combined, width = 18.4, height = 10, units = "cm", dpi = 300)

cat("Saved: incidence_vs_sero_scatter\n")

# Figure 2: Map + bar (C / D)
fig_maps_combined <- fig_map_agreement / fig_bar_province +
  plot_layout(heights = c(1.4, 1))

ggsave("figures/exploratory/incidence_vs_sero_maps.pdf",
       fig_maps_combined, width = 18.4, height = 18, units = "cm")
ggsave("figures/exploratory/incidence_vs_sero_maps.png",
       fig_maps_combined, width = 18.4, height = 18, units = "cm", dpi = 300)

cat("Saved: incidence_vs_sero_maps\n")

#==============================================================================
# 7. SUMMARY TABLE
#==============================================================================

prioritisation_table <- prioritisation %>%
  select(
    district_idx, idadmin2, admin1, admin2, admin1_label,
    seroprev_median, seroprev_lo95, seroprev_hi95, prob_above_60,
    mean_incidence, incidence_quantile,
    model_priority, incidence_priority, agreement
  ) %>%
  arrange(admin1_label, desc(seroprev_median))

write_csv(prioritisation_table, "output/tables/prioritisation_agreement.csv")

cat("Saved: output/tables/prioritisation_agreement.csv\n")

# Print key numbers for discussion
cat("\n=== KEY NUMBERS ===\n")
cat(paste0("Total districts: ", n_districts, "\n"))
cat(paste0("Model high priority (median sero9 > 60%): ",
           sum(prioritisation$model_priority), "\n"))
cat(paste0("Incidence high priority (top 25% by rate): ",
           sum(prioritisation$incidence_priority), "\n"))
cat("\nAgreement breakdown:\n")
print(agreement_summary)

missed <- prioritisation %>% filter(agreement == "Model high, incidence low")
false_pos <- prioritisation %>% filter(agreement == "Model low, incidence high")

cat(paste0("\nDistricts MISSED by incidence (model high, incidence low): ",
           nrow(missed), "\n"))
cat("  Provinces: ", paste(table(missed$admin1_label), collapse = ", "),
    paste0("(", names(table(missed$admin1_label)), ")"), "\n")

cat(paste0("\nFalse positives by incidence (model low, incidence high): ",
           nrow(false_pos), "\n"))
cat("  Provinces: ", paste(table(false_pos$admin1_label), collapse = ", "),
    paste0("(", names(table(false_pos$admin1_label)), ")"), "\n")

cat("\nDone.\n")
