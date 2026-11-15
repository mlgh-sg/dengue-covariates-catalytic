#==============================================================================
# FIGURES 3–8: REAL DATA (Java-Bali, 7 provinces, 128 districts, 2016–2024)
#==============================================================================
#
#   Fig 3: study overview — map, reported cases, incidence, serosurvey locations
#   Fig 4: baseline FOI and reporting rate (all models), covariate effects
#   Fig 5: FOI trajectories by province and map of mean FOI
#   Fig 6: reporting rate map, by province, gamma, vs surveillance capacity
#   Fig 7: seroprevalence validation (A: all surveys, B: held-out surveys) and
#          vaccine eligibility (C: sero9 map, D: P(sero9 > 60%) map, E: priority quadrants)
#   Fig 8: incidence-based vs model-based prioritisation (strict criterion, matched K)
#
# Sero9 = seroprevalence at age 9 at the END of 2024 (exposure 2016–2024),
# i.e. the cohort eligible for a 2025 rollout.
#
# Prioritisation (Fig 8): model priority = median sero9 > 60% AND P(sero9 > 60%) > 75%.
# Incidence priority = the K highest-incidence districts, K = number of model-priority
# districts (matched K), so both approaches select the same number of districts.
#
# HOW TO RUN: Source main/real-data-posteriors.R first (writes the cache), then
# Source this file (about 30 seconds, mostly maps).
#
# INPUTS:  output/cache/real_posteriors.rds, data/raw/*, data/shapefiles/*
# OUTPUTS: figures/main/fig3_* … fig8_* (.pdf/.png)
#          output/tables/prioritisation_agreement_strict.csv (district table)
#          output/tables/prioritisation_agreement_stats_strict.csv (K, overlap, chance, Spearman)
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETTINGS
#------------------------------------------------------------------------------

library(sf)
library(patchwork)
library(cowplot)

source("script/04-analysis/helpers/real-data-setup.R")
source("script/04-analysis/figure-numbers.R")

CACHE_FILE           <- "output/cache/real_posteriors.rds"
OUT_DIR              <- NULL    # NULL = figures/main; set a folder for test runs
TABLE_DIR            <- "output/tables"
SERO_THRESHOLD       <- 0.60    # WHO threshold
MODEL_PROB_THRESHOLD <- 0.75    # required P(sero9 > 60%) for "high priority"

#------------------------------------------------------------------------------
# 1. LOAD CACHE AND DATA
#------------------------------------------------------------------------------

rp <- readRDS(CACHE_FILE)

district_lookup <- load_district_lookup()
pop             <- load_population(district_lookup)
cases           <- load_cases(district_lookup)
incidence       <- load_incidence_district(cases, pop)
shp             <- load_shapefiles(district_lookup)
district_sf     <- shp$district_sf
province_sf     <- shp$province_sf
sero_surveys    <- load_sero_surveys(district_lookup)

# Common map theme: no axes or grid
theme_map_clean <- theme(axis.text = element_blank(), axis.ticks = element_blank(),
                         axis.title = element_blank(), axis.line = element_blank(),
                         panel.grid.major = element_blank(), panel.grid.minor = element_blank())

#==============================================================================
# FIGURE 3: STUDY OVERVIEW & DATA AVAILABILITY
#==============================================================================

# Panel A: study area
fig3_map <- ggplot(district_sf) +
  geom_sf(aes(fill = admin1_label), color = "white", size = 0.1) +
  scale_fill_manual(values = PROVINCE_COLORS) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  theme_Publication(base_size = 11) +
  labs(fill = "Provinces", tag = "A") +
  # Legend inside the map, in the sea north of Java (small keys so it clears the coast)
  theme(legend.position = "inside", legend.position.inside = c(0.63, 0.9),
        legend.background = element_rect(fill = "transparent"),
        legend.title = element_text(size = 9), legend.text = element_text(size = 8),
        legend.key.size = unit(0.35, "cm")) +
  guides(fill = guide_legend(nrow = 2))

# Panels B & C: reported cases and incidence by province
cases_by_province_year <- cases %>%
  group_by(admin1, admin1_label, year) %>%
  summarise(cases = sum(cases), .groups = "drop") %>%
  left_join(pop %>% group_by(admin1, year) %>% summarise(pop = sum(pop), .groups = "drop"),
            by = c("admin1", "year")) %>%
  mutate(incidence = cases / pop * 1e5)

fig3_cases <- ggplot(cases_by_province_year,
                     aes(x = year, y = cases, col = admin1_label, group = admin1_label)) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = PROVINCE_COLORS) +
  scale_y_continuous(labels = scales::comma) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Reported cases", col = NULL, tag = "B") +
  theme(legend.position = "none", axis.title.y = element_text(size = 9))

fig3_incidence <- ggplot(cases_by_province_year,
                         aes(x = year, y = incidence, col = admin1_label, group = admin1_label)) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = PROVINCE_COLORS) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Incidence per 100,000", col = NULL, tag = "C") +
  theme(legend.position = "none", axis.title.y = element_text(size = 9))   # clear of tag C

fig3_legend <- get_legend(
  fig3_cases + guides(color = guide_legend(nrow = 1)) +
    theme(legend.position = "bottom", legend.title = element_blank(),
          legend.background = element_rect(fill = "transparent"))
)
fig3_middle <- (fig3_cases | fig3_incidence) / fig3_legend + plot_layout(heights = c(1, 0.1))

# Panel D: serosurvey locations (district centroids): year, sample size, fitted vs validation
district_centroids <- district_sf %>%
  st_make_valid() %>%
  st_centroid(of_largest_polygon = TRUE) %>%
  st_coordinates() %>%
  as.data.frame() %>%
  bind_cols(district_sf %>% st_drop_geometry() %>% select(district_idx)) %>%
  rename(lon = X, lat = Y)

# One point per survey: the 2014 national survey sites (fitted) and the held-out
# validation surveys (Kota Yogyakarta 2016, 2019 AWED, 2024 phase 5; Kota Denpasar 2020).
# Year = fieldwork year as labelled elsewhere (AWED 2018–19 -> 2019, phase 5 2023–24 -> 2024).
heldout_surveys <- load_heldout_surveys(sero_surveys, district_lookup)

survey_sites <- bind_rows(
  sero_surveys %>%
    filter(year == 2014) %>%
    group_by(district_idx, admin2, year) %>%
    summarise(total_tested = sum(tests), .groups = "drop") %>%
    mutate(role = "Fitted"),
  heldout_surveys %>%
    group_by(district_idx, admin2, year) %>%
    summarise(total_tested = sum(tests), .groups = "drop") %>%
    mutate(role = "Validation")
) %>%
  left_join(district_centroids, by = "district_idx") %>%
  mutate(lon_city = lon, lat_city = lat) %>%   # true centroid (for the leader lines)
  # Surveys sharing a district centroid are moved apart to stay visible:
  # Kota Denpasar 2014 to the west of 2020; the three Kota Yogyakarta surveys
  # side by side in the sea just south of the city, joined to it by a thin line
  mutate(lon = case_when(admin2 == "KOTA DENPASAR"   & year == 2014 ~ 115,
                         admin2 == "KOTA YOGYAKARTA" & year == 2016 ~ lon - 0.45,
                         admin2 == "KOTA YOGYAKARTA" & year == 2024 ~ lon + 0.45,
                         TRUE ~ lon),
         lat = if_else(admin2 == "KOTA YOGYAKARTA" & role == "Validation", -8.45, lat),
         size_cat = cut(total_tested, breaks = c(0, 200, 1000, Inf),
                        labels = c("~100", "300–550", "~1,800")),
         year     = factor(year))

fig3_serosurvey <- ggplot() +
  geom_sf(data = district_sf, fill = "gray95", color = "white", size = 0.3) +
  geom_sf(data = district_sf %>% filter(district_idx %in% survey_sites$district_idx),
          fill = "gray85", color = "white", size = 0.3) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  geom_segment(data = survey_sites %>% filter(lat != lat_city),
               aes(x = lon_city, y = lat_city, xend = lon, yend = lat),
               color = "gray40", linewidth = 0.3) +
  geom_point(data = survey_sites,
             aes(x = lon, y = lat, size = size_cat, color = year, shape = role), alpha = 0.8) +
  scale_size_manual(name = "Sample size", values = c("~100" = 2.5, "300–550" = 4.5, "~1,800" = 7)) +
  scale_color_manual(name = "Survey year",
                     values = c("2014" = "#ef3b2c", "2016" = "#386cb0", "2019" = "#984ea3",
                                "2020" = "#7fc97f", "2024" = "#fdb462")) +
  scale_shape_manual(name = "Purpose", values = c("Fitted" = 16, "Validation" = 17)) +
  theme_Publication(base_size = 11) +
  labs(tag = "D", x = NULL, y = NULL) +
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.spacing.y = unit(0.05, "cm")) +
  guides(color = guide_legend(order = 1, nrow = 1, override.aes = list(size = 3.5)),
         size  = guide_legend(order = 2, nrow = 1),
         shape = guide_legend(order = 3, nrow = 1, override.aes = list(size = 3.5)))

fig3 <- fig3_map / fig3_middle / fig3_serosurvey + plot_layout(heights = c(1, 1, 1))
save_fig(fig3, "study_overview", width = 17.8, height = 20.5, out_dir = OUT_DIR)

#==============================================================================
# FIGURE 4: FUNDAMENTAL MODEL ESTIMATES
#==============================================================================

# Panel A: baseline FOI (total, 4 serotypes) by year, all models
fig4a <- rp$baseline_foi_comparison %>%
  ggplot(aes(x = year, y = foi_median, color = model_label)) +
  geom_ribbon(aes(ymin = foi_q5, ymax = foi_q95, fill = model_label), alpha = 0.2, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_color_manual(values = MODEL_COLORS) +
  scale_fill_manual(values = MODEL_COLORS) +
  scale_x_continuous(breaks = YEARS_DATA) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Baseline FOI", color = NULL, fill = NULL, tag = "A") +
  theme(legend.position = "inside", legend.position.inside = c(0.5, 0.9),
        legend.background = element_rect(fill = "transparent")) +
  guides(color = guide_legend(ncol = 2), fill = guide_legend(ncol = 2))

# Panel B: baseline reporting rate, all models
fig4b <- rp$baseline_rho_comparison %>%
  mutate(model_label = factor(model_label, levels = MODEL_LABELS)) %>%
  ggplot(aes(x = model_label, y = rho_median, color = model_label)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = rho_q5, ymax = rho_q95), width = 0.3, linewidth = 0.8) +
  scale_color_manual(values = MODEL_COLORS) +
  scale_x_discrete(labels = c("Full model" = "Full\nmodel", "No covariates" = "No covariates",
                              "No seroprevalence" = "No\nseroprevalence",
                              "Case data only" = "Case data\nonly")) +
  scale_y_continuous(labels = scales::percent) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Baseline reporting rate", tag = "B") +
  theme(legend.position = "none")

# Panels C & D: covariate effects (models with covariates)
cov_labels <- c("ONI (prov)" = "ONI\n(province)", "Urbanisation (dist)" = "Urbanisation\n(district)",
                "Elevation (dist)" = "Elevation\n(district)", "Rainfall (dist)" = "Rainfall\n(district)",
                "Surveillance (dist)" = "Surveillance\n(district)",
                "Surveillance (prov)" = "Surveillance\n(province)")

plot_covariates <- function(df, tag) {
  df %>%
    mutate(covariate = factor(cov_labels[covariate], levels = cov_labels)) %>%
    ggplot(aes(x = covariate, y = median, color = model_label)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    geom_point(size = 3, position = position_dodge(width = 0.5)) +
    geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.3,
                  position = position_dodge(width = 0.5), linewidth = 0.8) +
    scale_color_manual(values = MODEL_COLORS) +
    theme_Publication(base_size = 11) +
    labs(x = NULL, y = "Coefficient estimate", color = NULL, tag = tag) +
    theme(legend.position = "bottom")
}
fig4c <- plot_covariates(rp$covariate_comparison %>% filter(type == "FOI"), "C")
fig4d <- plot_covariates(rp$covariate_comparison %>% filter(type == "Reporting"), "D")

fig4 <- (fig4a | fig4b) / ((fig4c | fig4d) + plot_layout(widths = c(1.65, 1))) +
  plot_layout(heights = c(1, 1))
save_fig(fig4, "fundamental_estimates", width = 17.8, height = 16, out_dir = OUT_DIR)

#==============================================================================
# FIGURE 5: FOI SPATIAL & TEMPORAL PATTERNS
#==============================================================================

# Panel A: district FOI trajectories (gray) and population-weighted province FOI (colour)
fig5a <- rp$foi_district %>%
  ggplot(aes(x = year, y = foi_median * 4, group = district_idx)) +
  geom_line(alpha = 0.3, linewidth = 0.3, color = "gray50") +
  geom_line(data = rp$foi_province,
            aes(x = year, y = foi_median * 4, color = admin1_label, group = admin1),
            linewidth = 0.8, inherit.aes = FALSE) +
  scale_color_manual(values = PROVINCE_COLORS) +
  scale_x_continuous(breaks = seq(2016, 2024, by = 2)) +
  facet_wrap(~admin1_label, ncol = 4) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "FOI", tag = "A") +
  theme(legend.position = "none", strip.text = element_text(size = 8.5, face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1))

# Panel B: map of mean FOI 2016–2024
fig5b <- district_sf %>%
  left_join(rp$foi_district_mean %>% select(idadmin2, foi_mean), by = "idadmin2") %>%
  ggplot() +
  geom_sf(aes(fill = foi_mean * 4), color = "white", size = 0.1) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  scale_fill_viridis_c(option = "rocket", name = "Mean FOI",
                       guide = guide_colorbar(barwidth = 15, barheight = 0.5)) +
  theme_Publication(base_size = 11) +
  labs(tag = "B") +
  theme(legend.position = "bottom")

fig5 <- fig5a / fig5b + plot_layout(heights = c(1, 1.1))
save_fig(fig5, "foi_patterns", width = 17.8, height = 15, out_dir = OUT_DIR)

#==============================================================================
# FIGURE 6: REPORTING RATE & SURVEILLANCE
#==============================================================================

# Panel A: reporting rate map
fig6a <- district_sf %>%
  left_join(rp$rho_district %>% select(idadmin2, rho_median), by = "idadmin2") %>%
  ggplot() +
  geom_sf(aes(fill = rho_median), color = "white", size = 0.1) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  scale_fill_viridis_c(option = "viridis", name = "Reporting rate", labels = scales::percent) +
  guides(fill = guide_colorbar(barwidth = 15, barheight = 0.5)) +
  theme_Publication(base_size = 11) +
  labs(tag = "A") +
  theme(legend.position = "bottom")

# Panels B & C: reporting rate and gamma by province
plot_by_province <- function(df, yvar, ylab, tag) {
  df %>%
    ggplot(aes(x = admin1_label, y = .data[[yvar]], fill = admin1_label)) +
    geom_boxplot(alpha = 0.9, outlier.shape = NA, width = 0.5) +
    geom_jitter(width = 0.2, alpha = 0.6, size = 1.25) +
    scale_fill_manual(values = PROVINCE_COLORS) +
    scale_x_discrete(limits = PROVINCE_ORDER) +
    scale_y_continuous(labels = scales::percent) +
    theme_Publication(base_size = 11) +
    labs(x = NULL, y = ylab, tag = tag) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
}
fig6b <- plot_by_province(rp$rho_district, "rho_median", "Reporting rate", "B")
fig6c <- plot_by_province(rp$gamma_district, "gamma_median", "Relative primary reporting", "C")

# Panel D: reporting rate vs surveillance capacity (Lim et al. 2025)
surveillance <- readRDS("data/raw/surveillance_admin2.rds") %>%
  filter(admin1 %in% PROVINCES_NAME) %>%
  transmute(idadmin2, surveillance_area_pct = surveillance_area_pct / 100)

fig6d <- rp$rho_district %>%
  left_join(surveillance, by = "idadmin2") %>%
  ggplot(aes(x = surveillance_area_pct, y = rho_median)) +
  geom_point(aes(color = admin1_label), size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = "black",
              linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = PROVINCE_COLORS, name = "Province") +
  scale_x_continuous(breaks = c(0.6, 0.8, 1.0), limits = c(0.6, 1.0), labels = c("0.6", "0.8", "1")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
  facet_wrap(~admin1_label, nrow = 1) +
  theme_Publication(base_size = 11) +
  labs(x = "Surveillance capacity", y = "Reporting rate", tag = "D") +
  theme(legend.position = "none")

fig6 <- fig6a / (fig6b | fig6c) / fig6d + plot_layout(heights = c(1, 0.75, 0.75))
save_fig(fig6, "reporting_rate", width = 17.8, height = 20, out_dir = OUT_DIR)

#==============================================================================
# FIGURE 7: SEROPREVALENCE VALIDATION & VACCINE ELIGIBILITY
#==============================================================================

# Panel A: predicted vs observed seroprevalence, fitted 2014 national survey only
# (the held-out surveys are shown in panel B)
sero_val <- rp$sero_validation %>% filter(year == 2014)
rsquared <- cor(sero_val$seroprev, sero_val$pred_median)^2
rmse     <- sqrt(mean((sero_val$seroprev - sero_val$pred_median)^2))

fig7a <- sero_val %>%
  mutate(age_group = cut(age_mid, breaks = c(0, 5, 10, 15, 100),
                         labels = c("0-4 yrs", "5-9 yrs", "10-14 yrs", "15+ yrs"))) %>%
  ggplot(aes(x = seroprev, y = pred_median)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.8) +
  geom_point(aes(color = age_group, size = tests), alpha = 0.6) +
  geom_errorbar(aes(ymin = pred_q5, ymax = pred_q95, color = age_group),
                alpha = 0.3, linewidth = 0.3) +
  scale_color_manual(values = c("0-4 yrs" = "#fdb462", "5-9 yrs" = "#386cb0",
                                "10-14 yrs" = "#7fc97f", "15+ yrs" = "#ef3b2c")) +
  # 2014 survey age groups hold 1–13 people (median 6)
  scale_size_continuous(range = c(0.8, 3.5), breaks = c(2, 5, 10)) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  annotate("text", x = 0.05, y = 0.95, hjust = 0, size = 3.5,
           label = paste0("R² = ", round(rsquared, 3), "\nRMSE = ", round(rmse, 3))) +
  theme_Publication(base_size = 11) +
  labs(x = "Observed seroprevalence", y = "Model-predicted seroprevalence",
       color = "Age group", size = "Sample size", tag = "A") +
  theme(legend.position = "inside", legend.position.inside = c(0.5, 0.125),
        legend.box = "vertical", legend.background = element_rect(fill = "transparent")) +
  guides(color = guide_legend(order = 1, nrow = 2, override.aes = list(size = 3)),
         size  = guide_legend(order = 2))

# Panel B: held-out serosurveys (Yogyakarta 2016/2019/2024, Denpasar 2020 adults)
# Facet labels: district and year only (drop the "(baseline)", "(AWED)", ... suffix)
heldout_observed  <- rp$heldout_observed  %>% mutate(study_label = str_remove(study_label, " \\(.*\\)$"))
heldout_predicted <- rp$heldout_predicted %>% mutate(study_label = str_remove(study_label, " \\(.*\\)$"))
study_levels      <- unique(heldout_predicted$study_label)

fig7b <- heldout_observed %>%
  mutate(study_label = factor(study_label, study_levels)) %>%
  ggplot(aes(x = age_mid)) +
  geom_ribbon(data = heldout_predicted %>% mutate(study_label = factor(study_label, study_levels)),
              aes(x = age, ymin = pred_q5, ymax = pred_q95), fill = "#386cb0", alpha = 0.3) +
  geom_line(data = heldout_predicted %>% mutate(study_label = factor(study_label, study_levels)),
            aes(x = age, y = pred_median), color = "#386cb0", linewidth = 0.8) +
  geom_point(aes(y = seroprev), size = 2, alpha = 0.7) +
  geom_errorbar(aes(ymin = seroprev_lower, ymax = seroprev_upper), width = 0.5, alpha = 0.5) +
  facet_wrap(~study_label, ncol = 1, scales = "free_x") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  theme_Publication(base_size = 11) +
  labs(x = "Age (years)", y = "Seroprevalence", tag = "B") +
  theme(strip.text = element_text(size = 8.5))

# Priority classification (used by panels D, E and Figure 8)
sero9 <- rp$sero9 %>%
  mutate(
    high_sero = sero9_median > SERO_THRESHOLD,
    high_prob = prob_above_threshold > MODEL_PROB_THRESHOLD,
    model_priority = high_sero & high_prob,
    quadrant = factor(case_when(
      high_sero & high_prob   ~ "High priority",
      high_sero & !high_prob  ~ "High sero, uncertain",
      !high_sero & high_prob  ~ "Low sero, high confidence",
      TRUE                    ~ "Low priority"),
      levels = c("High priority", "High sero, uncertain", "Low sero, high confidence", "Low priority")),
    prob_class = cut(prob_above_threshold, breaks = c(-Inf, 0.25, 0.50, 0.75, 0.90, Inf),
                     right = FALSE, labels = c("<25%", "25-50%", "50-75%", "75-90%", "≥90%")),
    prob_class = factor(prob_class, levels = rev(levels(prob_class)))
  )

# Panel C: map of median sero9 (end of 2024)
fig7c <- district_sf %>%
  left_join(sero9 %>% select(idadmin2, sero9_median), by = "idadmin2") %>%
  ggplot() +
  geom_sf(aes(fill = sero9_median), color = "white", size = 0.1) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  scale_fill_viridis_c(option = "magma", name = "Posterior median\nSero9",
                       labels = scales::percent, limits = c(0, 1),
                       guide = guide_colorbar(barwidth = 8, barheight = 0.5)) +
  theme_Publication(base_size = 11) +
  scale_y_continuous(breaks = -9:-5) +   # latitude every 1 degree (small map)
  labs(tag = "C") +
  theme(legend.position = "bottom")

# Panel D: map of P(sero9 > 60%)
fig7d <- district_sf %>%
  left_join(sero9 %>% select(idadmin2, prob_class), by = "idadmin2") %>%
  ggplot() +
  geom_sf(aes(fill = prob_class), color = "white", size = 0.1) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  scale_fill_manual(values = c("<25%" = "#d73027", "25-50%" = "#fc8d59", "50-75%" = "#fee090",
                               "75-90%" = "#91cf60", "≥90%" = "#1a9850"),
                    name = "P(Sero9 > 60%)", drop = FALSE) +
  theme_Publication(base_size = 11) +
  scale_y_continuous(breaks = -9:-5) +
  labs(tag = "D") +
  theme(legend.position = "bottom") +
  guides(fill = guide_legend(ncol = 2))

# Panel E: policy prioritisation quadrants
fig7e <- sero9 %>%
  ggplot(aes(x = sero9_median, y = prob_above_threshold)) +
  annotate("rect", xmin = SERO_THRESHOLD, xmax = 1, ymin = MODEL_PROB_THRESHOLD, ymax = 1,
           fill = "#91cf60", alpha = 0.15) +
  annotate("text", x = 0.8, y = 0.9, label = "High priority\n(vaccine eligible)",
           size = 3.5, fontface = "bold", color = "#1a9850") +
  annotate("text", x = 0.3, y = 0.9, label = "Low sero\nhigh confidence", size = 3.5, color = "gray30") +
  annotate("text", x = 0.8, y = 0.4, label = "High sero\nuncertain", size = 3.5, color = "gray30") +
  annotate("text", x = 0.3, y = 0.4, label = "Low priority", size = 3.5, color = "gray50") +
  geom_vline(xintercept = SERO_THRESHOLD, linetype = "dashed", color = "gray40", linewidth = 0.6) +
  geom_hline(yintercept = MODEL_PROB_THRESHOLD, linetype = "dashed", color = "gray40", linewidth = 0.6) +
  geom_point(aes(color = admin1_label), size = 2.5, alpha = 0.5) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_color_manual(values = PROVINCE_COLORS) +
  theme_Publication(base_size = 11) +
  labs(x = "Posterior median sero9", y = "Probability of sero9 > 60%", color = NULL, tag = "E") +
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(t = 0, unit = "pt")) +
  guides(color = guide_legend(nrow = 3))

fig7 <- free((fig7a | fig7b) + plot_layout(widths = c(1, 0.7))) /
  ((fig7c / fig7d) | fig7e) +
  plot_layout(heights = c(1, 0.7))
save_fig(fig7, "seroprevalence", width = 17.8, height = 22, out_dir = OUT_DIR)

#==============================================================================
# FIGURE 8: INCIDENCE-BASED VS MODEL-BASED PRIORITISATION (strict, matched K)
#==============================================================================

K_strict <- sum(sero9$model_priority)

prioritisation_strict <- sero9 %>%
  left_join(incidence, by = "district_idx") %>%
  left_join(rp$rho_district %>% select(district_idx, rho_median), by = "district_idx") %>%
  mutate(
    incidence_priority = incidence_rank <= K_strict,
    agreement = factor(case_when(
      model_priority  & incidence_priority  ~ "Both high priority",
      !model_priority & !incidence_priority ~ "Both low priority",
      model_priority  & !incidence_priority ~ "Missed by incidence",
      !model_priority & incidence_priority  ~ "False positive (incidence)"),
      levels = c("Both high priority", "Both low priority",
                 "Missed by incidence", "False positive (incidence)"))
  )

# Agreement statistics: overlap, chance expectation, rank correlation
overlap_strict <- sum(prioritisation_strict$model_priority & prioritisation_strict$incidence_priority)
agreement_stats_strict <- tibble(
  K              = K_strict,
  overlap        = overlap_strict,
  overlap_pct    = 100 * overlap_strict / K_strict,
  chance_pct     = 100 * K_strict / nrow(prioritisation_strict),
  spearman_rho   = cor(prioritisation_strict$sero9_median, prioritisation_strict$mean_incidence,
                       method = "spearman")
)
print(agreement_stats_strict)

agreement_colors <- c("Both high priority" = "#1a9850", "Both low priority" = "#d9d9d9",
                      "Missed by incidence" = "#386cb0", "False positive (incidence)" = "#ef3b2c")

# Incidence cut-off between the K-th and (K+1)-th district (geometric midpoint, log axis)
inc_sorted   <- sort(prioritisation_strict$mean_incidence, decreasing = TRUE)
inc_cut      <- sqrt(inc_sorted[K_strict] * inc_sorted[K_strict + 1])

# Panel A: incidence vs median sero9
fig8a <- prioritisation_strict %>%
  ggplot(aes(x = mean_incidence, y = sero9_median, color = agreement)) +
  geom_vline(xintercept = inc_cut, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_hline(yintercept = SERO_THRESHOLD, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_errorbar(aes(ymin = sero9_q5, ymax = sero9_q95), width = 0, alpha = 0.3, linewidth = 0.4) +
  geom_point(size = 2, alpha = 0.75) +
  scale_color_manual(values = agreement_colors, name = "Classification") +
  scale_x_continuous(labels = scales::comma, transform = "log10",
                     name = "Mean reported incidence rate (per 100,000)") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), name = "Median sero9") +
  theme_Publication(base_size = 11) +
  labs(tag = "A") +
  theme(legend.position = "none")

# Panel B: map of agreement
fig8b <- district_sf %>%
  left_join(prioritisation_strict %>% select(idadmin2, agreement), by = "idadmin2") %>%
  ggplot() +
  geom_sf(aes(fill = agreement), color = "white", size = 0.1) +
  geom_sf(data = province_sf, fill = NA, color = "gray40", size = 0.5) +
  scale_fill_manual(values = agreement_colors, name = "Classification", drop = FALSE) +
  scale_y_continuous(breaks = -9:-5) +   # latitude every 1 degree (small map)
  theme_Publication(base_size = 11) +
  labs(tag = "B") +
  theme(legend.position = "none")

# Panel C: agreement by province
fig8c <- prioritisation_strict %>%
  count(admin1_label, agreement) %>%
  ggplot(aes(x = admin1_label, y = n, fill = agreement)) +
  geom_col(position = "stack", width = 0.7) +
  scale_fill_manual(values = agreement_colors, name = "Classification") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 8)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Number of districts", tag = "C") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

# Panel D: reporting rate by agreement category
fig8d <- prioritisation_strict %>%
  ggplot(aes(x = agreement, y = rho_median, fill = agreement)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.4, color = "gray30") +
  scale_fill_manual(values = agreement_colors, name = "Classification") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 12)) +
  scale_y_continuous(labels = scales::percent, name = "Estimated reporting rate") +
  theme_Publication(base_size = 11) +
  labs(x = NULL, tag = "D") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

fig8_legend <- get_legend(fig8a + theme(legend.position = "bottom") +
                            guides(color = guide_legend(nrow = 1, override.aes = list(size = 3))))

fig8 <- ((fig8a | fig8b) / free(fig8c | fig8d) / fig8_legend) +
  plot_layout(heights = c(0.4, 1, 0.1))
save_fig(fig8, "prioritisation_misalignment", width = 17.8, height = 14, out_dir = OUT_DIR)

# District table for the text and supplement
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)
write_csv(prioritisation_strict %>%
            select(district_idx, idadmin2, admin1, admin2, admin1_label, sero9_median, sero9_q5,
                   sero9_q95, prob_above_threshold, mean_incidence, incidence_rank, rho_median,
                   model_priority, incidence_priority, agreement) %>%
            arrange(admin1_label, desc(sero9_median)),
          file.path(TABLE_DIR, "prioritisation_agreement_strict.csv"))

# Agreement statistics for the text (K, overlap, chance expectation K/128, Spearman)
write_csv(agreement_stats_strict, file.path(TABLE_DIR, "prioritisation_agreement_stats_strict.csv"))
