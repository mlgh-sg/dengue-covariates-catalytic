//=======================================================================================
// HIERARCHICAL DENGUE CATALYTIC MODEL - GENERATED QUANTITIES FOR LOO/ELPD
//=======================================================================================
//
// PURPOSE:
// --------
// This is a generated quantities (GQ) version of the main Stan model, designed
// for post-hoc computation of pointwise log-likelihoods for LOO/ELPD model
// comparison using CmdStanR's $generate_quantities() method.
//
// USAGE:
// ------
// gq_model <- cmdstan_model("model/bayesian-hierarchical-catalytic-model-covariates-gq.stan")
//
// gq <- gq_model$generate_quantities(
//   fitted_params = fit$draws(),
//   data = stan_data
// )
//
// Then extract log-likelihoods and pass to loo::loo() in R:
//
//   log_lik_age   <- gq$draws("log_lik_age")   # age-stratified case log-lik
//   log_lik_total <- gq$draws("log_lik_total")  # aggregate case log-lik
//   log_lik_sero  <- gq$draws("log_lik_sero")   # seroprevalence log-lik (if applicable)
//
// For LOO on case data only (comparable across all 4 models):
//   Subset valid observations (age_stratified == 1 or == 0) and combine into
//   a single [n_draws x n_obs] matrix before passing to loo::loo().
//
// CHANGES FROM ORIGINAL:
// ----------------------
// 1. model block removed (empty - no likelihood, no priors needed)
// 2. generated quantities replaced with:
//    - log_lik_age[nD_total, nT_total, nA_max]:
//        Pointwise log-likelihood for age-stratified case observations
//        (non-zero only where age_stratified[d,t] == 1)
//    - log_lik_total[nD_total, nT_total]:
//        Pointwise log-likelihood for aggregate case observations
//        (non-zero only where age_stratified[d,t] == 0)
//    - log_lik_sero[n_surveys, nA_sero_max]:
//        Pointwise log-likelihood for seroprevalence observations
//        (zero array if n_surveys == 0)
//
// NOTE: Entries corresponding to missing data (age_stratified == -1) or
// unused age groups (a > nA[d]) are set to 0. Filter these out in R
// before passing to loo::loo().
//
// AUTHOR: Bimandra Djaafara
//=======================================================================================

// IMMUNITY, INCIDENCE AND POPULATION:
// ------------------------------------
// Identical to the main model (model/bayesian-hierarchical-catalytic-model-covariates.stan;
// see its header): immunity is stepped one year at a time with exact per-year infection
// probabilities, primary = susc * (1 - exp(-4 lam)), secondary = mono * (1 - exp(-3 lam)),
// at most one infection per person per year; expected cases are population-weighted
// over single ages using pop_age[d, t, age+1] (ages 0-99). Historical FOI: national
// profile shifted by one level per district for the whole pre-surveillance period
// (lam_H_recent[d, k] and lam_H_constant_d[d]).
//==============================================================================

data {

  // Basic dimensions
  int nP;                           // Number of provinces
  int nD_total;                     // Total districts across all provinces
  array[nP] int nD;                 // Districts per province

  // District-level time and age specifications
  array[nD_total] int nA;           // Number of age groups per district
  int nA_max;                       // max(nA)
  int nT_total;                     // Number of years of data (same for all districts)
  array[nD_total] int province_idx; // Province index for each district

  // Data arrays - now indexed by district directly
  array[nD_total, nT_total, nA_max] int cases_by_age;  // Age-stratified cases
  array[nD_total, nT_total] int cases_total;           // Aggregated cases
  array[nD_total, nT_total, 100] real<lower=0> pop_age; // Population by single-year age: [d, t, age+1], ages 0-99

  // Age limits - district-specific
  array[nD_total, 2, nA_max] int ageLims;  // [district, lower/upper, age_group]

  // Time indexing - maps year indices to calendar years or absolute time
  // Helps track which years are withage vs noage
  array[nD_total, nT_total] int age_stratified;    // 1 if age data, 0 if aggregated

  // Historical FOI
  int hist_length;

  // Covariates - already district-indexed, but adjust time dimension
  // Covariate flags - 0 means not using covariates
  int n_X_prov;
  int n_X_dist;
  // FOI model - even not using covariate, still need to provide dummy covariates
  // can use the 'prepare_stan_covariates' R function to generate dummy covariates and other parameters related to covariates
  int n_X_prov_dim;
  int n_X_dist_dim;
  array[n_X_prov_dim, nT_total, nP] real X_prov;
  array[n_X_dist_dim, nT_total, nD_total] real X_dist;

  // Reporting rate model
  // if not using covariate for reporting rate - input vector of 0 with length nP and nD_total
  array[nP] real surv_cap_prov;
  array[nD_total] real surv_cap_dist;

  // SEROPREVALENCE SURVEY DATA
  int n_surveys;                              // Number of seroprevalence surveys
  // When n_surveys = 0: provide dummy arrays with dimensions [1, ...]
  // When n_surveys > 0: provide actual survey data

  array[max(1, n_surveys)] int survey_district;
  array[max(1, n_surveys)] int survey_year;
  array[max(1, n_surveys)] int nA_sero;
  int<lower=1> nA_sero_max;  // Always >= 1, even if no surveys

  array[max(1, n_surveys), max(1, nA_sero_max)] int sero_positive;
  array[max(1, n_surveys), max(1, nA_sero_max)] int sero_n;
  array[max(1, n_surveys), 2, max(1, nA_sero_max)] int seroLims;

  // Case data timing
  int first_year_data;                        // Calendar year or absolute time of first case data (e.g, 2011)

}

parameters {

  // Base FOI at the province level
  array[nT_total] real baseline_foi_logit;      // national baseline FoI on logit scale over time
  real<lower=0> sigma_baseline_foi;         // SD for temporal variation in national FoI

  // Historical FOI - minimal structure + non-centered parameterisation (on logit)
  real<lower=0, upper=0.15> lam_H_constant;
  vector[nD_total] lam_H_recent_dist_raw;          // District history level (standard normal), shared by the whole history
  array[10] real mu_lam_H_recent_logit;             // National recent-history profile by year (logit scale)
  real<lower=0> sigma_lam_H_recent_logit;           // Between-district SD of the history level (logit scale)

  // Province-level FoI covariate effects
  array[n_X_prov_dim] real alpha_X_prov;            // Province-level covariate effects

  // Simplified district-level effects (single coefficients)
  array[n_X_dist_dim] real alpha_X_dist;            // Single district covariate effects

  // AR(2) parameters (adapted from weekly_* to yearly_*) - partially non-centered
  real<lower=0> yearly_sd;
  real<lower=-0.99, upper=0.99> yearly_rho;   // φ₁ (first-order coefficient)
  real<lower=-0.99, upper=0.99> yearly_rho1;  // φ₂ (second-order coefficient)

  // District-specific yearly effects - non-centered for t >= 3
  array[2, nD_total] real yearly_effect_init;          // First 2 time points (centered)
  array[nT_total-2, nD_total] real yearly_effect_raw;  // Rest (non-centered)

  // reporting parameters
  // surveillance capability effects on reporting
  real baseline_rho_logit;                    // global baseline reporting rate (logit scale)
  real alpha_surv_prov;                       // province-level surveillance effect
  real alpha_surv_dist;                       // Single district surveillance effect

  // District reporting residuals/varying intercepts (hierarchical by province) - non-centered
  array[nD_total] real epsilon_rho_raw;    // District-specific reporting residuals
  real<lower=0> sigma_epsilon_rho;         // Province-specific SD for district residuals

  // relative reporting - non-centered
  array[nP] real gamma_prov_raw;                // Province-level gamma, non-centred (standard normal)
  array[nD_total] real gamma_raw;               // non-centered part (standard normal)
  real<lower=0> sigma_prov_gamma_logit;         // SD for province effects on logit scale
  array[nP] real<lower=0> sigma_gamma_logit;    // SD for district effects on logit scale

  // overdispersion parameters
  real<lower=0> phi_withage_inv;
  real<lower=0> phi_noage_inv;

}

transformed parameters {

  // Keep these - important for later analysis
  array[nD_total, nT_total] real<lower=0,upper=0.25> lam_t;
  real<lower=0> phi_withage = 1.0 / phi_withage_inv;
  real<lower=0> phi_noage = 1.0 / phi_noage_inv;
  array[nD_total] real<lower=0,upper=1> rho;

  // Expected cases
  array[nD_total, nT_total, nA_max] real<lower=0> Ecases;
  array[nD_total, nT_total] real<lower=0> Ecases_total;

  // Non-centered parameters
  array[nD_total, 10] real<lower=0, upper=0.15> lam_H_recent;
  vector<lower=0, upper=0.15>[nD_total] lam_H_constant_d;   // District constant-era FOI (>10 years before data)
  array[nT_total, nD_total] real yearly_effect;
  array[nD_total] real epsilon_rho;
  array[nP] real gamma_prov_logit;              // Province-level gamma on logit scale = -1.39 + sigma_prov_gamma_logit * gamma_prov_raw
  array[nP] real<lower=0,upper=1> gamma_prov;
  array[nD_total] real<lower=0,upper=1> gamma;

  // Historical FOI: national profile + one level shift per district, applied to
  // both the recent decade and the constant era (district-specific timing is not
  // identified by case data, which only inform cumulative pre-surveillance
  // exposure by age)
  for(d in 1:nD_total) {
    real shift_d = sigma_lam_H_recent_logit * lam_H_recent_dist_raw[d];
    for(t in 1:10) {
      // Transform back: maps lam_H_recent → (0, 0.15)
      lam_H_recent[d, t] = 0.15 * inv_logit(mu_lam_H_recent_logit[t] + shift_d);
    }
    lam_H_constant_d[d] = 0.15 * inv_logit(logit(lam_H_constant / 0.15) + shift_d);
  }

  // AR(2) yearly effects - transform from raw
  // First two time points stay centered
  for(d in 1:nD_total) {
    yearly_effect[1, d] = yearly_effect_init[1, d];
    yearly_effect[2, d] = yearly_effect_init[2, d];
  }

  // Remaining time points use non-centered parameterization
  {
    real ar_sd = yearly_sd * sqrt(1 - pow(yearly_rho, 2) - pow(yearly_rho1, 2)
                                   - 2 * pow(yearly_rho, 2) * yearly_rho1 / (1 - yearly_rho1));

    for(d in 1:nD_total) {
      for(t in 3:nT_total) {
        real ar_mean = yearly_effect[t-1, d] * yearly_rho + yearly_effect[t-2, d] * yearly_rho1;
        yearly_effect[t, d] = ar_mean + ar_sd * yearly_effect_raw[t-2, d];
      }
    }
  }

  // District reporting residuals - transform from raw
  for(d in 1:nD_total) {
    epsilon_rho[d] = sigma_epsilon_rho * epsilon_rho_raw[d];
  }

  // Relative reporting gamma - non-centered from logit transformation
  for(p in 1:nP) {
    gamma_prov_logit[p] = -1.39 + sigma_prov_gamma_logit * gamma_prov_raw[p];   // non-centred
    gamma_prov[p] = inv_logit(gamma_prov_logit[p]);
  }

  for(d in 1:nD_total) {
    int p = province_idx[d];
    real gamma_logit_d = gamma_prov_logit[p] + sigma_gamma_logit[p] * gamma_raw[d];
    gamma[d] = inv_logit(gamma_logit_d);
  }

  // FOI model
  for(d in 1:nD_total) {
    int p = province_idx[d];

    for(t in 1:nT_total) {
      // District-level linear predictor
      real district_linear = yearly_effect[t, d];

      // Add province-level covariates
      for (k in 1:n_X_prov){
        district_linear += X_prov[k, t, p] * alpha_X_prov[k];
      }

      // Add district-level covariates
      for (k in 1:n_X_dist){
        district_linear += X_dist[k, t, d] * alpha_X_dist[k];
      }

      // Multiplicative structure: Global baseline * inv_logit(province + district effects)
      real foi_logit = baseline_foi_logit[t] + district_linear;
      lam_t[d, t] = inv_logit(foi_logit) * 0.25;

      // Numerical safeguard
      if (lam_t[d, t] < 1e-6) lam_t[d, t] = 1e-6;
    }
  }

  // Reporting rate model
  for(d in 1:nD_total) {
    int p = province_idx[d];

    // District-level rho at logit
    real rho_logit = baseline_rho_logit + alpha_surv_prov * surv_cap_prov[p] +
                     alpha_surv_dist * surv_cap_dist[d] + epsilon_rho[d];

    rho[d] = inv_logit(rho_logit);
  }

  // SEROPREVALENCE MODEL
  array[n_surveys > 0 ? n_surveys : 1, nA_sero_max > 0 ? nA_sero_max : 1] real<lower=0, upper=1> pred_seroprevalence;

  for(s in 1:(n_surveys > 0 ? n_surveys : 1)) {
    for(a in 1:(nA_sero_max > 0 ? nA_sero_max : 1)) {
      pred_seroprevalence[s, a] = 0;
    }
  }

  // LOCAL BLOCK: Huge intermediate matrices - not saved - just for calculations (smaller output size)
  // Can easily be reconstructed in R using posterior samples via accompanying functions
  {
    // These huge arrays are LOCAL - won't be saved
    array[nD_total, hist_length] real lam_H;

    // Initialise Ecases withage and noage
    for(d in 1:nD_total) {
      for(t in 1:nT_total) {
        for(a in 1:nA_max) {
          Ecases[d, t, a] = 0;
        }
        Ecases_total[d, t] = 0;
      }
    }

    // Construct historical FOI
    for(d in 1:nD_total) {
      for (t in 1:hist_length) {
        lam_H[d, t] = 0;
      }
      for (t in 1:10) {
        lam_H[d, t] = lam_H_recent[d, t];
      }
      for (t in 11:hist_length) {
        lam_H[d, t] = lam_H_constant_d[d];
      }
    }

    // POPULATION IMMUNITY, INCIDENCE AND EXPECTED CASES
    // ---------------------------------------------------
    // Vectors are indexed by single-year age: entry a+1 = age a (a = 0..99), where
    // age = calendar year - birth year. A cohort of age a at the start of a year
    // has had a years of exposure (birth year to the previous year).
    //
    // ONE-YEAR UPDATE (same for history and surveillance years), with FOI lam:
    //   inc1 = susc * (1 - exp(-4*lam))   primary infections (any of 4 serotypes)
    //   inc2 = mono * (1 - exp(-3*lam))   secondary infections (any of 3 remaining)
    //   susc_end = susc - inc1
    //   mono_end = mono - inc2 + inc1
    // The susceptible pool depletes within the year (exact probability of infection
    // at a constant hazard). Each person has at most one infection per year: a person
    // infected during the year is protected from other serotypes until the end of
    // the year (temporary cross-protection of at least ~1 year), so primary and
    // secondary infections are not counted in the same person-year.
    // susc follows the closed form exp(-4 * cumulative FOI), as in the seroprevalence
    // model. A first-order (Euler) alternative is given in comments at the end of the main model file.
    //
    // STAGES:
    //   1. Constant-FOI era (lam_H_constant_d[d], years 11..hist_length before data):
    //      district-specific level, computed once per district and exposure length
    //   2. Recent history (lam_H_recent[d, 10] ... lam_H_recent[d, 1], oldest first)
    //   3. Surveillance years t = 1..nT_total (lam_t[d, t]) -> expected cases
    // Cohorts age by one year between years; newborns enter fully susceptible.
    {
      int n_const = hist_length - 10;            // years of constant historical FOI
      
      for(d in 1:nD_total) {
        vector[100] susc;
        vector[100] mono;
        vector[n_const + 1] susc_const;          // entry n+1: after n constant-era years
        vector[n_const + 1] mono_const;
        
        // Stage 1: constant-FOI era for district d (scalar recurrence)
        susc_const[1] = 1;
        mono_const[1] = 0;
        for (n in 1:n_const) {
          real new_prim = susc_const[n] * (1 - exp(-4*lam_H_constant_d[d]));
          real new_sec  = mono_const[n] * (1 - exp(-3*lam_H_constant_d[d]));
          susc_const[n+1] = susc_const[n] - new_prim;
          mono_const[n+1] = mono_const[n] - new_sec + new_prim;
        }
        
        // Immunity at the start of the recent-history period (10 years before data):
        // a cohort of age b has had min(b, n_const) years of constant FOI
        for (b in 0:99) {
          int n = min(b, n_const);
          susc[b+1] = susc_const[n+1];
          mono[b+1] = mono_const[n+1];
        }
        
        // Stage 2: recent history, oldest year first (k = 1 -> lam_H_recent[d, 10])
        for (k in 1:10) {
          real lam = lam_H_recent[d, 11 - k];
          vector[100] inc1 = susc * (1 - exp(-4*lam));
          vector[100] inc2 = mono * (1 - exp(-3*lam));
          susc = append_row(1, (susc - inc1)[1:99]);
          mono = append_row(0, (mono - inc2 + inc1)[1:99]);
        }
        // susc, mono now hold immunity at the start of the first surveillance year
        
        // Stage 3: surveillance years
        for (t in 1:nT_total) {
          real lam = lam_t[d, t];
          
          // >>> STEP-AND-INCIDENCE START (first-order alternative: see end of main model file)
          vector[100] inc1 = susc * (1 - exp(-4*lam));
          vector[100] inc2 = mono * (1 - exp(-3*lam));
          vector[100] susc_end = susc - inc1;
          vector[100] mono_end = mono - inc2 + inc1;
          // <<< STEP-AND-INCIDENCE END
          
          // Expected reported cases: population-weighted over single ages in each age group
          // pop_age[d, t, a+1] = population of age a (spread uniformly within census age bands)
          for(a in 1:nA[d]) {
            int lo = ageLims[d, 1, a] + 1;
            int hi = ageLims[d, 2, a] + 1;
            Ecases[d, t, a] = rho[d] * dot_product(inc2[lo:hi] + gamma[d] * inc1[lo:hi],
                                                   to_vector(pop_age[d, t, lo:hi]));
          }
          Ecases_total[d, t] = sum(Ecases[d, t, 1:nA[d]]);
          
          // Age cohorts by one year for the start of year t+1
          susc = append_row(1, susc_end[1:99]);
          mono = append_row(0, mono_end[1:99]);
        }
      }
    }
    
    // Calculate seroprevalence for each survey
    if (n_surveys > 0) {
      for(s in 1:n_surveys) {
        int d = survey_district[s];
        int survey_t = survey_year[s];
        int diff_survey_surveillance = survey_t - first_year_data;
        array[100] real sero_by_age = rep_array(0.0, 100);
        int age_youngest = seroLims[s,1,1];
        int age_oldest = seroLims[s,2,nA_sero[s]];

        for(age in age_youngest:age_oldest) {

          real cumulative_foi = 0;
          int birth_year_rel = diff_survey_surveillance - age;

          if(diff_survey_surveillance > 0) {
            if(age > diff_survey_surveillance){
              for(t in 1:diff_survey_surveillance) {
                cumulative_foi += lam_t[d, t];
              }
              for(t in 1:(age-diff_survey_surveillance)) {
                cumulative_foi += lam_H[d, t];
              }
            } else if(age <= diff_survey_surveillance){
              for(t in (diff_survey_surveillance+1-age):diff_survey_surveillance) {
                cumulative_foi += lam_t[d, t];
              }
            }
          } else if(diff_survey_surveillance <= 0){
            int start_idx = abs(diff_survey_surveillance - 1);
            int end_idx = abs(diff_survey_surveillance - age);
            for(t in start_idx:end_idx) {
              cumulative_foi += lam_H[d, t];
            }
          }

          real cumulative_exposure = 4 * cumulative_foi;
          sero_by_age[age] = 1 - exp(-cumulative_exposure);

          if(sero_by_age[age] > 0.999) sero_by_age[age] = 0.999;
          if(sero_by_age[age] < 0.001) sero_by_age[age] = 0.001;
        }

        for(a in 1:nA_sero[s]) {
          int age_lower = seroLims[s, 1, a];
          int age_upper = seroLims[s, 2, a];

          real sum_sero = 0;
          int n_ages_in_group = age_upper - age_lower + 1;

          for(age in age_lower:age_upper) {
            sum_sero += sero_by_age[age];
          }

          pred_seroprevalence[s, a] = sum_sero / n_ages_in_group;
        }
      }
    }

  } // End of local block

}

model {
  // Empty — no priors or likelihood needed here.
  // Parameters are fixed to posterior draws supplied via $generate_quantities().
}

generated quantities {

  //----------------------------------------------------------------------------
  // POINTWISE LOG-LIKELIHOODS FOR LOO/ELPD
  //
  // Entries are 0 for observations not contributing to the likelihood:
  //   - log_lik_age[d,t,a]   = 0 if age_stratified[d,t] != 1 or a > nA[d]
  //   - log_lik_total[d,t]   = 0 if age_stratified[d,t] != 0
  //   - log_lik_sero[s,a]    = 0 if n_surveys == 0
  //
  // In R, filter these out before passing to loo::loo():
  //   valid_age   <- which(age_stratified == 1)   # [d,t] pairs
  //   valid_total <- which(age_stratified == 0)   # [d,t] pairs
  //----------------------------------------------------------------------------

  // Age-stratified case log-likelihood
  // Indexed: [district, year, age_group]
  array[nD_total, nT_total, nA_max] real log_lik_age;

  // Aggregate case log-likelihood
  // Indexed: [district, year]
  array[nD_total, nT_total] real log_lik_total;

  // Seroprevalence log-likelihood
  // Indexed: [survey, age_group]
  array[n_surveys > 0 ? n_surveys : 1, nA_sero_max > 0 ? nA_sero_max : 1] real log_lik_sero;

  //----------------------------------------------------------------------------
  // Initialise all to 0
  //----------------------------------------------------------------------------
  for(d in 1:nD_total) {
    for(t in 1:nT_total) {
      log_lik_total[d, t] = 0;
      for(a in 1:nA_max) {
        log_lik_age[d, t, a] = 0;
      }
    }
  }

  for(s in 1:(n_surveys > 0 ? n_surveys : 1)) {
    for(a in 1:(nA_sero_max > 0 ? nA_sero_max : 1)) {
      log_lik_sero[s, a] = 0;
    }
  }

  //----------------------------------------------------------------------------
  // Case data log-likelihoods
  //----------------------------------------------------------------------------
  for(d in 1:nD_total) {
    for(t in 1:nT_total) {
      if(age_stratified[d, t] == 1) {
        // Age-stratified: one log-lik per age group
        for(a in 1:nA[d]) {
          real safe_ecases = fmax(1e-6, Ecases[d, t, a]);
          log_lik_age[d, t, a] = neg_binomial_2_lpmf(cases_by_age[d, t, a] | safe_ecases, phi_withage);
        }
      } else if(age_stratified[d, t] == 0) {
        // Aggregate: one log-lik per district-year
        real safe_ecases_total = fmax(1e-6, Ecases_total[d, t]);
        log_lik_total[d, t] = neg_binomial_2_lpmf(cases_total[d, t] | safe_ecases_total, phi_noage);
      }
      // age_stratified == -1: missing data, log_lik stays 0
    }
  }

  //----------------------------------------------------------------------------
  // Seroprevalence log-likelihoods
  //----------------------------------------------------------------------------
  if(n_surveys > 0) {
    for(s in 1:n_surveys) {
      for(a in 1:nA_sero[s]) {
        log_lik_sero[s, a] = binomial_lpmf(sero_positive[s, a] | sero_n[s, a], pred_seroprevalence[s, a]);
      }
    }
  }

}
