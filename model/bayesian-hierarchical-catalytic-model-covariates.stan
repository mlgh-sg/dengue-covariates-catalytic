//=======================================================================================
// HIERARCHICAL DENGUE CATALYTIC MODEL - Multiple Provinces and Districts with Covariates
//=======================================================================================
//
// MODEL DESCRIPTION:
// ------------------
// This Bayesian hierarchical model estimates time-varying dengue force of infection (FOI) 
// and reporting rates across multiple districts within multiple provinces
// by fitting the model to routine surveillance dengue data.
// The model implements a catalytic modelling framework of dengue transmission accounting for 
// primary and secondary infections with different reporting rates in each district.
//
// KEY FEATURES:
// -------------
// 1. Hierarchical structure: Province → District levels
// 2. Flexible age-stratification: Handles both age-stratified (varying stratification) and aggregate case data
// 3. Time-varying FOI with temporal correlation (AR(2) process)
// 4. Covariate effects at both province and district levels for FOI model
// 5. Reporting rates based on surveillance capacity estimates (Lim et al. 2025)
// 6. Historical FOI reconstruction for population immunity initialisation
//
// TRANSMISSION ASSUMPTIONS:
// ------------------
// The model assumes 4 DENV serotypes with EQUAL force of infection (λ).
// - Susceptible individuals: exposed to 4λ (any serotype)
// - Monotypic immune: exposed to 3λ (remaining 3 serotypes)
// - Primary infection reporting rate: γ × ρ (typically lower)
// - Secondary infection reporting rate: ρ
//
// FORCE OF INFECTION (FOI) MODEL:
// --------------------------------
// log-odds(λ[d,t]) = baseline_foi_logit[t] + 
//                    AR(2)_effect[d,t] +
//                    Σ(α_prov[k] × X_prov[k,t,p]) +
//                    Σ(α_dist[k] × X_dist[k,t,d])
//
// Where:
// - baseline_foi_logit[t]: National temporal baseline (random walk)
// - AR(2)_effect[d,t]: District-specific temporal residuals with autocorrelation
// - X_prov: Province-level covariates (e.g., climate, urbanisation)
// - X_dist: District-level covariates (e.g., population density, Aedes suitability)
// - X_prov & X_dist may be the same covariate with different aggregation level
//
// REPORTING RATE MODEL:
// ---------------------
// log-odds(ρ[d]) = baseline_rho_logit +
//                  α_surv_prov × surv_cap_prov[p] +
//                  α_surv_dist × surv_cap_dist[d] +
//                  ε_rho[d]
//
// Where:
// - surv_cap_prov/dist: Surveillance capacity metrics (Lim et al. 2025)
// - ε_rho[d]: District-specific random effects (varying intercepts)
//
// DATA REQUIREMENTS:
// ------------------
// All districts must have data for the SAME time period (nT_total years).
// This ensures temporal alignment of the baseline FOI across all locations.
//
// For each district and time point, data can be:
// 1. Age-stratified: age_stratified[d,t] = 1
//    → Provide cases_by_age[d,t,1:nA[d]] and set cases_total[d,t] = 0
// 2. Aggregate only: age_stratified[d,t] = 0
//    → Provide cases_total[d,t] and set cases_by_age[d,t,] = 0
// 3. Missing data: age_stratified[d,t] = -1
//    → Set both cases_by_age and cases_total to 0 (no likelihood contribution)
//
// COVARIATE INPUT:
// ----------------
// To exclude covariates from the model:
// - Set n_X_prov = 0 and/or n_X_dist = 0
// - Still provide dummy covariate arrays with n_X_*_dim = max(1, n_X_*)
// - Use the R helper function 'prepare_stan_covariates()' for proper formatting
//
// To exclude surveillance capacity effects:
// - Set surv_cap_prov = rep(0, nP)
// - Set surv_cap_dist = rep(0, nD_total)
// - Parameters α_surv_prov and α_surv_dist will still be sampled but have no effect
//
// POPULATION DATA:
// ----------------
// pop_age[d,t,a+1]: Population by district, year and single-year age a (a = 0-99)
// - Must be provided for all time points (even if case data missing)
// - Census age bands (e.g. 5-year) are spread uniformly to single ages in R
//   (see expand_pop_single_age() in script/00-functions.R)
// - Expected cases in an age group = rho * sum over ages of
//   (secondary + gamma * primary incidence) * pop_age, i.e. population-weighted
//
// AGE LIMITS:
// -----------
// ageLims[d, 1:2, a]: Lower and upper age bounds for each age group
// - ageLims[d, 1, a]: Lower bound (inclusive, in years)
// - ageLims[d, 2, a]: Upper bound (inclusive, in years)
// - Maps to 1-year age classes (1-100) used in the catalytic model
// - Example: Age group "5-9 years" → ageLims[d, , a] = [5, 9]
//
// HISTORICAL FOI:
// ---------------
// Used to initialise population immunity at the start of surveillance data.
// A national history profile, shifted up or down by one level per district
// (shift_d = sigma_lam_H_recent_logit * lam_H_recent_dist_raw[d], logit scale)
// for the whole pre-surveillance period:
// - lam_H_recent[d, k] = 0.15 inv_logit(mu_lam_H_recent_logit[k] + shift_d):
//   FOI k = 1..10 years before data (k = 1: year before data)
// - lam_H_constant_d[d] = 0.15 inv_logit(logit(lam_H_constant / 0.15) + shift_d):
//   constant FOI for the distant past (11..hist_length years before data);
//   lam_H_constant is the national level
// - hist_length: Total years of historical reconstruction (typically 60-100)
// Case data only inform cumulative pre-surveillance exposure by age, so
// district-specific timing of past FOI is not estimated (one level per district).
//
// SEROPREVALENCE DATA AND MODEL:
// --------------------------------
// The model may also incorporate age-stratified seroprevalence survey data to provide
// independent information about cumulative force of infection (FOI) exposure history.
//
// SEROPREVALENCE DATA INPUT:
// - n_surveys: Number of independent seroprevalence surveys
// - survey_district[s]: District where survey s was conducted
// - survey_year[s]: Calendar year of survey (e.g., 2015)
// - sero_positive[s,a], sero_n[s,a]: Number seropositive and total samples by age group
// - seroLims[s, 1:2, a]: Age limits for each survey age group (lower/upper bounds, inclusive)
// - nA_sero[s]: Number of age groups in survey s (can vary between surveys)
//
// SEROPREVALENCE MODEL STRUCTURE:
// The predicted seroprevalence for each survey age group is derived from the
// cumulative force of infection (FOI) experienced by birth cohorts:
//
// For a person of age A surveyed in year S:
//   - Birth year = S - A (calendar year)
//   - Cumulative FOI = sum of FOI from birth year through year (S-1)
//   - Seroprevalence = 1 - exp(-4 × cumulative FOI)
//
// The factor of 4 accounts for equal exposure to 4 DENV serotypes.
// Note: Survey year itself (S) is EXCLUDED from cumulative exposure, consistent
// with catalytic modeling convention where age A means A complete years of exposure.
//
// TEMPORAL MAPPING:
// - first_year_data: Calendar year of first case surveillance data
// - Seroprevalence calculation uses:
//   * lam_t[d,t]: FOI during surveillance period (indexed relative to first_year_data)
//   * lam_H[d,t]: Historical FOI before surveillance period
//
// AGE AGGREGATION:
// Predicted seroprevalence is calculated year-by-year (ages 1-100), then
// aggregated by simple averaging across the age group boundaries defined in seroLims.
//
// LIKELIHOOD:
// sero_positive[s,a] ~ binomial(sero_n[s,a], pred_seroprevalence[s,a])
//
// POSTERIOR PREDICTIVE:
// sero_pred[s,a]: Simulated seropositive counts for model validation and
// posterior predictive checks against observed survey data.
//
// OUTPUT:
// -------
// Key saved parameters:
// - lam_t[d,t]: Time-varying FOI by district and year
// - rho[d]: Reporting rate by district
// - gamma[d]: Relative reporting rate for primary infections
// - Ecases[d,t,a]: Expected cases (for posterior predictive checks)
// - cases_pred_by_age, cases_pred_total: Posterior predictive samples
//
// Large intermediate calculations (susc, mono, inc1, inc2) are NOT saved to 
// reduce memory usage, but can be reconstructed from saved parameters using 
// accompanying R functions.
//
// IMMUNITY AND INCIDENCE:
// -----------------------
// FOI is constant within each calendar year. Immunity is advanced one year at a
// time, from the historical FOI through the surveillance years, with
//   primary   = susc * (1 - exp(-4 lam))   (exact probability, susceptibles deplete)
//   secondary = mono * (1 - exp(-3 lam))
// allowing at most one infection per person per year (temporary cross-protection
// until the end of the year). susc equals the closed form exp(-4 x cumulative FOI)
// used by the seroprevalence model. This extends the exact per-year probability of
// Imai et al. (2016, PLoS NTD) to time-varying FOI. A first-order (Euler) alternative
// (incidence = 4 lam susc, 3 lam mono), as in O'Driscoll et al. (2020, PLoS NTD), is
// given in comments at the end of this file.
//
// MODEL COMPONENTS:
// -----------------
// - District-level AR(2) temporal effects for FOI
// - District-level varying intercepts (ε_rho) for reporting rates
// - Hierarchical structure for relative reporting of primary infections (γ) by province
// - Optional province and district-level covariates
// - Separate overdispersion parameters for age-stratified vs aggregate data
//
// CITATION:
// ---------
// [Add paper citation here when published]
//
// AUTHOR: Bimandra Djaafara
//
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
  // Seroprevalence by age (1-100) for each survey at survey time
  // array[n_surveys] vector[100] sero_by_age;  
  // Aggregated to survey age groups
  array[n_surveys > 0 ? n_surveys : 1, nA_sero_max > 0 ? nA_sero_max : 1] real<lower=0, upper=1> pred_seroprevalence;
  
  // Initialize
  // for(s in 1:n_surveys) {
  //   sero_by_age[s] = rep_vector(0, 100);
  // }
  
  for(s in 1:(n_surveys > 0 ? n_surveys : 1)) {
    for(a in 1:(nA_sero_max > 0 ? nA_sero_max : 1)) {
      pred_seroprevalence[s, a] = 0;
    }
  }
  
  // All the large matrices will be LOCAL variables in transformed parameters block
  // This way they won't be saved but Ecases can still be used for likelihood & posterior pred as it's not local
  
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
    // model. A first-order (Euler) alternative is given in comments at the end of this file.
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
          
          // >>> STEP-AND-INCIDENCE START (see first-order alternative at end of file)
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
        int d = survey_district[s]; // district conducting survey
        int survey_t = survey_year[s]; // year of survey
        int diff_survey_surveillance = survey_t - first_year_data; // difference between year of survey and surveillance first year
        array[100] real sero_by_age = rep_array(0.0, 100); // placeholder for all age for the survey
        int age_youngest = seroLims[s,1,1]; // youngest age from the survey
        int age_oldest = seroLims[s,2,nA_sero[s]]; // oldest age from the survey
        
        // For each age (age_youngest-age_oldest years) at time of survey
        // Assumption here is exposure accummulating of someone with age of 5 years old in 2015 meaning..
        // ..that he accummulated those exposure from 5 years prior 2015 (2015 exposure not accounted)..
        // ..hence accummulation of exposure for this person are from 2010, 2011, 2012, 2013, and 2014..
        // This is different from case in which the case in 2015 is the effect of exposure in 2015..
        // .. but also from the accummulation of exposure in 2010, 2011, 2012, 2013, and 2014 for someone aged 5 that year
        for(age in age_youngest:age_oldest) {
          
          real cumulative_foi = 0;
          int birth_year_rel = diff_survey_surveillance - age;  // Relative to start of surveillance
          
          // Calculating seroprevalence by age
          if(diff_survey_surveillance > 0) { // If survey occur in the after the first year of surveillance data
            if(age > diff_survey_surveillance){ // For exposure that also requires historical ones
              for(t in 1:diff_survey_surveillance) { // Using exposure during surveillance data period
                cumulative_foi += lam_t[d, t]; 
              }
              for(t in 1:(age-diff_survey_surveillance)) { // Using historical exposure
                cumulative_foi += lam_H[d, t]; 
              }
            } else if(age <= diff_survey_surveillance){ // For exposure that doesn't require historical ones
              for(t in (diff_survey_surveillance+1-age):diff_survey_surveillance) { // Using exposure during surveillance data period
                cumulative_foi += lam_t[d, t]; 
              }
            }
          } else if(diff_survey_surveillance <= 0){ // Survey occur during or before the first surveillance data year
            int start_idx = abs(diff_survey_surveillance - 1);
            int end_idx = abs(diff_survey_surveillance - age);
            for(t in start_idx:end_idx) { // Using historical exposure
              cumulative_foi += lam_H[d, t]; 
            }
          }
          
          // Convert to seroprevalence (4 serotypes)
          real cumulative_exposure = 4 * cumulative_foi;
          sero_by_age[age] = 1 - exp(-cumulative_exposure);
          
          // Safeguard
          if(sero_by_age[age] > 0.999) sero_by_age[age] = 0.999;
          if(sero_by_age[age] < 0.001) sero_by_age[age] = 0.001;
        }
        
        // Aggregate to survey age groups
        for(a in 1:nA_sero[s]) {
          int age_lower = seroLims[s, 1, a];
          int age_upper = seroLims[s, 2, a];
          
          // Average seroprevalence across ages in this group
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
  
  // PRIORS
  // Historical FOI - more realistic and lower
  lam_H_constant ~ normal(0.01, 0.01);        // 1% mean, range ~0-3%
  
  // Recent historical (10 years ago) - lower than current
  mu_lam_H_recent_logit ~ normal(-1.39, 0.5);      // Centers around 0.03: 0.15 * inv_logit(-1.39) = 0.03
  sigma_lam_H_recent_logit ~ normal(0, 0.5);     // Half-normal: between-district SD of the history level
  
  lam_H_recent_dist_raw ~ std_normal();       // District history levels (non-centred)
  
  // National FoI baseline over time
  sigma_baseline_foi ~ exponential(3);      // temporal variation in national FoI
  baseline_foi_logit[1] ~ normal(-2, 1);    // initial national FoI (~12% annual infection risk)
  
  // potential problem with nT_total_max, there may not fit the timeline of FOI sampling, better ensure all same length
  for(t in 2:nT_total) {
    baseline_foi_logit[t] ~ normal(baseline_foi_logit[t-1], sigma_baseline_foi);  // random walk
  }
  
  // Province-level covariate effects
  if(n_X_prov > 0) {
    alpha_X_prov[1:n_X_prov] ~ normal(0, 0.2);
  }
  
  // District-level covariate effects
  if(n_X_dist > 0) {
    alpha_X_dist[1:n_X_dist] ~ normal(0, 0.5);
  }

  // Unused padded covariate slots (no data, e.g. no-covariate models): proper prior so they do not drift
  if(n_X_prov < n_X_prov_dim) {
    alpha_X_prov[(n_X_prov + 1):n_X_prov_dim] ~ std_normal();
  }
  if(n_X_dist < n_X_dist_dim) {
    alpha_X_dist[(n_X_dist + 1):n_X_dist_dim] ~ std_normal();
  }

  // AR(2) priors
  yearly_sd ~ exponential(5);
  yearly_rho ~ normal(0.8, 0.05);
  yearly_rho1 ~ normal(0.1, 0.05);
  
  // AR(2) process - partially non-centered (only initial conditions have explicit priors)
  // Initial conditions
  yearly_effect_init[1, :] ~ normal(0, 0.01);
  yearly_effect_init[2, :] ~ normal(0, yearly_sd * sqrt(1 - pow(yearly_rho, 2) - pow(yearly_rho1, 2) 
                                                   - 2 * pow(yearly_rho, 2) * yearly_rho1 / (1 - yearly_rho1)));
  
  // Raw parameters for t >= 3 (standard normal)
  for(d in 1:nD_total) {
    yearly_effect_raw[:, d] ~ std_normal();
  }
  
  // surveillance capability and reporting priors
  baseline_rho_logit ~ normal(-3, 0.5);       // ~4.7% baseline (1.2-16% range)
  
  // Priors for district reporting residuals - non-centered
  sigma_epsilon_rho ~ exponential(3);      // Moderate district variation
  epsilon_rho_raw ~ std_normal();
  
  // Province surveillance effect
  alpha_surv_prov ~ normal(0.6, 0.4);        // Moderate positive effect, less certain
  
  // District surveillance effect
  alpha_surv_dist ~ normal(1.0, 0.3);       // Expect positive surveillance effect
  
  // sd hyperparameter priors for relative reporting parameters (gamma) on logit scale
  gamma_prov_raw ~ std_normal();                // non-centred: implies gamma_prov_logit ~ normal(-1.39, sigma_prov_gamma_logit)
  sigma_prov_gamma_logit ~ exponential(1);      // Moderate variation on logit scale
  sigma_gamma_logit ~ exponential(0.67);         // District-level variation on logit scale
  gamma_raw ~ std_normal();                   // Non-centered
  
  // overdispersion parameter
  phi_withage_inv ~ exponential(1);  // or half-normal(0, 0.5)
  phi_noage_inv ~ exponential(1);  // or half-normal(0, 0.5)
  
  // Likelihood - now district-specific loops
  for(d in 1:nD_total) {
    for(t in 1:nT_total) {
      if(age_stratified[d, t] == 1) {
        // Age-stratified data available
        for(a in 1:nA[d]) {
          real safe_ecases = fmax(1e-6, Ecases[d, t, a]);
          cases_by_age[d, t, a] ~ neg_binomial_2(safe_ecases, phi_withage);
        }
      } else if(age_stratified[d, t] == 0) {
        // Only aggregate data available
        // real Ecases_total = sum(Ecases[d, t, 1:nA[d]]);
        real safe_ecases_total = fmax(1e-6, Ecases_total[d,t]);
        cases_total[d, t] ~ neg_binomial_2(safe_ecases_total, phi_noage);
      }
      // if age_stratified == -1, skip (missing data)
    }
  }
  
  // SEROPREVALENCE LIKELIHOOD
  if (n_surveys > 0) {
    for(s in 1:n_surveys) {
      for(a in 1:nA_sero[s]) {
        sero_positive[s, a] ~ binomial(sero_n[s, a], pred_seroprevalence[s, a]);
      }
    }
  }
}

generated quantities {
  
  // Posterior predictive
  array[nD_total, nT_total, nA_max] int cases_pred_by_age;
  array[nD_total, nT_total] int cases_pred_total;
  
  // Initialise matrices
  for(d in 1:nD_total) {
    for(t in 1:nT_total) {
      cases_pred_total[d, t] = 0;
      for(a in 1:nA_max) {
        cases_pred_by_age[d, t, a] = 0;
      }
    }
  }
  
  // SEROPREVALENCE POSTERIOR PREDICTIVE
  array[n_surveys > 0 ? n_surveys : 1, nA_sero_max > 0 ? nA_sero_max : 1] int sero_pred;
  
  // Initialise
  for(s in 1:n_surveys) {
    for(a in 1:nA_sero_max) {
      sero_pred[s, a] = 0;
    }
  }
  
  // Generate cases predictions
  for(d in 1:nD_total) {
    for(t in 1:nT_total) {
      if(age_stratified[d, t] == 1) {
        for(a in 1:nA[d]) {
          real safe_ecases = fmax(1e-6, Ecases[d, t, a]);
          cases_pred_by_age[d, t, a] = neg_binomial_2_rng(safe_ecases, phi_withage);
        }
      } else if(age_stratified[d, t] == 0) {
        // real Ecases_total = sum(Ecases[d, t, 1:nA[d]]);
        real safe_ecases_total = fmax(1e-6, Ecases_total[d,t]);
        cases_pred_total[d, t] = neg_binomial_2_rng(safe_ecases_total, phi_noage);
      }
    }
  }
  
  // Generate posterior predictive samples
  if(n_surveys > 0) {
    for(s in 1:n_surveys) {
      for(a in 1:nA_sero[s]) {
        sero_pred[s, a] = binomial_rng(sero_n[s, a], pred_seroprevalence[s, a]);
      }
    }
  }
  
}

//==============================================================================
// ALTERNATIVE: FIRST-ORDER (EULER) STEP AND INCIDENCE
//==============================================================================
// A first-order (Euler) step computes incidence as the
// start-of-year infection rate times the start-of-year pool (4 lam susc, 3 lam mono),
// i.e. the at-risk pool is not depleted within the year. It over-counts infections
// relative to 1 - exp(-4 lam) by ~2% at lam = 0.01, ~8% at 0.04 and ~58% at 0.25
// (it requires lam < 0.25 so that susc stays non-negative).
//
// The one-year loop structure is general: for extensions (serotype- or age-specific
// FOI, waning immunity, longer cross-protection), keep the loop and change the step.
//
// To use the first-order step, replace the lines between the markers
//   // >>> STEP-AND-INCIDENCE START
//   // <<< STEP-AND-INCIDENCE END
// with:
//
//          vector[100] inc1 = 4*lam*susc;
//          vector[100] inc2 = 3*lam*mono;
//          vector[100] susc_end = susc - inc1;
//          vector[100] mono_end = mono - inc2 + inc1;
//
// and apply the same inc1/inc2 change in the constant-era (Stage 1) and recent-history
// (Stage 2) loops.
