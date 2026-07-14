//=======================================================================================
// HIERARCHICAL DENGUE CATALYTIC MODEL - NULL / STRAW-MAN VERSION
//=======================================================================================
//
// MODEL DESCRIPTION:
// ------------------
// This is a simplified null model used as a straw-man comparison against the full
// hierarchical model. It retains the catalytic transmission framework but removes
// all spatial and covariate structure for both FOI and reporting rate:
//
//   - FOI: national random walk only (no district AR(2), no covariates)
//          All districts share the same FOI trajectory in each year.
//   - Reporting: single constant value for all districts (no covariates, no RE)
//
// The purpose is to demonstrate that ignoring district-level heterogeneity in
// both FOI and reporting rate leads to systematically poor fit.
//
// FOI MODEL (simplified):
// -----------------------
//   logit(λ[d,t] / 0.25) = baseline_foi_logit[t]   ← same for ALL districts
//
// REPORTING RATE MODEL (simplified):
// -----------------------------------
//   logit(ρ[d]) = baseline_rho_logit               ← same for ALL districts
//
// RETAINED FEATURES:
// ------------------
//   - Catalytic transmission framework (4 serotypes, primary/secondary infections)
//   - National temporal baseline for FOI (random walk)
//   - Historical FOI reconstruction for immunity initialisation
//   - Province/district hierarchy for relative reporting (γ) - structural assumption
//   - Seroprevalence integration (optional)
//   - Flexible data types: age-stratified, aggregate, missing
//
// AUTHOR: Bimandra Djaafara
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

  // Data arrays
  array[nD_total, nT_total, nA_max] int cases_by_age;  // Age-stratified cases
  array[nD_total, nT_total] int cases_total;           // Aggregated cases
  array[nD_total, nT_total, nA_max] int pop;           // Population by age

  // Age limits - district-specific
  array[nD_total, 2, nA_max] int ageLims;  // [district, lower/upper, age_group]

  // Data type flag: 1 = age-stratified, 0 = aggregate, -1 = missing
  array[nD_total, nT_total] int age_stratified;

  // Historical FOI
  int hist_length;

  // SEROPREVALENCE SURVEY DATA
  int n_surveys;
  array[max(1, n_surveys)] int survey_district;
  array[max(1, n_surveys)] int survey_year;
  array[max(1, n_surveys)] int nA_sero;
  int<lower=1> nA_sero_max;

  array[max(1, n_surveys), max(1, nA_sero_max)] int sero_positive;
  array[max(1, n_surveys), max(1, nA_sero_max)] int sero_n;
  array[max(1, n_surveys), 2, max(1, nA_sero_max)] int seroLims;

  int first_year_data;

}

parameters {

  // National FOI baseline over time (random walk) - shared by all districts
  array[nT_total] real baseline_foi_logit;
  real<lower=0> sigma_baseline_foi;

  // Historical FOI
  real<lower=0, upper=0.15> lam_H_constant;
  array[nD_total, 10] real lam_H_recent_raw;
  array[10] real mu_lam_H_recent_logit;
  real<lower=0> sigma_lam_H_recent_logit;

  // Single reporting rate - shared by all districts (no covariates, no RE)
  real baseline_rho_logit;

  // Relative reporting (γ) - province/district hierarchy retained as structural assumption
  array[nP] real gamma_prov_logit;
  array[nD_total] real gamma_raw;
  real<lower=0> sigma_prov_gamma_logit;
  array[nP] real<lower=0> sigma_gamma_logit;

  // Overdispersion parameters
  real<lower=0> phi_withage_inv;
  real<lower=0> phi_noage_inv;

}

transformed parameters {

  array[nD_total, nT_total] real<lower=0,upper=0.25> lam_t;
  real<lower=0> phi_withage = 1.0 / phi_withage_inv;
  real<lower=0> phi_noage = 1.0 / phi_noage_inv;
  array[nD_total] real<lower=0,upper=1> rho;

  // Expected cases
  array[nD_total, nT_total, nA_max] real<lower=0> Ecases;
  array[nD_total, nT_total] real<lower=0> Ecases_total;

  // Transformed parameters
  array[nD_total, 10] real<lower=0, upper=0.15> lam_H_recent;
  array[nP] real<lower=0,upper=1> gamma_prov;
  array[nD_total] real<lower=0,upper=1> gamma;

  // Historical recent FOI - non-centered transform
  for(d in 1:nD_total) {
    for(t in 1:10) {
      real lam_trans = mu_lam_H_recent_logit[t] + sigma_lam_H_recent_logit * lam_H_recent_raw[d, t];
      lam_H_recent[d, t] = 0.15 * inv_logit(lam_trans);
    }
  }

  // Relative reporting gamma - province/district hierarchy
  for(p in 1:nP) {
    gamma_prov[p] = inv_logit(gamma_prov_logit[p]);
  }
  for(d in 1:nD_total) {
    int p = province_idx[d];
    real gamma_logit_d = gamma_prov_logit[p] + sigma_gamma_logit[p] * gamma_raw[d];
    gamma[d] = inv_logit(gamma_logit_d);
  }

  // FOI model: national random walk only - identical across all districts
  for(d in 1:nD_total) {
    for(t in 1:nT_total) {
      lam_t[d, t] = inv_logit(baseline_foi_logit[t]) * 0.25;
      if (lam_t[d, t] < 1e-6) lam_t[d, t] = 1e-6;
    }
  }

  // Reporting rate model: single constant value across all districts
  for(d in 1:nD_total) {
    rho[d] = inv_logit(baseline_rho_logit);
  }

  // Seroprevalence model
  array[n_surveys > 0 ? n_surveys : 1, nA_sero_max > 0 ? nA_sero_max : 1] real<lower=0, upper=1> pred_seroprevalence;

  for(s in 1:(n_surveys > 0 ? n_surveys : 1)) {
    for(a in 1:(nA_sero_max > 0 ? nA_sero_max : 1)) {
      pred_seroprevalence[s, a] = 0;
    }
  }

  // LOCAL BLOCK: large intermediate matrices - not saved to reduce output size
  {
    array[nD_total, hist_length] real lam_H;
    array[nD_total] matrix[nT_total+1, 100] susc;
    array[nD_total] matrix[nT_total+1, 100] mono;
    array[nD_total] matrix[nT_total, 100] inc1;
    array[nD_total] matrix[nT_total, 100] inc2;
    array[nD_total] real sum_lamH;

    // Initialise Ecases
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
        lam_H[d, t] = lam_H_constant;
      }
    }

    // Population immunity initialisation
    for(d in 1:nD_total) {
      for (i in 1:100) {
        if (i > hist_length) {
          sum_lamH[d] = sum(lam_H[d, 1:hist_length]);
        } else {
          sum_lamH[d] = sum(lam_H[d, 1:i]);
        }
        susc[d][1, i] = exp(-4*sum_lamH[d]);
        mono[d][1, i] = 4*exp(-3*sum_lamH[d])*(1-exp(-sum_lamH[d]));
      }
    }

    // Time evolution
    for(d in 1:nD_total) {
      for (t in 2:(nT_total+1)) {
        susc[d][t, 1] = exp(-4*lam_t[d, t-1]);
        mono[d][t, 1] = 4*exp(-3*lam_t[d, t-1])*(1-exp(-lam_t[d, t-1]));
        susc[d][t, 2:100] = susc[d][t-1, 1:99] - 4*lam_t[d, t-1]*susc[d][t-1, 1:99];
        mono[d][t, 2:100] = mono[d][t-1, 1:99] + 4*lam_t[d, t-1]*susc[d][t-1, 1:99] - 3*lam_t[d, t-1]*mono[d][t-1, 1:99];
        inc1[d][t-1, 1] = 4*lam_t[d, t-1]*1;
        inc2[d][t-1, 1] = 3*lam_t[d, t-1]*0;
        inc1[d][t-1, 2:100] = 4*lam_t[d, t-1]*susc[d][t-1, 1:99];
        inc2[d][t-1, 2:100] = 3*lam_t[d, t-1]*mono[d][t-1, 1:99];
      }
    }

    // Calculate expected cases
    for(d in 1:nD_total) {
      int n_ages = nA[d];
      for(t in 1:nT_total) {
        for(a in 1:n_ages) {
          Ecases[d, t, a] = rho[d] *
                           (mean(inc2[d][t, (ageLims[d,1,a]+1):(ageLims[d,2,a]+1)]) +
                            gamma[d] * mean(inc1[d][t, (ageLims[d,1,a]+1):(ageLims[d,2,a]+1)])) *
                           pop[d, t, a];
        }
        Ecases_total[d, t] = sum(Ecases[d, t, 1:nA[d]]);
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
            if(age > diff_survey_surveillance) {
              for(t in 1:diff_survey_surveillance) {
                cumulative_foi += lam_t[d, t];
              }
              for(t in 1:(age-diff_survey_surveillance)) {
                cumulative_foi += lam_H[d, t];
              }
            } else if(age <= diff_survey_surveillance) {
              for(t in (diff_survey_surveillance+1-age):diff_survey_surveillance) {
                cumulative_foi += lam_t[d, t];
              }
            }
          } else if(diff_survey_surveillance <= 0) {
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

        // Aggregate to survey age groups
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

  } // End local block

}

model {

  // PRIORS

  // Historical FOI
  lam_H_constant ~ normal(0.01, 0.01);
  mu_lam_H_recent_logit ~ normal(-3.81, 0.5);
  sigma_lam_H_recent_logit ~ exponential(2);
  for(d in 1:nD_total) {
    lam_H_recent_raw[d, :] ~ std_normal();
  }

  // National FOI baseline (random walk)
  sigma_baseline_foi ~ exponential(3);
  baseline_foi_logit[1] ~ normal(-2, 1);
  for(t in 2:nT_total) {
    baseline_foi_logit[t] ~ normal(baseline_foi_logit[t-1], sigma_baseline_foi);
  }

  // Single reporting rate
  baseline_rho_logit ~ normal(-3, 0.5);

  // Relative reporting (gamma) hierarchy
  gamma_prov_logit ~ normal(-1.39, sigma_prov_gamma_logit);
  sigma_prov_gamma_logit ~ exponential(1);
  sigma_gamma_logit ~ exponential(0.67);
  gamma_raw ~ std_normal();

  // Overdispersion
  phi_withage_inv ~ exponential(1);
  phi_noage_inv ~ exponential(1);

  // Likelihood
  for(d in 1:nD_total) {
    for(t in 1:nT_total) {
      if(age_stratified[d, t] == 1) {
        for(a in 1:nA[d]) {
          real safe_ecases = fmax(1e-6, Ecases[d, t, a]);
          cases_by_age[d, t, a] ~ neg_binomial_2(safe_ecases, phi_withage);
        }
      } else if(age_stratified[d, t] == 0) {
        real safe_ecases_total = fmax(1e-6, Ecases_total[d,t]);
        cases_total[d, t] ~ neg_binomial_2(safe_ecases_total, phi_noage);
      }
      // age_stratified == -1: missing, no contribution
    }
  }

  // Seroprevalence likelihood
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

  // Initialise
  for(d in 1:nD_total) {
    for(t in 1:nT_total) {
      cases_pred_total[d, t] = 0;
      for(a in 1:nA_max) {
        cases_pred_by_age[d, t, a] = 0;
      }
    }
  }

  // Seroprevalence posterior predictive
  array[n_surveys > 0 ? n_surveys : 1, nA_sero_max > 0 ? nA_sero_max : 1] int sero_pred;
  for(s in 1:n_surveys) {
    for(a in 1:nA_sero_max) {
      sero_pred[s, a] = 0;
    }
  }

  // Generate case predictions
  for(d in 1:nD_total) {
    for(t in 1:nT_total) {
      if(age_stratified[d, t] == 1) {
        for(a in 1:nA[d]) {
          real safe_ecases = fmax(1e-6, Ecases[d, t, a]);
          cases_pred_by_age[d, t, a] = neg_binomial_2_rng(safe_ecases, phi_withage);
        }
      } else if(age_stratified[d, t] == 0) {
        real safe_ecases_total = fmax(1e-6, Ecases_total[d,t]);
        cases_pred_total[d, t] = neg_binomial_2_rng(safe_ecases_total, phi_noage);
      }
    }
  }

  // Seroprevalence posterior predictive samples
  if(n_surveys > 0) {
    for(s in 1:n_surveys) {
      for(a in 1:nA_sero[s]) {
        sero_pred[s, a] = binomial_rng(sero_n[s, a], pred_seroprevalence[s, a]);
      }
    }
  }

}
