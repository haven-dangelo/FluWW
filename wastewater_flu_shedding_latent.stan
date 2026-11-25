// --------------------------------------------------------------
// ----- data -----
data {
  // ---------- Time ----------
  int<lower=1> T;                     // number of weeks (or days you later sum)

  // ---------- Wastewater ----------
  vector<lower=0>[T] w_weekly[FIPS];  // total wastewater concentration per county‑week
                                         // shape: [FIPS][week]
  
  real pop_weekly[FIPS];              // population exposed each week

  // ---------- Flu claims (already adjusted) ----------
  vector<lower=0>[T] adj_inpatient[FIPS];   // inpatient counts per capita
  vector<lower=0>[T] adj_outpatient[FIPS]; // outpatient counts per capita
  
  // ---------- Optional covariates (if you ever want to add them) ----------
  real temp_weekly[FIPS];                // kept for future reference
  real humidity_weekly[FIPS];
}
// --------------------------------------------------------------
// ----- parameters -----
parameters {
  // Latent wastewater trend – one scalar per county
  vector<lower=0>[T] latent_w[FIPS];

  // Observation noise (different for inpatient/outpatient)
  real<lower=0> sigma_w[FIPS];

  // Fixed‑effect coefficients that drive flu claims -----------------
  real alpha_inpatient[FIPS];
  vector[FIPS] beta_inpatient;          // slope per county
  real<lower=0> sigma_inpatient[FIPS];
  
  real alpha_outpatient[FIPS];
  vector[FIPS] beta_outpatient;
  real<lower=0> sigma_outpatient[FIPS];

  // ----- SHEDDING‑LAG PARAMETERS (NEW) ----------------------------
  // Choose a functional form here; the model below uses a **Gamma**
  // shedding distribution with shape α and rate β.
  
  // For each county we estimate two hyper‑parameters:
  real<lower=0> alpha_shed[FIPS];        // shape parameter
  real<lower=0> beta_shed[FIPS];         // rate (scale) parameter
  
  // Optional: a common intercept for the shedding function could be added,
  // but keeping it per county gives flexibility.
}
// --------------------------------------------------------------
// ----- transformed parameters -----
transformed parameters {
  // Compute the *shedding hazard* at each week `t` for county `f`.
  // The hazard is defined as:
  //   h_f(t) = α_shed[f] * β_shed[f]^(α_shed[f]) / Gamma(α_shed[f]+1)
  //            * (latent_w[f,t - d] )^(α_shed[f]-1) * exp(-β_shed[f]*(latent_w[f,t-d]))
  // where `d` = day‑lag we fix to a single integer (e.g., 7 days).
  
  // For simplicity we keep the lag constant across weeks.
  // If you want a different lag per county, store it in an array:
  int<lower=0> LAG;                     // fixed lag in weeks
  LAG = 7;                               // <-- change to your desired delay
  
  vector<lower=0>[T] shed_hazard[FIPS]; // h_f(t) for each week
  
  for (f in 1:FIPS) {
    // The hazard function is defined only when the lagged time index exists.
    // For weeks < LAG we set hazard = 0 (no contribution yet).
    shed_hazard[f] = rep_vector(0, T);
    
    for (t_idx in LAG+1:T) {           // start at t = LAG+1
      int lag_idx = t_idx - LAG;        // week index of the exposure
    
      // Gamma shedding hazard (continuous‑time formulation)
      shed_hazard[f,t_idx] =
          alpha_shed[f] * pow(beta_shed[f],alpha_shed[f])/
              gamma(alpha_shed[f]+1) *
          pow(latent_w[f,lag_idx],alpha_shed[f]-1) *
          exp(-beta_shed[f]*latent_w[f,lag_idx]);
    }
  }
}
// --------------------------------------------------------------
// ----- model -----
model {
  // --------------------------------------------------------------
  // ---- Likelihoods (Normal likelihood works well for adjusted counts)
  // --------------------------------------------------------------
  for (f in 1:FIPS) {
    for (t_idx in 1:T) {
      w_weekly[f,t_idx] ~ normal(latent_w[f,t_idx], sigma_w[f]);
      
      adj_inpatient[t_idx,f] ~ 
          normal(alpha_inpatient[f] + beta_inpatient[f]*latent_w[f,t_idx]
                 + shed_hazard[f,t_idx],
                 sigma_inpatient[f]);
      
      adj_outpatient[t_idx,f] ~ 
          normal(alpha_outpatient[f] + beta_outpatient[f]*latent_w[f,t_idx]
                 + shed_hazard[f,t_idx],
                 sigma_outpatient[f]);
    }
  }

  // --------------------------------------------------------------
  // ---- Priors -------------------------------------------------
  // --------------------------------------------------------------
  latent_w[FIPS]       ~ normal(0,5);
  sigma_w[FIPS]        ~ cauchy(0,2.5);

  alpha_inpatient[FIPS] ~ normal(0,10);
  beta_inpatient[FIPS]  ~ normal(0,1);
  sigma_inpatient[FIPS] ~ cauchy(0,2.5);

  alpha_outpatient[FIPS] ~ normal(0,10);
  beta_outpatient[FIPS]  ~ normal(0,1);
  sigma_outpatient[FIPS] ~ cauchy(0,2.5);

  // ---- Shedding‑lag parameters -------------------------------
  alpha_shed[FIPS]    ~ gamma(3,1);   // weakly informative; can be adjusted
  beta_shed[FIPS]     ~ gamma(3,1);
}
// --------------------------------------------------------------
// ----- generated quantities -----
generated quantities {
  // Simple point forecasts for latent wastewater and the shed hazard.
  vector<lower=0>[T] y_pred_w[FIPS];
  
  for (f in 1:FIPS) {
    y_pred_w[t_idx] = normal_rng(latent_w[f,t_idx], sigma_w[f]);
  }
}
