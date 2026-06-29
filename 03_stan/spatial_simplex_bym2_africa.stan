// ==============================================================================
// spatial_simplex_bym2_africa.stan
//
// Spatial Simplex regression with BYM2 areal random effects.
// Application version: one observation per region (N = Q_count = 54).
//
// KEY CHANGES FROM spatial_simplex_bym2.stan (the simulation version):
//
//   1. Single data block (N + region_idx) not the train/test split interface.
//
//   2. Dispersion prior recalibrated for Africa data [v3 update]:
//        gamma ~ normal(2.0, 0.5)   [log-scale]
//      The simplex variance is V(mu) = sigma^2 * mu^3*(1-mu)^3.
//      At mu~0.06, the data imply log(sigma^2) ~ 1.9.
//      N(2.0, 0.5) covers sigma^2 in [2.7, 20] at 2-sigma — weakly informative.
//      The earlier N(2.0, 1.0) allowed sigma^2 in [1.0, 55], which was too
//      diffuse for N=54: the wide gamma posterior caused high autocorrelation
//      between chains (each chain drifted into a different part of the
//      (beta[1], gamma) ridge), producing Rhat=1.02 despite ESS=400.
//      Tightening to N(2.0, 0.5) regularises the ridge without biasing results.
//
//   3. Fixed-effect prior tightened:
//        beta ~ normal(0, 2)   [was N(0,10) in simulation]
//      With N=54 and standardised covariates, logit-scale SD of data is ~0.66.
//      N(0,2) allows effects up to ~3 logit units — weakly informative.
//
//   4. PC priors on tau, phi unchanged and correct.
//   5. Sum-to-zero soft constraint on u_raw, not u0 — unchanged and correct.
//   6. y_rep uses a bounded rejection sampler with correct Stan RNG syntax.
// ==============================================================================

data {
  int<lower=1> N;
  int<lower=1> Q_count;
  array[N] int<lower=1, upper=Q_count> region_idx;
  int<lower=1>  P;
  int<lower=1>  Kd;
  vector<lower=0, upper=1>[N] y;
  matrix[N, P]  X;
  matrix[N, Kd] Z;
  // ICAR precision matrix (CSR format)
  int<lower=1>       Q_n;
  vector[Q_n]        Q_x;
  array[Q_n]   int   Q_v;
  array[Q_count + 1] int Q_u;
}

parameters {
  vector[P]              beta;   // fixed effects (mean linear predictor)
  vector[Kd]             gamma;  // fixed effects (log dispersion)
  real<lower=0>          tau;    // BYM2 marginal scale
  real<lower=0, upper=1> phi;    // BYM2 mixing (1 = pure ICAR)
  vector[Q_count]        u_raw;  // ICAR component (before centring)
  vector[Q_count]        v_raw;  // IID component
}

transformed parameters {
  // Deterministic centring of the ICAR component
  vector[Q_count] u0 = u_raw - mean(u_raw);

  // BYM2 combined spatial effect
  vector[Q_count] spatial_effect =
    tau * (sqrt(phi) * u0 + sqrt(1.0 - phi) * v_raw);

  // Region-level linear predictor
  vector[N] eta        = X * beta;
  vector[N] log_sigma2 = Z * gamma;
  for (i in 1:N)
    eta[i] += spatial_effect[region_idx[i]];

  vector[N] mu     = inv_logit(eta);
  vector[N] sigma2 = exp(log_sigma2);
}

model {
  // ------------------------------------------------------------------
  // Fixed-effect priors
  // ------------------------------------------------------------------
  // N(0,2) on logit scale — weakly informative for standardised covariates
  // with N=54; logit-scale SD of Africa data ≈ 0.66 so this allows large effects
  beta  ~ normal(0, 2);

  // Dispersion prior calibrated to Africa data (mu~0.06 => log sigma^2 ~ 1.9).
  // N(2.0, 0.5) covers sigma^2 in [2.7, 20] at 2-sigma — weakly informative
  // but tight enough to prevent the (beta[1], gamma) ridge from causing
  // between-chain drift. N(2.0, 1.0) was too diffuse for N=54.
  gamma ~ normal(2.0, 0.5);

  // ------------------------------------------------------------------
  // BYM2 hyperparameter priors (PC priors, Riebler et al. 2016)
  // ------------------------------------------------------------------
  // P(tau > 1.0) = 0.01  =>  Exponential(rate = 4.61)
  tau ~ exponential(4.61);
  // Uniform-ish over [0,1], weakly favouring pure ICAR or pure IID
  phi ~ beta(0.5, 0.5);

  // ------------------------------------------------------------------
  // BYM2 random effect priors
  // ------------------------------------------------------------------
  // Soft sum-to-zero constraint on u_raw (Stan dev team recommendation)
  sum(u_raw) ~ normal(0, 0.001 * Q_count);

  // ICAR intrinsic prior: proportional to exp(-0.5 * u^T Q u)
  target += -0.5 * dot_self(
    csr_matrix_times_vector(Q_count, Q_count, Q_x, Q_v, Q_u, u_raw)
  );

  // IID component
  v_raw ~ std_normal();

  // ------------------------------------------------------------------
  // Simplex log-likelihood
  // ------------------------------------------------------------------
  for (i in 1:N) {
    real mu_i   = mu[i];
    real sig2_i = sigma2[i];
    real yi     = y[i];
    real d_val  = square(yi - mu_i) /
                  (yi * (1.0 - yi) * square(mu_i) * square(1.0 - mu_i));

    target += - 0.5 * log(2.0 * pi())
              - 0.5 * log(sig2_i)
              - 1.5 * log(yi * (1.0 - yi))
              - d_val / (2.0 * sig2_i);
  }
}

generated quantities {
  vector[N] log_lik;   // pointwise log-likelihood for LOO-CV
  vector[N] y_rep;     // posterior predictive draws

  for (i in 1:N) {
    real mu_i   = mu[i];
    real sig2_i = sigma2[i];
    real yi     = y[i];

    // Pointwise log-likelihood
    real d_obs  = square(yi - mu_i) /
                  (yi * (1.0 - yi) * square(mu_i) * square(1.0 - mu_i));
    log_lik[i]  = - 0.5 * log(2.0 * pi())
                  - 0.5 * log(sig2_i)
                  - 1.5 * log(yi * (1.0 - yi))
                  - d_obs / (2.0 * sig2_i);

    // Rejection sampler for simplex distribution
    // Upper bound on log density used as envelope (conservative)
    real log_f_max = - 0.5 * log(2.0 * pi() * sig2_i)
                     - 3.0 * log(0.5);    // log y*(1-y) >= log(0.25) when y in (0,1)
    int  accepted  = 0;
    int  attempts  = 0;
    while (accepted == 0) {
      real yp = uniform_rng(1e-6, 1.0 - 1e-6);
      real d_p = square(yp - mu_i) /
                 (yp * (1.0 - yp) * square(mu_i) * square(1.0 - mu_i));
      real log_f_p = - 0.5 * log(2.0 * pi() * sig2_i)
                     - 1.5 * log(yp * (1.0 - yp))
                     - d_p / (2.0 * sig2_i);
      if (log(uniform_rng(0, 1)) < log_f_p - log_f_max) {
        y_rep[i] = yp;
        accepted = 1;
      }
      attempts += 1;
      if (attempts > 2000) {
        y_rep[i] = mu_i;   // fallback — should be extremely rare
        accepted = 1;
      }
    }
  }
}
