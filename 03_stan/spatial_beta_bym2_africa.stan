// ==============================================================================
// spatial_beta_bym2_africa.stan
//
// Spatial Beta regression with BYM2 areal random effects.
// Application version: one observation per region (N = Q_count = 54).
//
// KEY CHANGES FROM spatial_beta_bym2.stan (simulation version):
//
//   1. Single data block (N + region_idx) not train/test split interface.
//
//   2. Precision prior recalibrated for Africa data:
//        gamma ~ normal(3.9, 0.5)   [log-precision scale]
//      Beta regression uses precision parameterisation:
//        Y_i ~ Beta(mu_i * phi_i, (1-mu_i) * phi_i)
//        Var[Y] = mu*(1-mu)/(1+phi)
//      At mu~0.06, the observed variance 0.00113 implies phi~47.5, log(phi)~3.86.
//      N(3.9, 0.5) covers phi in [17, 129] at 2-sigma — weakly informative.
//      The simulation prior (presumably N(0,5) or similar) was far from this
//      value and caused the same between-chain drift and treedepth issues.
//
//   3. Fixed-effect prior tightened:
//        beta ~ normal(0, 2)   [was N(0,10) in simulation]
//
//   4. PC priors on tau, phi (BYM2 mixing) unchanged.
//   5. Sum-to-zero soft constraint on u_raw, not u0 — unchanged.
//   6. log_lik and y_rep in generated quantities.
//
// NOTE on naming: phi here refers to the BYM2 mixing parameter.
//   The beta precision is stored internally as kappa = exp(gamma).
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
  vector[Kd]             gamma;  // fixed effects (log-precision)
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
  vector[N] log_kappa  = Z * gamma;     // log-precision
  for (i in 1:N)
    eta[i] += spatial_effect[region_idx[i]];

  vector[N] mu    = inv_logit(eta);
  vector[N] kappa = exp(log_kappa);     // precision parameter

  // Beta shape parameters
  vector[N] alpha_shape = mu    .* kappa;
  vector[N] beta_shape  = (1.0 - mu) .* kappa;
}

model {
  // ------------------------------------------------------------------
  // Fixed-effect priors
  // ------------------------------------------------------------------
  beta  ~ normal(0, 2);

  // Precision prior calibrated to Africa data (mu~0.06, Var~0.00113 => phi~47.5)
  // N(3.9, 0.5) covers phi in [17, 129] at 2-sigma — weakly informative.
  gamma ~ normal(3.9, 0.5);

  // ------------------------------------------------------------------
  // BYM2 hyperparameter priors (PC priors, Riebler et al. 2016)
  // ------------------------------------------------------------------
  tau ~ exponential(4.61);     // P(tau > 1.0) = 0.01
  phi ~ beta(0.5, 0.5);

  // ------------------------------------------------------------------
  // BYM2 random effect priors
  // ------------------------------------------------------------------
  sum(u_raw) ~ normal(0, 0.001 * Q_count);

  target += -0.5 * dot_self(
    csr_matrix_times_vector(Q_count, Q_count, Q_x, Q_v, Q_u, u_raw)
  );

  v_raw ~ std_normal();

  // ------------------------------------------------------------------
  // Beta log-likelihood
  // ------------------------------------------------------------------
  for (i in 1:N)
    target += beta_lpdf(y[i] | alpha_shape[i], beta_shape[i]);
}

generated quantities {
  vector[N] log_lik;
  vector[N] y_rep;

  for (i in 1:N) {
    log_lik[i] = beta_lpdf(y[i] | alpha_shape[i], beta_shape[i]);
    y_rep[i]   = beta_rng(alpha_shape[i], beta_shape[i]);
  }
}
