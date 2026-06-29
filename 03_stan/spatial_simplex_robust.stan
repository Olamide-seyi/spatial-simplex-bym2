// =============================================================================
// FILE: 03_stan/spatial_simplex_robust.stan
// PURPOSE: Spatial simplex model with train/test split for simulation study
// =============================================================================

functions {
  real simplex_lpdf(vector y, vector mu, vector sigma2) {
    int N = rows(y);
    vector[N] denom    = (y .* (1 - y)) .* square(mu .* (1 - mu)); 
    vector[N] dev      = square(y - mu) ./ denom;
    real      log_norm = -0.5 * N * log(2 * pi())
                         - 0.5 * sum(log(sigma2))
                         - 1.5 * sum(log(y) + log1m(y));            
    return log_norm - 0.5 * sum(dev ./ sigma2);
  }
}

data {
  int<lower=1> N_train;
  int<lower=1> N_test;
  int<lower=1> Q_count;
  array[N_train] int<lower=1, upper=Q_count> region_idx_train;
  array[N_test]  int<lower=1, upper=Q_count> region_idx_test;
  int<lower=1> P;
  int<lower=1> Kd;
  vector<lower=0, upper=1>[N_train] y_train;
  vector<lower=0, upper=1>[N_test]  y_test;    
  matrix[N_train, P]  X_train;
  matrix[N_test,  P]  X_test;
  matrix[N_train, Kd] Z_train;
  matrix[N_test,  Kd] Z_test;

  int<lower=1>       Q_n;
  vector[Q_n]        Q_x;
  array[Q_n]     int Q_v;
  array[Q_count + 1] int Q_u;
}

parameters {
  vector[P]  beta;
  vector[Kd] gamma;
  vector[Q_count] u_raw;
  vector[Q_count] v_raw;
  real<lower=0>          tau;
  real<lower=0, upper=1> phi;
}

transformed parameters {
  vector[Q_count] u0 = u_raw - mean(u_raw);
  vector[Q_count] spatial_effect =
      tau * (sqrt(phi) * u0 + sqrt(1 - phi) * v_raw);

  // RESTORED: Floating point boundary protection for mu
  vector[N_train] mu_train;
  for (n in 1:N_train) {
    real mu_raw = inv_logit(dot_product(X_train[n], beta) + spatial_effect[region_idx_train[n]]);
    mu_train[n] = fmax(1e-6, fmin(1 - 1e-6, mu_raw));
  }

  vector[N_train] sigma2_train = exp(Z_train * gamma);
}

model {
  beta  ~ normal(0, 2.5);
  gamma ~ normal(0, 0.5);  // simplex sigma2 on log scale
  // PC prior for tau: P(tau > 1.0) = 0.01 => lambda = -log(0.01)/1.0 = 4.61
  // Ref: Simpson et al. (2017); allows posterior to reach true tau=0.80
  tau ~ exponential(4.61);
  // PC prior for phi: weakly favours unstructured spatial variation
  // Ref: Riebler et al. (2016)
  phi ~ beta(0.5, 0.5);
  v_raw ~ normal(0, 1);

  sum(u_raw) ~ normal(0, 0.001 * Q_count);

  target += -0.5 * dot_product(
      u0,
      csr_matrix_times_vector(Q_count, Q_count, Q_x, Q_v, Q_u, u0)
  );

  target += simplex_lpdf(y_train | mu_train, sigma2_train);
}

generated quantities {
  vector[N_train] log_lik;    
  vector[N_test]  y_pred;     

  for (i in 1:N_train) {
    log_lik[i] = simplex_lpdf(y_train[i:i] | mu_train[i:i], sigma2_train[i:i]);
  }

  for (j in 1:N_test) {
    real mu_raw   = inv_logit(dot_product(X_test[j], beta) + spatial_effect[region_idx_test[j]]);
    real mu_t     = fmax(1e-6, fmin(1 - 1e-6, mu_raw)); // RESTORED
    real sigma2_t = exp(dot_product(Z_test[j], gamma));

    real var_y       = sigma2_t * pow(mu_t, 3) * pow(1 - mu_t, 3);
    real var_clipped = fmin(var_y, mu_t * (1 - mu_t) * 0.49); 
    real kappa       = mu_t * (1 - mu_t) / var_clipped - 1;
    real a           = fmax(mu_t * kappa, 0.01);
    real b           = fmax((1 - mu_t) * kappa, 0.01);
    y_pred[j]        = beta_rng(a, b);
  }
}