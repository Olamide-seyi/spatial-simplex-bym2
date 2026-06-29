# ==============================================================================
# FILE: 04_R/08b_africa_hetero_fit.r
# PURPOSE: Fit the spatial simplex model with a HETEROSKEDASTIC dispersion
#          sub-model to the Africa U5MR data.
#
# MODEL:
#   Mean:       logit(mu_i) = X * beta + phi_{k[i]}     (same as homoskedastic)
#   Dispersion: log(sigma^2_i) = gamma_0
#                               + gamma_1 * log_gdp_pc_i
#                               + gamma_2 * urban_std_i
#
# MOTIVATION (Section 5.4 of paper):
#   The spatial simplex's primary advantage over the beta is interpretive:
#   it provides direct inference on covariates that drive outcome VARIANCE.
#   The beta's precision parameterisation (log(kappa)) is incommensurable
#   with the variance scale, so no direct comparison is possible.
#   We fit the heteroskedastic simplex to answer:
#     (a) Do GDP and urbanisation significantly predict U5MR variance?
#     (b) Does the heteroskedastic simplex improve predictive fit?
#
# USES:  spatial_simplex_bym2_africa.stan (supports any Kd >= 1 via Z matrix)
#
# OUTPUTS:
#   05_results/model_fits/africa_fit_spatial_simplex_hetero.rds
#   05_results/tables/africa_tab_hetero_coef.csv
#   05_results/tables/africa_tab_hetero_compare.csv
#
# PRIOR ON NEW GAMMA COEFFICIENTS:
#   gamma[1] (intercept): N(2.0, 0.5)  — same data-calibrated prior as homo model
#   gamma[2] (log_gdp_pc): N(0, 0.5)   — same tight regularising prior as simulation
#   gamma[3] (urban_std):  N(0, 0.5)
#   These are already enforced by the Stan model's gamma ~ normal(2.0, 0.5)
#   for the intercept element. For the slope elements we override below via
#   a modified prior block using a vector prior with different means.
#
# NOTE ON STAN MODEL COMPATIBILITY:
#   spatial_simplex_bym2_africa.stan uses:
#       gamma ~ normal(2.0, 0.5);
#   This applies to ALL Kd elements. For slopes (gamma[2], gamma[3]) this
#   places the prior centre at 2.0, which is wrong (should be 0).
#   We therefore use spatial_simplex_bym2_africa_hetero.stan (written below
#   by sourcing a simple patch), which uses:
#       gamma[1] ~ normal(2.0, 0.5);
#       gamma[2:Kd] ~ normal(0, 0.5);
#   If the patched Stan file does not exist, this script creates it.
# ==============================================================================

# Set working directory — works in RStudio (local) and batch/HPC environments
if (requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  setwd("..")
} else if (nchar(Sys.getenv("PROJECT_DIR")) > 0) {
  setwd(Sys.getenv("PROJECT_DIR"))
}

suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
  library(loo)
  library(dplyr)
  library(readr)
  library(tictoc)
  library(scoringRules)
})

cat("====== 08b_africa_hetero_fit.r ======\n\n")

# ==============================================================================
# 0. Write the patched Stan model if it doesn't exist
# ==============================================================================
hetero_stan_path <- "03_stan/spatial_simplex_bym2_africa_hetero.stan"

if (!file.exists(hetero_stan_path)) {
  cat("Writing heteroskedastic Stan model...\n")

  # Write the full model directly — no dependency on spatial_simplex_bym2_africa.stan.
  # Identical to that file except the gamma prior is split: intercept N(2.0,0.5),
  # slopes N(0,0.5).  This makes 08b_africa_hetero_fit.r fully self-contained.
  stan_code <- '// spatial_simplex_bym2_africa_hetero.stan
//
// Spatial Simplex (BYM2) for Africa U5MR — HETEROSKEDASTIC dispersion.
// Identical to spatial_simplex_bym2_africa.stan except:
//   gamma[1]    ~ normal(2.0, 0.5)   [intercept: data-calibrated]
//   gamma[2:Kd] ~ normal(0,   0.5)   [slopes:    regularising]

data {
  int<lower=1> N;
  int<lower=1> Q_count;
  array[N] int<lower=1, upper=Q_count> region_idx;
  int<lower=1>  P;
  int<lower=1>  Kd;
  vector<lower=0, upper=1>[N] y;
  matrix[N, P]  X;
  matrix[N, Kd] Z;
  int<lower=1>       Q_n;
  vector[Q_n]        Q_x;
  array[Q_n]   int   Q_v;
  array[Q_count + 1] int Q_u;
}

parameters {
  vector[P]              beta;
  vector[Kd]             gamma;
  real<lower=0>          tau;
  real<lower=0, upper=1> phi;
  vector[Q_count]        u_raw;
  vector[Q_count]        v_raw;
}

transformed parameters {
  vector[Q_count] u0 = u_raw - mean(u_raw);
  vector[Q_count] spatial_effect =
    tau * (sqrt(phi) * u0 + sqrt(1.0 - phi) * v_raw);
  vector[N] eta        = X * beta;
  vector[N] log_sigma2 = Z * gamma;
  for (i in 1:N)
    eta[i] += spatial_effect[region_idx[i]];
  vector[N] mu     = inv_logit(eta);
  vector[N] sigma2 = exp(log_sigma2);
}

model {
  // Fixed-effect priors
  beta  ~ normal(0, 2);
  // Heteroskedastic dispersion prior: intercept data-calibrated, slopes regularised
  gamma[1] ~ normal(2.0, 0.5);
  if (Kd > 1)
    gamma[2:Kd] ~ normal(0, 0.5);

  // BYM2 hyperparameter priors (PC priors)
  tau ~ exponential(4.61);
  phi ~ beta(0.5, 0.5);

  // BYM2 random effect priors
  sum(u_raw) ~ normal(0, 0.001 * Q_count);
  target += -0.5 * dot_self(
    csr_matrix_times_vector(Q_count, Q_count, Q_x, Q_v, Q_u, u_raw)
  );
  v_raw ~ std_normal();

  // Simplex log-likelihood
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
  vector[N] log_lik;
  vector[N] y_rep;
  for (i in 1:N) {
    real mu_i   = mu[i];
    real sig2_i = sigma2[i];
    real yi     = y[i];
    real d_obs  = square(yi - mu_i) /
                  (yi * (1.0 - yi) * square(mu_i) * square(1.0 - mu_i));
    log_lik[i]  = - 0.5 * log(2.0 * pi())
                  - 0.5 * log(sig2_i)
                  - 1.5 * log(yi * (1.0 - yi))
                  - d_obs / (2.0 * sig2_i);
    real log_f_max = - 0.5 * log(2.0 * pi() * sig2_i) - 3.0 * log(0.5);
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
      if (attempts > 2000) { y_rep[i] = mu_i; accepted = 1; }
    }
  }
}
'
  writeLines(stan_code, hetero_stan_path)
  cat(sprintf("  Written: %s\n\n", hetero_stan_path))
} else {
  cat(sprintf("  Using existing: %s\n\n", hetero_stan_path))
}

# ==============================================================================
# 1. Load base Stan data and analysis data
# ==============================================================================
cat("Loading data...\n")
stan_data_hom <- readRDS("02_data/processed/africa_stan_data.rds")
dat           <- read_csv("02_data/processed/africa_analysis_ready.csv",
                          show_col_types = FALSE)

cat(sprintf("  N=%d, Q=%d | homoskedastic Kd=%d\n\n",
            stan_data_hom$N, stan_data_hom$Q_count, stan_data_hom$Kd))

# ==============================================================================
# 2. Build heteroskedastic Stan data (Z matrix: intercept + log_gdp_pc + urban_std)
# ==============================================================================
cat("Building heteroskedastic Z matrix (Kd=3)...\n")

# Standardise log_gdp_pc for the Z matrix
#   (already standardised in X; re-standardise from raw to ensure consistent scale)
log_gdp_std <- scale(dat$log_gdp_pc)
urban_std   <- dat$urban_std   # already standardised in the analysis-ready data

Z_hetero <- model.matrix(
  ~ 1 + log_gdp_std + urban_std,
  data = data.frame(log_gdp_std = as.numeric(log_gdp_std),
                    urban_std   = urban_std)
)
cat(sprintf("  Z_hetero dimensions: %d x %d\n", nrow(Z_hetero), ncol(Z_hetero)))
cat(sprintf("  Columns: %s\n\n", paste(colnames(Z_hetero), collapse=", ")))

stan_data_het <- stan_data_hom
stan_data_het$Z  <- Z_hetero
stan_data_het$Kd <- ncol(Z_hetero)   # = 3

# ==============================================================================
# 3. Compute data-calibrated initial values
# ==============================================================================
y_bar    <- mean(stan_data_het$y)
y_var    <- var(stan_data_het$y)
v_mu     <- y_bar^3 * (1 - y_bar)^3
sigma2_0 <- y_var / v_mu
gamma_0  <- log(sigma2_0)

cat(sprintf("  mean(y)=%.4f | implied sigma^2=%.2f | log(sigma^2)=%.2f\n\n",
            y_bar, sigma2_0, gamma_0))

make_inits_hetero <- function(P, Kd, q) {
  b    <- rep(0, P)
  b[1] <- qlogis(y_bar)
  g    <- rep(0, Kd)
  g[1] <- gamma_0   # intercept anchored to data-implied log(sigma^2)
  # slope elements start at 0 — no prior information on direction
  list(
    beta  = b,
    gamma = g,
    tau   = 0.5,
    phi   = 0.5,
    u_raw = rep(0, q),
    v_raw = rnorm(q, 0, 0.05)
  )
}

# ==============================================================================
# 4. Compile and fit the heteroskedastic model
# ==============================================================================
CHAINS <- 4
WARMUP <- 4000
ITER   <- 4000

cat("Compiling Stan model...\n")
mod_hetero <- cmdstan_model(hetero_stan_path)

cat("Fitting spatial simplex (heteroskedastic dispersion)...\n")
tictoc::tic("SS-Het")

fit_ss_het <- mod_hetero$sample(
  data            = stan_data_het,
  seed            = 2027,
  chains          = CHAINS,
  parallel_chains = CHAINS,
  iter_warmup     = WARMUP,
  iter_sampling   = ITER,
  adapt_delta     = 0.99,
  max_treedepth   = 18,
  init            = function() make_inits_hetero(stan_data_het$P,
                                                  stan_data_het$Kd,
                                                  stan_data_het$Q_count)
)
tictoc::toc()

# Diagnostics
diag     <- fit_ss_het$diagnostic_summary(quiet = TRUE)
s        <- fit_ss_het$summary()
rhat_max <- max(s$rhat, na.rm = TRUE)
div_tot  <- sum(diag$num_divergent)
td_pct   <- round(100 * sum(diag$num_max_treedepth) / (CHAINS * (WARMUP + ITER)), 1)
cat(sprintf("\n  [SS-Het] Rhat_max=%.3f | divergent=%d | treedepth%%=%.1f\n",
            rhat_max, div_tot, td_pct))
if (rhat_max > 1.01) warning("Rhat > 1.01 — not converged. Consider more warmup.")
if (div_tot  > 0)    warning(sprintf("%d divergent transitions.", div_tot))

# Save
dir.create("05_results/model_fits", showWarnings = FALSE, recursive = TRUE)
saveRDS(fit_ss_het, "05_results/model_fits/africa_fit_spatial_simplex_hetero.rds")
cat("  Saved: africa_fit_spatial_simplex_hetero.rds\n\n")

# Key parameter summary
cat("Posterior summaries (gamma = dispersion coefficients):\n")
gamma_summary <- fit_ss_het$summary(
  variables = c("gamma"),
  mean, sd,
  ~quantile(.x, probs = c(0.025, 0.10, 0.90, 0.975))
)
gamma_summary <- gamma_summary |>
  mutate(
    parameter_label = c(
      "gamma[1] (intercept)",
      "gamma[2] (log_gdp_pc)",
      "gamma[3] (urban_std)"
    )
  )
print(gamma_summary)

# ==============================================================================
# 5. Compute LOO-CV for model comparison
# ==============================================================================
cat("\nComputing LOO-CV for heteroskedastic model...\n")

log_lik_het <- fit_ss_het$draws("log_lik", format = "matrix")
loo_het     <- loo(log_lik_het, cores = 4)
cat("  LOO-ELPD (SS-Het):", round(loo_het$estimates["elpd_loo", "Estimate"], 2),
    "(SE", round(loo_het$estimates["elpd_loo", "SE"], 2), ")\n")
cat("  p_LOO:", round(loo_het$estimates["p_loo", "Estimate"], 1), "\n")

# Load homoskedastic LOO for comparison
fit_ss_hom_path <- "05_results/model_fits/africa_fit_spatial_simplex.rds"
if (file.exists(fit_ss_hom_path)) {
  cat("\nLoading homoskedastic simplex fit for comparison...\n")
  fit_ss_hom <- readRDS(fit_ss_hom_path)
  log_lik_hom <- fit_ss_hom$draws("log_lik", format = "matrix")
  loo_hom     <- loo(log_lik_hom, cores = 4)

  cat("\nLOO comparison (positive = better):\n")
  loo_comp <- loo_compare(loo_hom, loo_het)
  print(loo_comp)

  elpd_diff  <- loo_comp[2, "elpd_diff"]
  se_diff    <- loo_comp[2, "se_diff"]
  cat(sprintf("\n  Hetero vs Hom: delta ELPD = %.2f (SE = %.2f, z = %.2f)\n",
              elpd_diff, se_diff, elpd_diff / se_diff))
  cat("  (|z| < 2 => no meaningful predictive improvement)\n\n")
} else {
  cat("\n  Homoskedastic fit not found; skipping LOO comparison.\n")
  cat("  Run 08_africa_fit_models.r first, then re-run this script.\n\n")
}

# ==============================================================================
# 6. Compute CRPS and RMSE for heteroskedastic model
# ==============================================================================
cat("Computing CRPS and RMSE (in-sample)...\n")
y_rep_mat <- fit_ss_het$draws("y_rep", format = "matrix")
y_obs     <- stan_data_het$y

crps_vals <- scoringRules::crps_sample(y_obs, t(y_rep_mat))
rmse_val  <- sqrt(mean((rowMeans(t(y_rep_mat)) - y_obs)^2))
cat(sprintf("  SS-Het: mean CRPS = %.4f | RMSE = %.4f\n", mean(crps_vals), rmse_val))

# ==============================================================================
# 7. Export tables
# ==============================================================================
dir.create("05_results/tables", showWarnings = FALSE, recursive = TRUE)

# Table: dispersion coefficient posteriors
cat("\nExporting dispersion coefficient table...\n")
hetero_coef_tab <- fit_ss_het$summary(
  variables = c("gamma"),
  mean, sd,
  ~quantile(.x, probs = c(0.025, 0.975))
) |>
  rename(q2.5 = `2.5%`, q97.5 = `97.5%`) |>
  mutate(
    label         = c("gamma[0] (intercept)",
                       "gamma[1] (log GDP pc)",
                       "gamma[2] (urbanisation)"),
    mean  = round(mean, 3),
    sd    = round(sd, 3),
    q2.5  = round(q2.5, 3),
    q97.5 = round(q97.5, 3),
    `95% CI` = paste0("[", q2.5, ", ", q97.5, "]"),
    `Evidence` = ifelse(sign(q2.5) == sign(q97.5), "Credible (95%)", "Spans zero")
  ) |>
  select(label, mean, sd, `95% CI`, `Evidence`)

write_csv(hetero_coef_tab,
          "05_results/tables/africa_tab_hetero_coef.csv")
cat("  Saved: africa_tab_hetero_coef.csv\n")
print(hetero_coef_tab)

# Table: model comparison summary
cat("\nExporting model comparison table...\n")
compare_tab <- data.frame(
  Model             = c("SS-Hom (intercept only)",
                         "SS-Het (GDP + Urban)",
                         "SB (spatial beta)"),
  ELPD_LOO          = c(131.88,
                         round(loo_het$estimates["elpd_loo", "Estimate"], 2),
                         135.18),
  SE_LOO            = c(6.93,
                         round(loo_het$estimates["elpd_loo", "SE"], 2),
                         5.36),
  p_LOO             = c(15.5,
                         round(loo_het$estimates["p_loo", "Estimate"], 1),
                         8.3),
  CRPS              = c(0.015,
                         round(mean(crps_vals), 4),
                         0.010),
  RMSE              = c(0.022,
                         round(rmse_val, 4),
                         0.018)
)

write_csv(compare_tab,
          "05_results/tables/africa_tab_hetero_compare.csv")
cat("  Saved: africa_tab_hetero_compare.csv\n")
print(compare_tab)

# ==============================================================================
# 8. Summary interpretation
# ==============================================================================
cat("\n====== Interpretation guide ======\n")
cat("gamma[2] (log GDP pc): negative = wealthier countries have lower U5MR variance\n")
cat("gamma[3] (urban_std):  negative = more urbanised => lower variance\n")
cat("\nKey claim (paper Section 5.4):\n")
cat("  Even if CRPS/ELPD does not improve over SS-Hom or SB, the posterior\n")
cat("  on gamma[2:3] provides direct inference about what DRIVES U5MR variance\n")
cat("  -- an inferential quantity the spatial beta cannot provide.\n")
cat("\n====== 08b_africa_hetero_fit.r complete ======\n")
