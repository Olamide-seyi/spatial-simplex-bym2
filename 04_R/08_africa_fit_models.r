# ==============================================================================
# FILE: 04_R/08_africa_fit_models_v2.r
# PURPOSE: Fit spatial simplex, spatial beta, and non-spatial models to the
#          CORRECTED African under-5 mortality data.
#
# WHAT CHANGED FROM v1 (08_africa_fit_models_FIXED.r):
#
#   FIX 1 — Stan model file: now uses spatial_simplex_bym2_africa.stan
#     This model has recalibrated priors for the Africa application context:
#       - gamma ~ normal(2.0, 1.0)  [was log(0.5) init; implied sigma^2~0.5
#         far from the data-implied sigma^2~7 at mu~0.06]
#       - beta  ~ normal(0, 2)      [was normal(0,10) in simulation version]
#     These prior changes reduce the distance warmup must travel and shorten
#     the posterior gradient paths that drive deep treedepth.
#
#   FIX 2 — Initial values: gamma started at log(6.8) ~ 1.9 not log(0.5)
#     The Africa data implies dispersion ~7x higher than the simulation.
#     Starting gamma at log(0.5) put warmup 2.6 log-units from the posterior mode.
#
#   FIX 3 — max_treedepth raised to 18
#     At mu~0.06, the simplex log-likelihood has curvature ~4x steeper than
#     at mu~0.5 (gradient factor = 1/(mu*(1-mu)) ~ 18 vs 4). This means the
#     Hamiltonian path requires more leapfrog steps. Raising the limit from 15
#     to 18 allows the sampler to complete these paths without truncation.
#     Note: this does NOT fix an underlying problem — it accommodates the
#     inherent geometry of the simplex model at low proportions.
#     With Fixes 1 and 2, the treedepth SHOULD decrease substantially.
#     max_treedepth=18 is a safety net.
#
# EXPECTED OUTCOME: treedepth % drops from 58% to <10%; chain times ~200-400s.
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")

suppressPackageStartupMessages({
  library(cmdstanr)
  library(gamlss)
  library(gamlss.dist)
  library(betareg)
  library(readr)
  library(dplyr)
  library(tictoc)
  library(posterior)
})

cat("====== 08_africa_fit_models_v2.r ======\n\n")

# ------------------------------------------------------------------------------
# 1. Load data (must come from 07_africa_data_prep_FIXED.r)
# ------------------------------------------------------------------------------
cat("Loading prepared data...\n")
stan_data <- readRDS("02_data/processed/africa_stan_data.rds")
dat       <- readr::read_csv("02_data/processed/africa_analysis_ready.csv",
                             show_col_types = FALSE)

cat(sprintf("  N = %d, Q = %d, P = %d, Kd = %d\n",
            stan_data$N, stan_data$Q_count, stan_data$P, stan_data$Kd))
cat(sprintf("  y range: [%.4f, %.4f]  mean = %.4f  median = %.4f\n\n",
            min(stan_data$y), max(stan_data$y),
            mean(stan_data$y), median(stan_data$y)))

# Hard guard — refuse to run on corrupted data
stopifnot("y not in (0,1) — re-run 07_africa_data_prep_FIXED.r first" =
            all(stan_data$y > 0 & stan_data$y < 1))

# ------------------------------------------------------------------------------
# 2. Initial values
# ------------------------------------------------------------------------------
# The key improvements vs earlier versions:
#   - beta[1] anchored to logit(mean(y))
#   - gamma anchored to log(implied sigma^2)
#     Implied sigma^2 = sample_var(y) / (mean(y)^3 * (1-mean(y))^3)
# ------------------------------------------------------------------------------
y_bar    <- mean(stan_data$y)
y_var    <- var(stan_data$y)
v_mu     <- y_bar^3 * (1 - y_bar)^3        # V(mu) at sample mean
sigma2_0 <- y_var / v_mu                    # implied sigma^2
gamma_0  <- log(sigma2_0)                   # initial log(sigma^2)

cat(sprintf("  mean(y) = %.4f  => logit(mean) = %.3f\n",
            y_bar, qlogis(y_bar)))
cat(sprintf("  var(y)  = %.6f  => implied sigma^2 = %.2f  => log(sigma^2) = %.2f\n\n",
            y_var, sigma2_0, gamma_0))

make_inits_simplex <- function(P, Kd, q) {
  b    <- rep(0, P)
  b[1] <- qlogis(y_bar)      # intercept at logit(mean y)
  list(
    beta  = b,
    gamma = rep(gamma_0, Kd),   # dispersion calibrated to data
    tau   = 0.5,
    phi   = 0.5,
    u_raw = rep(0, q),
    v_raw = rnorm(q, 0, 0.05)
  )
}

make_inits_beta <- function(P, Kd, q) {
  b    <- rep(0, P)
  b[1] <- qlogis(y_bar)
  # Beta precision: at mean y ~ 0.06, phi_beta ~ mu*(1-mu)/var - 1
  phi_beta_0 <- max(5, y_bar * (1 - y_bar) / y_var - 1)
  list(
    beta  = b,
    gamma = rep(log(phi_beta_0), Kd),
    tau   = 0.5,
    phi   = 0.5,
    u_raw = rep(0, q),
    v_raw = rnorm(q, 0, 0.05)
  )
}

# Diagnostic helper
print_diagnostics <- function(fit, label) {
  s        <- fit$summary()
  rhat_max <- max(s$rhat, na.rm = TRUE)
  ess_min  <- min(pmin(s$ess_bulk, s$ess_tail, na.rm = TRUE), na.rm = TRUE)
  diag     <- fit$diagnostic_summary(quiet = TRUE)
  td_pct   <- round(100 * sum(diag$num_max_treedepth) /
                      (CHAINS * (WARMUP + ITER)), 1)
  div_tot  <- sum(diag$num_divergent)
  
  cat(sprintf("  [%s] Rhat_max=%.3f | ESS_min=%.0f | treedepth%%=%.1f | diverg=%d\n",
              label, rhat_max, ess_min, td_pct, div_tot))
  if (rhat_max > 1.01)  cat("  *** WARNING: Rhat > 1.01 — not converged\n")
  if (div_tot  > 0)     cat(sprintf("  *** WARNING: %d divergent transitions\n", div_tot))
  if (td_pct   > 10)    cat(sprintf("  *** WARNING: %.0f%% treedepth hits — consider raising limit\n", td_pct))
}

# MCMC settings
# WARMUP=4000: generous adaptation for tau-phi and beta[1]-gamma ridges
# ITER=4000:   16000 post-warmup draws; needed because the gamma posterior
#              is genuinely wide — more draws reduce between-chain Rhat
CHAINS <- 4
WARMUP <- 4000
ITER   <- 4000

# ==============================================================================
# 3. Model 1: Spatial Simplex (BYM2) — RECALIBRATED STAN MODEL
# ==============================================================================
cat("Fitting Model 1: Spatial Simplex (BYM2)...\n")
tictoc::tic("Spatial Simplex")

# Uses spatial_simplex_bym2_africa.stan with:
#   gamma ~ normal(2.0, 0.5)   [tightened from 1.0 to prevent ridge drift]
#   beta  ~ normal(0, 2)
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_bym2_africa.stan")

fit_sp_simplex <- mod_sp_simplex$sample(
  data            = stan_data,
  seed            = 2026,
  chains          = CHAINS,
  parallel_chains = CHAINS,
  iter_warmup     = WARMUP,
  iter_sampling   = ITER,
  adapt_delta     = 0.99,
  max_treedepth   = 18,
  init            = function() make_inits_simplex(stan_data$P, stan_data$Kd,
                                                  stan_data$Q_count)
)

tictoc::toc()
print_diagnostics(fit_sp_simplex, "Spatial Simplex")

# Per-chain means for gamma and tau — quick check that chains agree
cat("  Per-chain means (gamma, tau, phi):\n")
chain_check <- fit_sp_simplex$draws(c("gamma", "tau", "phi"), format = "df") |>
  dplyr::group_by(.chain) |>
  dplyr::summarise(
    gamma_mean = round(mean(`gamma[1]`), 3),
    tau_mean   = round(mean(tau), 3),
    phi_mean   = round(mean(phi), 3),
    .groups    = "drop"
  )
print(chain_check)

saveRDS(fit_sp_simplex, "05_results/model_fits/africa_fit_spatial_simplex.rds")
cat("  Saved: africa_fit_spatial_simplex.rds\n")
cat("  Key parameters:\n")
print(fit_sp_simplex$summary(c("beta", "tau", "phi", "gamma")))

# ==============================================================================
# 4. Model 2: Spatial Beta (BYM2) — RECALIBRATED STAN MODEL
# ==============================================================================
cat("\nFitting Model 2: Spatial Beta (BYM2)...\n")
tictoc::tic("Spatial Beta")

# Uses spatial_beta_bym2_africa.stan with:
#   gamma ~ normal(3.9, 0.5)  [log-precision; data-implied phi~47.5, log(47.5)=3.86]
#   beta  ~ normal(0, 2)      [tightened from N(0,10)]
#   max_treedepth = 18        [beta at mu~0.06 has same steep-gradient issue as simplex]
mod_sp_beta <- cmdstan_model("03_stan/spatial_beta_bym2_africa.stan")

fit_sp_beta <- mod_sp_beta$sample(
  data            = stan_data,
  seed            = 2026,
  chains          = CHAINS,
  parallel_chains = CHAINS,
  iter_warmup     = WARMUP,
  iter_sampling   = ITER,
  adapt_delta     = 0.97,
  max_treedepth   = 18,
  init            = function() make_inits_beta(stan_data$P, stan_data$Kd,
                                               stan_data$Q_count)
)

tictoc::toc()
print_diagnostics(fit_sp_beta, "Spatial Beta")

cat("  Per-chain means (gamma, tau, phi):\n")
chain_check_beta <- fit_sp_beta$draws(c("gamma", "tau", "phi"), format = "df") |>
  dplyr::group_by(.chain) |>
  dplyr::summarise(
    gamma_mean = round(mean(`gamma[1]`), 3),
    tau_mean   = round(mean(tau), 3),
    phi_mean   = round(mean(phi), 3),
    .groups    = "drop"
  )
print(chain_check_beta)

saveRDS(fit_sp_beta, "05_results/model_fits/africa_fit_spatial_beta.rds")
cat("  Saved: africa_fit_spatial_beta.rds\n")
print(fit_sp_beta$summary(c("beta", "tau", "phi", "gamma")))

# ==============================================================================
# 5. Model 3: Non-spatial Simplex GLM (gamlss)
# ==============================================================================
cat("\nFitting Model 3: Non-spatial Simplex GLM (gamlss)...\n")
tictoc::tic("Non-spatial Simplex")

fit_ns_simplex <- gamlss::gamlss(
  formula       = u5mr_prop ~ log_gdp_pc + log_health_exp + urban_std +
    fertility_std + fem_educ_std,
  sigma.formula = ~ 1,
  family        = gamlss.dist::SIMPLEX(mu.link = "logit", sigma.link = "log"),
  data          = dat,
  control       = gamlss::gamlss.control(trace = FALSE, n.cyc = 100)
)

tictoc::toc()
saveRDS(fit_ns_simplex, "05_results/model_fits/africa_fit_nonspatial_simplex.rds")
cat("  Saved: africa_fit_nonspatial_simplex.rds\n")
cat("  Coefficients:\n")
print(coef(fit_ns_simplex))
cat(sprintf("  Dispersion log(sigma^2) = %.3f, sigma^2 = %.3f\n",
            coef(fit_ns_simplex, what = "sigma"),
            exp(coef(fit_ns_simplex, what = "sigma"))))

# ==============================================================================
# 6. Model 4: Non-spatial Beta regression (betareg)
# ==============================================================================
cat("\nFitting Model 4: Non-spatial Beta regression (betareg)...\n")
tictoc::tic("Non-spatial Beta")

fit_ns_beta <- betareg::betareg(
  u5mr_prop ~ log_gdp_pc + log_health_exp + urban_std +
    fertility_std + fem_educ_std | 1,
  data = dat
)

tictoc::toc()
saveRDS(fit_ns_beta, "05_results/model_fits/africa_fit_nonspatial_beta.rds")
cat("  Saved: africa_fit_nonspatial_beta.rds\n")
cat("  Coefficients:\n")
print(coef(fit_ns_beta))

# ==============================================================================
# 7. Summary
# ==============================================================================
cat("\n====== All 4 models fitted and saved ======\n")
cat("  africa_fit_spatial_simplex.rds  (from spatial_simplex_bym2_africa.stan)\n")
cat("  africa_fit_spatial_beta.rds     (from spatial_beta_bym2.stan)\n")
cat("  africa_fit_nonspatial_simplex.rds\n")
cat("  africa_fit_nonspatial_beta.rds\n")
cat("\nNext: source('04_R/09_africa_results.r')\n")
cat("====== 08_africa_fit_models_v2.r complete ======\n")
