# ==============================================================================
# FILE: 04_R/04_fit_models.r
# PURPOSE: Fit all four models to the real Oyo/Kwara ward-level CRT data
#
# MODELS FITTED:
#   1. Spatial Simplex (BYM2)   <- Novel contribution
#   2. Non-spatial Simplex GLM  <- Baseline comparison
#   3. Spatial Beta (BYM2)      <- Main benchmark
#   4. Non-spatial Beta GLM     <- Baseline comparison
#
# INPUTS  (from 02_data/processed/):
#   - stan_data_full.rds        <- Prepared Stan data list
#   - wards_clean.csv           <- Cleaned ward data (for non-spatial models)
#
# OUTPUTS (to 05_results/model_fits/):
#   - fit_spatial_simplex.rds
#   - fit_spatial_beta.rds
#   - fit_nonspatial_simplex.rds  (gamlss object)
#   - fit_nonspatial_beta.rds     (betareg object)
#
# IMPORTANT: Always save .rds fit objects immediately after fitting.
#            Stan models can take 1-4 hours on real data.
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")

suppressPackageStartupMessages({
  library(cmdstanr)
  library(gamlss)
  library(betareg)
  library(readr)
  library(dplyr)
})

cat("====== 04_fit_models.r ======\n\n")

# ------------------------------------------------------------------------------
# 1. Load prepared data
# ------------------------------------------------------------------------------
cat("Loading prepared data...\n")
stan_data <- readRDS("02_data/processed/stan_data_full.rds")
wards     <- readr::read_csv("02_data/processed/wards_clean.csv",
                             show_col_types = FALSE)

cat(sprintf("  N = %d, Q = %d wards, P = %d covariates\n\n",
            stan_data$N, stan_data$Q_count, stan_data$P))

# ------------------------------------------------------------------------------
# 2. Initial values for Stan models
# ------------------------------------------------------------------------------
make_inits_simplex <- function(P, Kd, q) {
  list(
    beta  = rep(0, P),
    gamma = rep(log(0.5), Kd),
    tau   = 0.4,
    phi   = 0.6,
    u_raw = rep(0, q),
    v_raw = rnorm(q, 0, 0.1)
  )
}

make_inits_beta <- function(P, Kd, q) {
  list(
    beta  = rep(0, P),
    gamma = rep(log(10), Kd),   # Beta precision starts high
    tau   = 0.4,
    phi   = 0.6,
    u_raw = rep(0, q),
    v_raw = rnorm(q, 0, 0.1)
  )
}

# MCMC settings
CHAINS  <- 4
WARMUP  <- 2000
ITER    <- 2000

# ------------------------------------------------------------------------------
# 3. Model 1: Spatial Simplex (BYM2) — the novel model
# ------------------------------------------------------------------------------
cat("Fitting Model 1: Spatial Simplex (BYM2)...\n")
cat("  (This may take 1-2 hours)\n")

mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_bym2.stan")

fit_sp_simplex <- mod_sp_simplex$sample(
  data            = stan_data,
  seed            = 2026,
  chains          = CHAINS,
  parallel_chains = CHAINS,
  iter_warmup     = WARMUP,
  iter_sampling   = ITER,
  adapt_delta     = 0.98,
  max_treedepth   = 15,
  init            = function() make_inits_simplex(stan_data$P, stan_data$Kd,
                                                   stan_data$Q_count)
)

# Save immediately
saveRDS(fit_sp_simplex, "05_results/model_fits/fit_spatial_simplex.rds")
cat("  Saved: fit_spatial_simplex.rds\n")
cat("  Key diagnostics:\n")
print(fit_sp_simplex$summary(c("beta", "tau", "phi", "gamma")))

# ------------------------------------------------------------------------------
# 4. Model 2: Spatial Beta (BYM2) — main benchmark
# ------------------------------------------------------------------------------
cat("\nFitting Model 2: Spatial Beta (BYM2)...\n")
cat("  (This may take 1-2 hours)\n")

mod_sp_beta <- cmdstan_model("03_stan/spatial_beta_bym2.stan")

fit_sp_beta <- mod_sp_beta$sample(
  data            = stan_data,
  seed            = 2026,
  chains          = CHAINS,
  parallel_chains = CHAINS,
  iter_warmup     = WARMUP,
  iter_sampling   = ITER,
  adapt_delta     = 0.95,
  max_treedepth   = 15,
  init            = function() make_inits_beta(stan_data$P, stan_data$Kd,
                                                stan_data$Q_count)
)

saveRDS(fit_sp_beta, "05_results/model_fits/fit_spatial_beta.rds")
cat("  Saved: fit_spatial_beta.rds\n")
print(fit_sp_beta$summary(c("beta", "tau", "phi", "gamma")))

# ------------------------------------------------------------------------------
# 5. Model 3: Non-spatial Simplex GLM (gamlss)
# ------------------------------------------------------------------------------
cat("\nFitting Model 3: Non-spatial Simplex GLM (gamlss)...\n")

fit_ns_simplex <- gamlss::gamlss(
  formula       = coverage ~ arm + settlement_type + wealth_index_std +
                  baseline_std + facility_density_std + remoteness_std,
  sigma.formula = ~ 1,
  family        = gamlss.dist::SIMPLEX(mu.link = "logit", sigma.link = "log"),
  data          = wards,
  control       = gamlss::gamlss.control(trace = FALSE)
)

saveRDS(fit_ns_simplex, "05_results/model_fits/fit_nonspatial_simplex.rds")
cat("  Saved: fit_nonspatial_simplex.rds\n")
print(summary(fit_ns_simplex))

# ------------------------------------------------------------------------------
# 6. Model 4: Non-spatial Beta regression (betareg)
# ------------------------------------------------------------------------------
cat("\nFitting Model 4: Non-spatial Beta regression (betareg)...\n")

fit_ns_beta <- betareg::betareg(
  coverage ~ arm + settlement_type + wealth_index_std +
             baseline_std + facility_density_std + remoteness_std |
             1,    # Precision model: intercept only
  data = wards
)

saveRDS(fit_ns_beta, "05_results/model_fits/fit_nonspatial_beta.rds")
cat("  Saved: fit_nonspatial_beta.rds\n")
print(summary(fit_ns_beta))

cat("\n====== All models fitted and saved ======\n")
cat("Run 05_model_comparison.r next.\n")
cat("====== 04_fit_models.r complete ======\n")
