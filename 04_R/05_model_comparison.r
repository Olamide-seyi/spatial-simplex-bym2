# ==============================================================================
# FILE: 04_R/05_model_comparison.r
# PURPOSE: Compare all four models using predictive and diagnostic metrics
#
# METRICS:
#   - WAIC and LOO-CV     (Bayesian predictive fit; from cmdstanr)
#   - RMSE                (in-sample point prediction error)
#   - CRPS                (probabilistic forecast quality)
#   - Moran's I           (residual spatial autocorrelation)
#
# INPUTS  (from 05_results/model_fits/):
#   - fit_spatial_simplex.rds
#   - fit_spatial_beta.rds
#   - fit_nonspatial_simplex.rds
#   - fit_nonspatial_beta.rds
#
# Also reads:
#   - 02_data/processed/wards_clean.csv
#   - 02_data/processed/adjacency_csr.rds
#
# OUTPUTS (to 05_results/simulation/):
#   - model_comparison_table.csv
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")

suppressPackageStartupMessages({
  library(cmdstanr)
  library(loo)
  library(spdep)
  library(readr)
  library(dplyr)
  library(gamlss)
  library(betareg)
  library(scoringRules)   # For CRPS: install with install.packages("scoringRules")
})

cat("====== 05_model_comparison.r ======\n\n")

# ------------------------------------------------------------------------------
# 1. Load fitted models and data
# ------------------------------------------------------------------------------
cat("Loading fitted models...\n")

fit_sp_simplex  <- readRDS("05_results/model_fits/fit_spatial_simplex.rds")
fit_sp_beta     <- readRDS("05_results/model_fits/fit_spatial_beta.rds")
fit_ns_simplex  <- readRDS("05_results/model_fits/fit_nonspatial_simplex.rds")
fit_ns_beta     <- readRDS("05_results/model_fits/fit_nonspatial_beta.rds")

wards     <- readr::read_csv("02_data/processed/wards_clean.csv",
                             show_col_types = FALSE)
adj_csr   <- readRDS("02_data/processed/adjacency_csr.rds")
y_obs     <- wards$coverage

cat("  All models loaded.\n\n")

# ------------------------------------------------------------------------------
# 2. WAIC and LOO-CV (Bayesian models only)
# ------------------------------------------------------------------------------
cat("Computing WAIC and LOO-CV for Bayesian models...\n")

loo_sp_simplex <- fit_sp_simplex$loo()
loo_sp_beta    <- fit_sp_beta$loo()

waic_sp_simplex <- fit_sp_simplex$waic()
waic_sp_beta    <- fit_sp_beta$waic()

cat("\n--- LOO-CV comparison ---\n")
comp_loo <- loo::loo_compare(loo_sp_simplex, loo_sp_beta)
print(comp_loo)

cat("\n--- WAIC ---\n")
cat(sprintf("  Spatial Simplex WAIC: %.2f  (p_eff = %.1f)\n",
            waic_sp_simplex$estimates["waic", "Estimate"],
            waic_sp_simplex$estimates["p_waic", "Estimate"]))
cat(sprintf("  Spatial Beta    WAIC: %.2f  (p_eff = %.1f)\n",
            waic_sp_beta$estimates["waic", "Estimate"],
            waic_sp_beta$estimates["p_waic", "Estimate"]))

# ------------------------------------------------------------------------------
# 3. In-sample RMSE for all four models
# ------------------------------------------------------------------------------
cat("\nComputing in-sample RMSE...\n")

# Bayesian models: posterior mean of mu
mu_sp_simplex <- fit_sp_simplex$summary("mu")$mean
mu_sp_beta    <- fit_sp_beta$summary("mu")$mean

# Non-spatial models: fitted values
mu_ns_simplex <- fitted(fit_ns_simplex)
mu_ns_beta    <- fitted(fit_ns_beta)

rmse <- function(y, yhat) sqrt(mean((y - yhat)^2))

rmse_results <- data.frame(
  Model = c("Spatial Simplex", "Spatial Beta",
            "Non-spatial Simplex", "Non-spatial Beta"),
  RMSE  = c(
    rmse(y_obs, mu_sp_simplex),
    rmse(y_obs, mu_sp_beta),
    rmse(y_obs, mu_ns_simplex),
    rmse(y_obs, mu_ns_beta)
  )
)
print(rmse_results)

# ------------------------------------------------------------------------------
# 4. CRPS (probabilistic accuracy; lower = better)
# ------------------------------------------------------------------------------
cat("\nComputing CRPS (Continuous Ranked Probability Score)...\n")

# Extract posterior predictive samples for Bayesian models
yrep_sp_simplex <- fit_sp_simplex$draws("y_rep", format = "matrix")
yrep_sp_beta    <- fit_sp_beta$draws("y_rep",    format = "matrix")

crps_sp_simplex <- mean(scoringRules::crps_sample(y_obs, t(yrep_sp_simplex)))
crps_sp_beta    <- mean(scoringRules::crps_sample(y_obs, t(yrep_sp_beta)))

cat(sprintf("  Spatial Simplex CRPS: %.4f\n", crps_sp_simplex))
cat(sprintf("  Spatial Beta    CRPS: %.4f\n", crps_sp_beta))

# ------------------------------------------------------------------------------
# 5. Moran's I on residuals (test for remaining spatial autocorrelation)
# ------------------------------------------------------------------------------
cat("\nComputing Moran's I on Pearson residuals...\n")

# Build listw object from adjacency matrix
nb_list <- spdep::mat2listw(as.matrix(adj_csr$Q == 0 & !diag(nrow(adj_csr$Q))),
                             style = "W")

# Pearson residuals (observed - fitted) / sqrt(V(mu))
# For simplex: V(mu) = sigma2 * mu^3*(1-mu)^3
sigma2_sp_simplex <- exp(fit_sp_simplex$summary("gamma")$mean[1])
resid_sp_simplex  <- (y_obs - mu_sp_simplex) /
                     sqrt(sigma2_sp_simplex * mu_sp_simplex^3 * (1 - mu_sp_simplex)^3)

# For beta: V(mu) = mu*(1-mu)/(1+kappa)
kappa_sp_beta  <- exp(fit_sp_beta$summary("gamma")$mean[1])
resid_sp_beta  <- (y_obs - mu_sp_beta) /
                  sqrt(mu_sp_beta * (1 - mu_sp_beta) / (1 + kappa_sp_beta))

moran_simplex <- spdep::moran.test(resid_sp_simplex, nb_list)
moran_beta    <- spdep::moran.test(resid_sp_beta,    nb_list)

cat(sprintf("  Spatial Simplex: Moran's I = %.4f  (p = %.4f)\n",
            moran_simplex$statistic, moran_simplex$p.value))
cat(sprintf("  Spatial Beta:    Moran's I = %.4f  (p = %.4f)\n",
            moran_beta$statistic,    moran_beta$p.value))
cat("  (Non-significant p-value means no remaining spatial autocorrelation)\n")

# ------------------------------------------------------------------------------
# 6. Compile and save comparison table
# ------------------------------------------------------------------------------
comparison_table <- data.frame(
  Model = c("Spatial Simplex (BYM2)", "Spatial Beta (BYM2)",
            "Non-spatial Simplex",    "Non-spatial Beta"),
  RMSE  = c(
    rmse(y_obs, mu_sp_simplex),
    rmse(y_obs, mu_sp_beta),
    rmse(y_obs, mu_ns_simplex),
    rmse(y_obs, mu_ns_beta)
  ),
  WAIC  = c(
    waic_sp_simplex$estimates["waic", "Estimate"],
    waic_sp_beta$estimates["waic", "Estimate"],
    NA, NA
  ),
  ELPD_LOO = c(
    loo_sp_simplex$estimates["elpd_loo", "Estimate"],
    loo_sp_beta$estimates["elpd_loo", "Estimate"],
    NA, NA
  ),
  CRPS = c(crps_sp_simplex, crps_sp_beta, NA, NA),
  Morans_I = c(
    moran_simplex$statistic,
    moran_beta$statistic,
    NA, NA
  ),
  Morans_p = c(
    moran_simplex$p.value,
    moran_beta$p.value,
    NA, NA
  )
)

cat("\n===== Full Comparison Table =====\n")
print(comparison_table, digits = 4)

readr::write_csv(comparison_table,
                 "05_results/simulation/model_comparison_table.csv")
cat("\nSaved: 05_results/simulation/model_comparison_table.csv\n")
cat("====== 05_model_comparison.r complete ======\n")
