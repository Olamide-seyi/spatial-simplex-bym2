# ==============================================================================
# FILE: 04_R/03m_neutral_run_dgp3_boundary.r
# PURPOSE: Neutral simulation — DGP 3 (Beta severe) with BOUNDARY-SKEWED outcomes
#          Run on Machine C, or after DGP2 boundary finishes on Machine B
#
# WHY THIS SCENARIO EXISTS:
#   Tests robustness of the spatial simplex model under SEVERE Beta
#   misspecification (phi_prec=5, high variance) when outcomes are near the
#   upper boundary (mu≈0.82). This is the most extreme stress test —
#   severe distributional misspecification in the boundary regime where
#   the two distributions are most different.
#
# TRUE DGP: Beta distribution with phi_prec=5 (severe misspecification)
# INTERCEPT: 1.50 — mu ≈ plogis(1.50) = 0.82
#
# OUTPUT: 05_results/simulation/neutral/neutral_*_dgp3_boundary.csv
# ESTIMATED RUNTIME: ~3-4 days
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")   # move up to project root
#system("caffeinate -i", wait=FALSE, ignore.stdout=TRUE, ignore.stderr=TRUE)

source("04_R/03f_neutral_sim_core.r")

# Override intercept — boundary scenario
BETA_TRUE_NEUTRAL <- c(
  "(Intercept)" =  1.50,   # KEY: mu ≈ plogis(1.50) = 0.82
  "x1"          =  0.50,
  "x2"          = -0.30,
  "x3"          =  0.40,
  "x4"          =  0.20
)

cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile=TRUE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile=TRUE)
cat("Done.\n\n")

cat(strrep("=", 50), "\n", sep="")
cat("BOUNDARY SCENARIO — DGP 3: Beta Severe Misspecification\n")
cat(sprintf("intercept = 1.50 | mu ≈ %.2f\n", plogis(1.50)))
cat(sprintf("N_REPS=%d | WARMUP=%d | ITER=%d | CHAINS=%d\n",
            N_REPS, WARMUP, ITER, CHAINS))
cat(sprintf("Samples: %s\n", paste(names(SAMPLE_SIZES), collapse=", ")))
cat(sprintf("Spatial: %s\n\n", paste(names(SPATIAL_CONFIGS), collapse=", ")))
cat(strrep("=", 50), "\n\n", sep="")

run_neutral_simulation(SCENARIO_SET=3, output_suffix="dgp3_boundary")
