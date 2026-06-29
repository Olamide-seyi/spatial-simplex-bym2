# ==============================================================================
# FILE: 04_R/03n_neutral_run_dgp1_lower.r
# PURPOSE: Neutral simulation — DGP 1 (Simplex) LOWER-BOUNDARY outcomes
#          Run on Machine A after DGP1 boundary upper finishes
#
# SCIENTIFIC RATIONALE:
#   The simplex variance function V(mu) = mu^3*(1-mu)^3 is symmetric around
#   0.5. The upper boundary scenario (intercept=1.50, mu≈0.82) establishes
#   the simplex model's advantage near the upper boundary. This scenario
#   establishes the symmetric result near the lower boundary (mu≈0.18),
#   corresponding to settings such as:
#     - Near-zero immunisation coverage in severely underserved wards
#     - Low-prevalence disease incidence rates
#     - Near-zero food security scores in famine-affected regions
#   Without this scenario, the distributional advantage claim is one-sided.
#   A reviewer will ask: "Does the advantage hold symmetrically near zero?"
#   This scenario answers that question.
#
# TRUE COEFFICIENTS:
#   intercept = -1.50   mu ≈ plogis(-1.50) = 0.18
#   x1 =  0.50, x2 = -0.30, x3 = 0.40, x4 = 0.20
#
# OUTPUT: 05_results/simulation/neutral/neutral_*_dgp1_lower.csv
# ESTIMATED RUNTIME: ~3-4 days
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")   # move up to project root
system("caffeinate -i", wait=FALSE, ignore.stdout=TRUE, ignore.stderr=TRUE)

source("04_R/03f_neutral_sim_core.r")

# Override intercept — lower boundary
BETA_TRUE_NEUTRAL <- c(
  "(Intercept)" = -1.50,   # KEY: mu ≈ plogis(-1.50) = 0.18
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
cat("LOWER BOUNDARY — DGP 1: Spatial Simplex\n")
cat(sprintf("intercept = -1.50 | mu ≈ %.2f\n", plogis(-1.50)))
cat(sprintf("N_REPS=%d | WARMUP=%d | ITER=%d | CHAINS=%d\n",
            N_REPS, WARMUP, ITER, CHAINS))
cat(sprintf("Samples: %s\n", paste(names(SAMPLE_SIZES), collapse=", ")))
cat(sprintf("Spatial: %s\n\n", paste(names(SPATIAL_CONFIGS), collapse=", ")))
cat(strrep("=", 50), "\n\n", sep="")

run_neutral_simulation(SCENARIO_SET=1, output_suffix="dgp1_lower")
