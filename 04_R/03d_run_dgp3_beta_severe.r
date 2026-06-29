# ==============================================================================
# FILE: 04_R/03d_run_dgp3_beta_severe.r
# PURPOSE: Run DGP Scenario 3 — True DGP = Spatial Beta (severe misspecification)
#          Run this on MACHINE C, OR run after DGP2 finishes on Machine B
#
# THIS TESTS: How does the spatial simplex model perform when the data are
#             from a high-variance Beta distribution (phi_prec=5)?
#             This is the STRESS TEST — most extreme misspecification.
#
# ESTIMATED RUNTIME: ~14 days running continuously
#
# SETUP: Same as Machine B — see 03c_run_dgp2_beta_mild.r for instructions.
#
# OUTPUT FILES (in 05_results/simulation/):
#   sim_coef_results_dgp3.csv
#   sim_scalar_results_dgp3.csv
#   sim_spatial_effects_dgp3.csv
#
# When done, copy these 3 CSV files to the same folder on Machine A.
# Then run 03e_combine_and_plot.r on Machine A to combine all results.
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")   # move up to project root

system("caffeinate -i &", wait=FALSE)
cat("caffeinate started — Mac will not sleep during simulation\n\n")

source("04_R/03a_sim_core.r")

cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile=TRUE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile=TRUE)
cat("Done.\n\n")

cat("====================================================\n")
cat("MACHINE C — DGP 3: True DGP = Beta (severe misspec)\n")
cat("====================================================\n")
cat(sprintf("Config: %d reps | Warmup=%d | Iter=%d | Chains=%d\n",
            N_REPS, WARMUP, ITER, CHAINS))
cat(sprintf("Sample sizes: %s\n", paste(names(SAMPLE_SIZES), collapse=", ")))
cat(sprintf("Spatial configs: %s\n\n", paste(names(SPATIAL_CONFIGS), collapse=", ")))

run_simulation(SCENARIO_SET=3, output_suffix="dgp3")
