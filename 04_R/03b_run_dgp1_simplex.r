# ==============================================================================
# FILE: 04_R/03b_run_dgp1_simplex.r
# PURPOSE: Run DGP Scenario 1 — True DGP = Spatial Simplex
#          Run as Scenario A (intended for a dedicated machine/process)
#
# THIS TESTS: Does the spatial simplex model correctly recover parameters
#             when it is the true data-generating model?
#             This is the PRIMARY result of this paper.
#
# ESTIMATED RUNTIME: ~14 days running continuously on a single machine
#
# HOW TO RUN:
#   1. Open this file in RStudio
#   2. Run: source("04_R/03b_run_dgp1_simplex.r")
#   3. Leave RStudio running — do not close the lid (caffeinate handles sleep)
#
# OUTPUT FILES (in 05_results/simulation/):
#   sim_coef_results_dgp1.csv
#   sim_scalar_results_dgp1.csv
#   sim_spatial_effects_dgp1.csv
#
# NOTE: Results append after every replicate. If R crashes, just re-run —
#       it picks up from where it left off because CSVs already have prior rows.
#       Do NOT delete the CSV files between restarts.
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")   # move up to project root

# Prevent macOS from sleeping during long simulation run
system("caffeinate -i -w $PPID &", wait=FALSE, ignore.stdout=TRUE, ignore.stderr=TRUE)
cat("caffeinate started — Mac will not sleep during simulation\n\n")

# Load all shared functions and configuration
source("04_R/03a_sim_core.r")

# Compile Stan models fresh
cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile=TRUE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile=TRUE)
cat("Done.\n\n")

cat("====================================================\n")
cat("MACHINE A — DGP 1: True DGP = Spatial Simplex\n")
cat("====================================================\n")
cat(sprintf("Config: %d reps | Warmup=%d | Iter=%d | Chains=%d\n",
            N_REPS, WARMUP, ITER, CHAINS))
cat(sprintf("Sample sizes: %s\n", paste(names(SAMPLE_SIZES), collapse=", ")))
cat(sprintf("Spatial configs: %s\n\n", paste(names(SPATIAL_CONFIGS), collapse=", ")))

# Run DGP 1 only
run_simulation(SCENARIO_SET=1, output_suffix="dgp1")
