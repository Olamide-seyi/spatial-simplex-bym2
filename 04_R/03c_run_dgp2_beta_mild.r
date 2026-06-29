# ==============================================================================
# FILE: 04_R/03c_run_dgp2_beta_mild.r
# PURPOSE: Run DGP Scenario 2 — True DGP = Spatial Beta (mild misspecification)
#          Run this on MACHINE B
#
# THIS TESTS: How does the spatial simplex model perform when the data are
#             actually from a Beta distribution (phi_prec=20, moderate spread)?
#             This tests ROBUSTNESS under mild misspecification.
#
# ESTIMATED RUNTIME: ~14 days running continuously
#
# SETUP ON MACHINE B:
#   1. Install R, RStudio, and CmdStan (see README.md)
#   2. Clone the GitHub repo:
#      git clone https://github.com/Olamide-seyi/spatial-simplex-phd.git
#   3. Open the project in RStudio
#   4. Install packages:
#      install.packages(c("cmdstanr","Matrix","MASS","readr","dplyr","tidyr",
#                         "ggplot2","posterior","loo","gamlss","gamlss.dist",
#                         "scoringRules","tictoc"))
#   5. Run: source("04_R/03c_run_dgp2_beta_mild.r")
#
# OUTPUT FILES (in 05_results/simulation/):
#   sim_coef_results_dgp2.csv
#   sim_scalar_results_dgp2.csv
#   sim_spatial_effects_dgp2.csv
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
cat("MACHINE B — DGP 2: True DGP = Beta (mild misspec)\n")
cat("====================================================\n")
cat(sprintf("Config: %d reps | Warmup=%d | Iter=%d | Chains=%d\n",
            N_REPS, WARMUP, ITER, CHAINS))
cat(sprintf("Sample sizes: %s\n", paste(names(SAMPLE_SIZES), collapse=", ")))
cat(sprintf("Spatial configs: %s\n\n", paste(names(SPATIAL_CONFIGS), collapse=", ")))

run_simulation(SCENARIO_SET=2, output_suffix="dgp2")
