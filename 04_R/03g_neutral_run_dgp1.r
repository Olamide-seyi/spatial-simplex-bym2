# ==============================================================================
# FILE: 04_R/03g_neutral_run_dgp1.r
# PURPOSE: Neutral simulation — DGP 1: True model = Spatial Simplex
#          Run on Machine A
#
# This answers: "Does the spatial simplex model correctly recover parameters
#               when it is the true data-generating model?"
#               Using generic covariates — no application-specific structure.
#
# ESTIMATED RUNTIME: ~2 days (vs ~14 days for applied simulation)
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")   # move up to project root
#system("caffeinate -i -w $PPID &", wait=FALSE,
#       ignore.stdout=TRUE, ignore.stderr=TRUE)

source("04_R/03f_neutral_sim_core.r")

cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile=TRUE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile=TRUE)
cat("Done.\n\n")

cat("================================================\n")
cat("NEUTRAL SIM — MACHINE A — DGP 1: Spatial Simplex\n")
cat("================================================\n")
cat(sprintf("N_REPS=%d | WARMUP=%d | ITER=%d | CHAINS=%d\n",
            N_REPS, WARMUP, ITER, CHAINS))
cat(sprintf("Samples: %s\n", paste(names(SAMPLE_SIZES), collapse=", ")))
cat(sprintf("Spatial: %s\n\n", paste(names(SPATIAL_CONFIGS), collapse=", ")))

run_neutral_simulation(SCENARIO_SET=1, output_suffix="dgp1")
