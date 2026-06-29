# ==============================================================================
# FILE: 04_R/03i_neutral_run_dgp3.r
# PURPOSE: Neutral simulation — DGP 3: True model = Beta (severe misspec)
#          Run on Machine C, or after DGP2 finishes on Machine B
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
cat("NEUTRAL SIM — MACHINE C — DGP 3: Beta Severe\n")
cat("================================================\n")

run_neutral_simulation(SCENARIO_SET=3, output_suffix="dgp3")
