# ==============================================================================
# FILE: 04_R/03h_neutral_run_dgp2.r
# PURPOSE: Neutral simulation — DGP 2: True model = Beta (mild misspec)
#          Run on Machine B
#
# SETUP ON MACHINE B:
#   git clone https://github.com/Olamide-seyi/spatial-simplex-phd.git
#   Then: source("04_R/03h_neutral_run_dgp2.r")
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
cat("NEUTRAL SIM — MACHINE B — DGP 2: Beta Mild\n")
cat("================================================\n")

run_neutral_simulation(SCENARIO_SET=2, output_suffix="dgp2")
