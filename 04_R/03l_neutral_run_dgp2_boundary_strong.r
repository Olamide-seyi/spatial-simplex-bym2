# ==============================================================================
# FILE: 04_R/03l_neutral_run_dgp2_boundary_strong.r
# PURPOSE: dgp2 boundary, STRONG spatial config only.
#          Two-terminal split — pair with 03l_neutral_run_dgp2_boundary_weak.r
# OUTPUT:  05_results/simulation/neutral/neutral_*_dgp2_boundary_strong.csv
# ==============================================================================

setwd("/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim")

source("04_R/03f_neutral_sim_core.r")

# Boundary intercept (same as combined launcher)
BETA_TRUE_NEUTRAL <- c(
  "(Intercept)" =  1.50,
  "x1"          =  0.50,
  "x2"          = -0.30,
  "x3"          =  0.40,
  "x4"          =  0.20
)

# Restrict to Strong spatial config only
SPATIAL_CONFIGS <- list(
  Strong = list(tau = 0.80, phi = 0.70)
)

cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile = TRUE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile = TRUE)
cat("Done.\n\n")

cat(strrep("=", 50), "\n", sep="")
cat("BOUNDARY — DGP 2 (Beta Mild) — STRONG spatial only\n")
cat(sprintf("intercept = 1.50 | mu ≈ %.2f\n", plogis(1.50)))
cat(sprintf("N_REPS=%d | WARMUP=%d | ITER=%d | CHAINS=%d\n",
            N_REPS, WARMUP, ITER, CHAINS))
cat(sprintf("Samples: %s\n", paste(names(SAMPLE_SIZES), collapse=", ")))
cat(sprintf("Spatial: %s\n\n", paste(names(SPATIAL_CONFIGS), collapse=", ")))
cat(strrep("=", 50), "\n\n", sep="")

run_neutral_simulation(SCENARIO_SET = 2, output_suffix = "dgp2_boundary_strong")
