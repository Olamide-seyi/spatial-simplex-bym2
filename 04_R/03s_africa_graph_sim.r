# ==============================================================================
# FILE: 04_R/03s_africa_graph_sim.r
# PURPOSE: LOCAL sequential runner for the Africa irregular-graph simulation.
#
# Runs all 3 scenarios × 100 reps sequentially on a single machine.
# On the HPC, use submit_africa_graph_sim.sh instead (300 parallel jobs).
#
# WHAT IT DOES:
#   Runs the simulation validation study described in Section 4.6 of the paper:
#   the BYM2 Simplex and Beta models are tested on the Africa adjacency graph
#   (54 nodes, irregular 2D topology, degrees 1–14) to confirm that the ring-
#   lattice simulation results hold on the architecture BYM2 was designed for.
#
# SCENARIOS  (100 reps each):
#   dgp1   — correct Simplex specification
#   dgp3   — severe Beta misspecification (kappa=5)
#   hetero — heteroskedastic Simplex DGP (log(sigma^2) = 0.5+0.4x1-0.3x2)
#
# OUTPUT:
#   05_results/simulation/africa_graph/africa_graph_scalar_{scenario}.csv
#   05_results/simulation/africa_graph/africa_graph_coef_{scenario}.csv
#
# ESTIMATED RUNTIME (local, 4-core machine):
#   ~250-350s per rep × 2 models × 3 scenarios × 100 reps = ~50 hours
#   Use the HPC job scripts for anything beyond a quick test run.
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")

# Load all functions, configs, and Africa adjacency
source("04_R/03t_africa_graph_sim_core.r")

# Compile Stan models once (cached binary reused across reps)
cat("Compiling Stan models...\n")
mod_simplex <- cmdstan_model("03_stan/spatial_simplex_bym2.stan",
                              force_recompile = FALSE)
mod_beta    <- cmdstan_model("03_stan/spatial_beta_bym2.stan",
                              force_recompile = FALSE)
cat("Done.\n\n")

# ==============================================================================
# RUN ALL SCENARIOS
# ==============================================================================

for (scenario in c("dgp1", "dgp3", "hetero")) {
  cat(sprintf("\n\n======= SCENARIO: %s | %d reps =======\n\n",
              toupper(scenario), R_REPS))

  for (r in seq_len(R_REPS)) {
    cat(sprintf("  --- Rep %d / %d ---\n", r, R_REPS))

    res <- tryCatch(
      run_africa_graph_rep(r, scenario, mod_simplex, mod_beta),
      error = function(e) {
        cat("  ERROR:", conditionMessage(e), "\n")
        NULL
      }
    )

    if (!is.null(res))
      append_africa_results(res$scalar, res$coef, scenario)
  }

  # Print running summary after each scenario completes
  summarise_africa_graph(scenario)
}

# ==============================================================================
# FINAL SUMMARY — print table ready to fill into paper Section 4.6
# ==============================================================================
cat("\n\n====== FINAL SUMMARY (paper Table: Africa Graph Validation) ======\n")
for (scenario in c("dgp1", "dgp3", "hetero")) {
  summarise_africa_graph(scenario)
}

cat("\nResults saved to: 05_results/simulation/africa_graph/\n")
cat("Fill these values into the PLACEHOLDER cells in Section 4.6 of the paper.\n")
cat("====== 03s_africa_graph_sim.r complete ======\n")
