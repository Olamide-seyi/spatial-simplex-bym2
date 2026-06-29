# ==============================================================================
# FILE: 04_R/03_hpc_single_rep_africa_graph.r
# PURPOSE: HPC single-replicate runner for the Africa irregular-graph simulation.
#          Called by SLURM array job (submit_africa_graph_sim.sh).
#
# USAGE (SLURM sets --rep automatically via SLURM_ARRAY_TASK_ID):
#   Rscript 04_R/03_hpc_single_rep_africa_graph.r \
#     --rep=$SLURM_ARRAY_TASK_ID \
#     --scenario=dgp1
#
# ARGUMENTS:
#   --rep      : replicate index (1–100)
#   --scenario : one of  dgp1 | dgp3 | hetero
#
# SCENARIOS:
#   dgp1   — Spatial Simplex (correct specification)
#   dgp3   — Spatial Beta κ=5 (severe misspecification)
#   hetero — Heteroskedastic Simplex (log(σ²) = 0.5 + 0.4*x1 − 0.3*x2)
#
# OUTPUT (append-safe CSVs):
#   05_results/simulation/africa_graph/africa_graph_scalar_{scenario}.csv
#   05_results/simulation/africa_graph/africa_graph_coef_{scenario}.csv
# ==============================================================================

# --- Parse command-line arguments ---
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  key   <- paste0("--", name, "=")
  match <- grep(key, args, value = TRUE)
  if (length(match) == 0) {
    if (is.null(default))
      stop(sprintf("Required argument --%s not provided", name))
    return(default)
  }
  sub(key, "", match[1])
}

REP_ID   <- as.integer(get_arg("rep"))
SCENARIO <- tolower(get_arg("scenario"))

stopifnot(SCENARIO %in% c("dgp1", "dgp3", "hetero"))

cat(sprintf("============================================================\n"))
cat(sprintf("AFRICA GRAPH SIM | Rep=%d | Scenario=%s\n", REP_ID, SCENARIO))
cat(sprintf("Start: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat(sprintf("Node: %s\n", Sys.info()[["nodename"]]))
cat(sprintf("============================================================\n\n"))

# --- Working directory ---
# PROJECT_DIR is set by the SLURM job script (export PROJECT_DIR=...).
# The fallback below matches your actual HPC path — safe to use directly too.
PROJECT_DIR <- Sys.getenv(
  "PROJECT_DIR",
  unset = "/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"
)
setwd(PROJECT_DIR)
cat(sprintf("Working directory: %s\n\n", getwd()))

# --- Load core functions ---
source("04_R/03t_africa_graph_sim_core.r")

# --- Skip if this rep is already complete ---
out_dir     <- "05_results/simulation/africa_graph"
scalar_file <- file.path(out_dir, sprintf("africa_graph_scalar_%s.csv", SCENARIO))

if (file.exists(scalar_file)) {
  existing <- readr::read_csv(scalar_file, show_col_types = FALSE)
  already_done <- existing %>%
    dplyr::filter(Scenario == SCENARIO,
                  Model     == "Spatial_Simplex",
                  Rep       == REP_ID)
  if (nrow(already_done) > 0) {
    cat(sprintf("Rep %d (scenario=%s) already complete — exiting.\n",
                REP_ID, SCENARIO))
    quit(status = 0)
  }
}

# --- Compile Stan models (force_recompile=FALSE reuses cached binary) ---
cat("Compiling Stan models...\n")
mod_simplex <- cmdstan_model("03_stan/spatial_simplex_bym2.stan",
                              force_recompile = FALSE)
mod_beta    <- cmdstan_model("03_stan/spatial_beta_bym2.stan",
                              force_recompile = FALSE)
cat("Done.\n\n")

# --- Run the replicate ---
cat(sprintf("Running rep %d | scenario: %s\n\n", REP_ID, SCENARIO))
res <- tryCatch(
  run_africa_graph_rep(REP_ID, SCENARIO, mod_simplex, mod_beta),
  error = function(e) {
    cat("FATAL ERROR:", conditionMessage(e), "\n")
    NULL
  }
)

# --- Write results ---
if (!is.null(res) && (!is.null(res$scalar) || !is.null(res$coef))) {
  append_africa_results(res$scalar, res$coef, SCENARIO)
  cat(sprintf("\nRep %d written to %s\n", REP_ID, out_dir))
} else {
  cat(sprintf("\nRep %d produced no output — check for errors above.\n", REP_ID))
  quit(status = 1)
}

cat(sprintf("\nEnd: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
