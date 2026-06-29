# ==============================================================================
# FILE: 04_R/03_hpc_single_rep_hetero.r
# PURPOSE: HPC single-rep wrapper for the heteroskedastic scenario
#
# Called from SLURM array job:
#   Rscript 04_R/03_hpc_single_rep_hetero.r --rep=N --sample=X --spatial=Y
# ==============================================================================

# --- Parse command-line arguments ---
args <- commandArgs(trailingOnly=TRUE)
get_arg <- function(name, default=NULL) {
  key   <- paste0("--", name, "=")
  match <- grep(key, args, value=TRUE)
  if (length(match) == 0) {
    if (is.null(default)) stop(sprintf("Required argument --%s not provided", name))
    return(default)
  }
  sub(key, "", match[1])
}

REP_ID        <- as.integer(get_arg("rep"))
SAMPLE_LABEL  <- get_arg("sample",  "Medium")
SPATIAL_LABEL <- get_arg("spatial", "Strong")
OUTPUT_SUFFIX <- "heteroskedastic"

cat(sprintf("============================================================\n"))
cat(sprintf("HPC HETERO REP: Rep=%d | Sample=%s | Spatial=%s\n",
            REP_ID, SAMPLE_LABEL, SPATIAL_LABEL))
cat(sprintf("============================================================\n\n"))

# --- Set working directory ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR",
                          unset="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim")
setwd(PROJECT_DIR)
cat(sprintf("Working directory: %s\n", getwd()))

# --- Load core functions ---
source("04_R/03f_neutral_sim_core.r")

# --- Load heteroskedastic overrides (functions only, no execution) ---
source("04_R/03q_neutral_run_heteroskedastic.r")

# --- Compile Stan models ---
cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile=FALSE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile=FALSE)
cat("Done.\n\n")

# --- Validate ---
if (!SAMPLE_LABEL %in% names(SAMPLE_SIZES)) {
  stop(sprintf("Unknown sample label: '%s'", SAMPLE_LABEL))
}
if (!SPATIAL_LABEL %in% names(SPATIAL_CONFIGS)) {
  stop(sprintf("Unknown spatial label: '%s'", SPATIAL_LABEL))
}

samp_cfg <- SAMPLE_SIZES[[SAMPLE_LABEL]]
sp_cfg   <- SPATIAL_CONFIGS[[SPATIAL_LABEL]]

# --- Output files ---
dir.create("05_results/simulation/neutral", showWarnings=FALSE, recursive=TRUE)
coef_file    <- sprintf("05_results/simulation/neutral/neutral_coef_%s.csv",    OUTPUT_SUFFIX)
scalar_file  <- sprintf("05_results/simulation/neutral/neutral_scalar_%s.csv",  OUTPUT_SUFFIX)
spatial_file <- sprintf("05_results/simulation/neutral/neutral_spatial_%s.csv", OUTPUT_SUFFIX)

# --- Skip if already complete ---
if (file.exists(scalar_file)) {
  existing <- readr::read_csv(scalar_file, show_col_types=FALSE)
  already  <- existing %>%
    dplyr::filter(
      Model       == "Spatial_Simplex",
      Sample      == SAMPLE_LABEL,
      Spatial_Cfg == SPATIAL_LABEL,
      Rep         == REP_ID)
  if (nrow(already) > 0) {
    cat(sprintf("Rep %d already complete — exiting.\n", REP_ID))
    quit(status=0)
  }
}

# --- Run the rep ---
res <- tryCatch(
  run_neutral_iteration(
    rep_id        = REP_ID,
    dgp_scenario  = 1,   # always 1 for heteroskedastic
    sample_label  = SAMPLE_LABEL,
    spatial_label = SPATIAL_LABEL,
    tau_true      = sp_cfg$tau,
    phi_true      = sp_cfg$phi,
    q             = samp_cfg$q,
    obs_per_region= samp_cfg$n,
    phi_prec      = 20),
  error=function(e) {
    cat("FATAL ERROR:", conditionMessage(e), "\n")
    NULL })

# --- Write results ---
if (!is.null(res)) {
  readr::write_csv(res$coef,    coef_file,    append=file.exists(coef_file))
  readr::write_csv(res$scalar,  scalar_file,  append=file.exists(scalar_file))
  readr::write_csv(res$spatial, spatial_file, append=file.exists(spatial_file))
  cat(sprintf("\nRep %d written to %s\n", REP_ID, scalar_file))
} else {
  cat(sprintf("\nRep %d failed\n", REP_ID))
  quit(status=1)
}
