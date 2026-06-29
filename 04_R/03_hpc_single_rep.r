# ==============================================================================
# FILE: 04_R/03_hpc_single_rep.r
# PURPOSE: HPC single-replicate runner — called by SLURM array jobs
#
# This script runs exactly ONE replicate for ONE cell (dgp × sample × spatial)
# and appends the result to the shared CSV files.
#
# It is called by the SLURM job scripts like this:
#   Rscript 04_R/03_hpc_single_rep.r --rep=1 --dgp=1 --sample=Medium --spatial=Strong
#
# SLURM array jobs automatically set --rep=$SLURM_ARRAY_TASK_ID
#
# ARGUMENTS:
#   --rep     : replicate number (1–100)
#   --dgp     : DGP scenario (1, 2, or 3)
#   --sample  : sample size label (Small, Medium, or Large)
#   --spatial : spatial config label (Weak or Strong)
#   --suffix  : output file suffix (default: dgp1, dgp2, dgp3, or dgp1_boundary)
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

REP_ID       <- as.integer(get_arg("rep"))
DGP_SCENARIO <- as.integer(get_arg("dgp"))
SAMPLE_LABEL <- get_arg("sample",  "Medium")
SPATIAL_LABEL <- get_arg("spatial", "Strong")
OUTPUT_SUFFIX <- get_arg("suffix",  paste0("dgp", DGP_SCENARIO))

cat(sprintf("============================================================\n"))
cat(sprintf("HPC SINGLE REP: Rep=%d | DGP=%d | Sample=%s | Spatial=%s\n",
            REP_ID, DGP_SCENARIO, SAMPLE_LABEL, SPATIAL_LABEL))
cat(sprintf("Output suffix: %s\n", OUTPUT_SUFFIX))
cat(sprintf("============================================================\n\n"))

# --- Set working directory (HPC absolute path — adjust if needed) ---
# This should be wherever you upload your project on the HPC
PROJECT_DIR <- Sys.getenv("PROJECT_DIR",
                          unset="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim")
setwd(PROJECT_DIR)
cat(sprintf("Working directory: %s\n", getwd()))

# --- Load core (sets up all functions, configs, packages) ---
source("04_R/03f_neutral_sim_core.r")
if (grepl("lower", OUTPUT_SUFFIX)) {
  BETA_TRUE_NEUTRAL <- c(
    "(Intercept)" = -1.50,
    "x1"          =  0.50,
    "x2"          = -0.30,
    "x3"          =  0.40,
    "x4"          =  0.20
  )
  cat("Lower boundary override: intercept=-1.50, mu≈0.18\n")
} else if (grepl("boundary", OUTPUT_SUFFIX)) {
  BETA_TRUE_NEUTRAL <- c(
    "(Intercept)" =  1.50,
    "x1"          =  0.50,
    "x2"          = -0.30,
    "x3"          =  0.40,
    "x4"          =  0.20
  )
  cat("Upper boundary override: intercept=1.50, mu≈0.82\n")
}

# --- Compile Stan models ---
# force_recompile=FALSE: on HPC the binary is compiled once and reused
cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile=FALSE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile=FALSE)
cat("Done.\n\n")

# --- Validate arguments ---
if (!SAMPLE_LABEL %in% names(SAMPLE_SIZES)) {
  stop(sprintf("Unknown sample label: '%s'. Must be one of: %s",
               SAMPLE_LABEL, paste(names(SAMPLE_SIZES), collapse=", ")))
}
if (!SPATIAL_LABEL %in% names(SPATIAL_CONFIGS)) {
  stop(sprintf("Unknown spatial label: '%s'. Must be one of: %s",
               SPATIAL_LABEL, paste(names(SPATIAL_CONFIGS), collapse=", ")))
}
if (!DGP_SCENARIO %in% 1:3) {
  stop(sprintf("DGP must be 1, 2, or 3. Got: %d", DGP_SCENARIO))
}

samp_cfg  <- SAMPLE_SIZES[[SAMPLE_LABEL]]
sp_cfg    <- SPATIAL_CONFIGS[[SPATIAL_LABEL]]
phi_prec  <- dgp_phi_map[as.character(DGP_SCENARIO)]

# --- Output files ---
dir.create("05_results/simulation/neutral", showWarnings=FALSE, recursive=TRUE)
coef_file    <- sprintf("05_results/simulation/neutral/neutral_coef_%s.csv",    OUTPUT_SUFFIX)
scalar_file  <- sprintf("05_results/simulation/neutral/neutral_scalar_%s.csv",  OUTPUT_SUFFIX)
spatial_file <- sprintf("05_results/simulation/neutral/neutral_spatial_%s.csv", OUTPUT_SUFFIX)

# --- Check if this rep already exists (safe to rerun — will skip) ---
if (file.exists(scalar_file)) {
  existing <- readr::read_csv(scalar_file, show_col_types=FALSE)
  already  <- existing %>%
    dplyr::filter(
      Model       == "Spatial_Simplex",
      DGP         == dgp_labels[as.character(DGP_SCENARIO)],
      Sample      == SAMPLE_LABEL,
      Spatial_Cfg == SPATIAL_LABEL,
      Rep         == REP_ID)
  if (nrow(already) > 0) {
    cat(sprintf("Rep %d already complete for this cell — exiting.\n", REP_ID))
    quit(status=0)
  }
}

# --- Run the replicate ---
res <- tryCatch(
  run_neutral_iteration(
    rep_id        = REP_ID,
    dgp_scenario  = DGP_SCENARIO,
    sample_label  = SAMPLE_LABEL,
    spatial_label = SPATIAL_LABEL,
    tau_true      = sp_cfg$tau,
    phi_true      = sp_cfg$phi,
    q             = samp_cfg$q,
    obs_per_region= samp_cfg$n,
    phi_prec      = phi_prec),
  error=function(e) {
    cat("FATAL ERROR in rep:", conditionMessage(e), "\n")
    NULL })

# --- Write results ---
if (!is.null(res)) {
  readr::write_csv(res$coef,    coef_file,    append=file.exists(coef_file))
  readr::write_csv(res$scalar,  scalar_file,  append=file.exists(scalar_file))
  readr::write_csv(res$spatial, spatial_file, append=file.exists(spatial_file))
  cat(sprintf("\n✅ Rep %d written to %s\n", REP_ID, scalar_file))
} else {
  cat(sprintf("\n❌ Rep %d failed — nothing written\n", REP_ID))
  quit(status=1)
}
