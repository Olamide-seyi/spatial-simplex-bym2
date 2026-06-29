#!/bin/bash
# ==============================================================================
# FILE: hpc_jobs/00_setup_and_test.sh
# PURPOSE: Step-by-step HPC setup — run this FIRST before submitting any jobs
#
# RUN THIS ON THE LOGIN NODE (not inside a job):
#   bash hpc_jobs/00_setup_and_test.sh
# ==============================================================================

PROJECT_DIR="$HOME/PhD_Spatial_Simplex_pcprior_neutral_sim"

echo "============================================================"
echo "STEP 1: Check R is available"
echo "============================================================"
module load R 2>/dev/null || echo "NOTE: 'module load R' failed — try 'module avail' to see what's available"
R --version | head -1
echo ""

echo "============================================================"
echo "STEP 2: Install CmdStanR and CmdStan (first time only)"
echo "        This takes 5-15 minutes — only needed once"
echo "============================================================"
R --vanilla --quiet <<'REOF'
# Install CmdStanR if not already installed
if (!requireNamespace("cmdstanr", quietly=TRUE)) {
  cat("Installing cmdstanr...\n")
  install.packages("cmdstanr",
    repos=c("https://stan-dev.r-universe.dev", "https://cloud.r-project.org"),
    quiet=TRUE)
} else {
  cat("cmdstanr already installed\n")
}

library(cmdstanr)

# Install CmdStan if not already installed
if (is.null(tryCatch(cmdstan_path(), error=function(e) NULL))) {
  cat("Installing CmdStan (compiling — this takes ~10 min)...\n")
  install_cmdstan(cores=4)
} else {
  cat(sprintf("CmdStan already installed: %s\n", cmdstan_path()))
}

# Verify
cat(sprintf("\nCmdStan version: %s\n", cmdstan_version()))
check_cmdstan_toolchain()
REOF
echo ""

echo "============================================================"
echo "STEP 3: Install required R packages"
echo "============================================================"
R --vanilla --quiet <<'REOF'
pkgs <- c("Matrix","readr","dplyr","tidyr","ggplot2","posterior",
          "loo","gamlss","gamlss.dist","scoringRules","tictoc")
missing <- pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]
if (length(missing) > 0) {
  cat(sprintf("Installing: %s\n", paste(missing, collapse=", ")))
  install.packages(missing, repos="https://cloud.r-project.org", quiet=TRUE)
} else {
  cat("All packages already installed\n")
}
REOF
echo ""

echo "============================================================"
echo "STEP 4: Quick 1-rep test (Small, Weak, DGP1)"
echo "        Should complete in ~3-5 minutes"
echo "============================================================"
mkdir -p "$PROJECT_DIR/logs"

Rscript "$PROJECT_DIR/04_R/03_hpc_single_rep.r" \
  --rep=1 \
  --dgp=1 \
  --sample=Small \
  --spatial=Weak \
  --suffix=dgp1_hpc_test

echo ""
echo "============================================================"
if [ -f "$PROJECT_DIR/05_results/simulation/neutral/neutral_scalar_dgp1_hpc_test.csv" ]; then
  echo "✅ TEST PASSED — output file created successfully"
  echo "   You are ready to submit the full jobs."
  echo ""
  echo "Next steps:"
  echo "  bash hpc_jobs/submit_dgp1.sh           # DGP1 (600 jobs)"
  echo "  bash hpc_jobs/submit_dgp2_dgp3_boundary.sh  # DGP2, DGP3, boundary"
else
  echo "❌ TEST FAILED — check the output above for errors"
  echo "   Common fixes:"
  echo "   1. Wrong PROJECT_DIR path — edit this script"
  echo "   2. CmdStan not found — run Step 2 again"
  echo "   3. Module not loaded — try 'module avail R' on the cluster"
fi
echo "============================================================"
