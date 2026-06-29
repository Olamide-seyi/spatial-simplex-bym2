#!/bin/bash
# ==============================================================================
# FILE: hpc_jobs/submit_africa_hetero.sh
# PURPOSE: Submit a single SLURM job to fit the heteroskedastic spatial simplex
#          model to the real Africa U5MR data (Section 5.4 of the paper).
#
# This is NOT an array job — it is a single model fit (N=54, 4 chains).
# Expected wall time: 2–4 hours (4 chains × 4000 warmup + 4000 sampling,
#   adapt_delta=0.99, max_treedepth=18 for the steep simplex geometry at mu~0.06).
#
# USAGE (from project root on the login node):
#   bash hpc_jobs/submit_africa_hetero.sh
#
# OUTPUTS (written to workspace folder):
#   05_results/model_fits/africa_fit_spatial_simplex_hetero.rds
#   05_results/tables/africa_tab_hetero_coef.csv
#   05_results/tables/africa_tab_hetero_compare.csv
#   03_stan/spatial_simplex_bym2_africa_hetero.stan  (auto-generated)
#
# PREREQUISITE:
#   The homoskedastic spatial simplex fit must already exist:
#     05_results/model_fits/africa_fit_spatial_simplex.rds
#   If it does not, run 08_africa_fit_models.r first (or submit_africa_hom.sh).
# ==============================================================================

PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"
mkdir -p "$PROJECT_DIR/logs"

sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=africa_hetero_fit
#SBATCH --partition=malariamodelling
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=${PROJECT_DIR}/logs/africa_hetero_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/africa_hetero_%j.err

set -e
PROJECT_DIR="${PROJECT_DIR}"

source /etc/profile.d/modules.sh 2>/dev/null || true
module use /hpc/apps/easybuild/modules/all 2>/dev/null || true
module purge
module load R/4.5.2-gfbf-2025b
module load lattice/0.22-7-gfbf-2025b-R-4.5.2
module load Matrix/1.7-4-gfbf-2025b-R-4.5.2
module load R-research-stack/2026.05-gfbf-2025b-R-4.5.2

unset R_LIBS
export R_LIBS_USER=/hpc/home/hpcuser001/R/4.5.2-gfbf-2025b-rocky9
mkdir -p "\$R_LIBS_USER"
export R_PROFILE_USER=/dev/null
export R_ENVIRON_USER=/dev/null
export OMP_NUM_THREADS="\$SLURM_CPUS_PER_TASK"
export PROJECT_DIR="\${PROJECT_DIR}"

echo "Node:  \$(hostname)"
echo "Start: \$(date)"
echo "Job:   Africa heteroskedastic spatial simplex fit"
echo "       log(sigma^2_i) = gamma0 + gamma1*log_gdp_pc + gamma2*urban_std"
echo ""

cd "${PROJECT_DIR}"
export OMP_NUM_THREADS="\$SLURM_CPUS_PER_TASK"

Rscript --vanilla 04_R/08b_africa_hetero_fit.r

echo ""
echo "Finished: \$(date)"
echo ""
echo "Key outputs:"
echo "  05_results/model_fits/africa_fit_spatial_simplex_hetero.rds"
echo "  05_results/tables/africa_tab_hetero_coef.csv"
echo "  05_results/tables/africa_tab_hetero_compare.csv"
echo ""
echo "Transfer results then fill Section 5.4 placeholders in the paper."
EOF

echo "Submitted: africa_hetero_fit"
echo ""
echo "Monitor with:  squeue -u \$USER --name=africa_hetero_fit"
echo "Check log:     tail -f ${PROJECT_DIR}/logs/africa_hetero_*.out"
echo ""
echo "When complete:"
echo "  1. Inspect 05_results/tables/africa_tab_hetero_coef.csv"
echo "  2. Inspect 05_results/tables/africa_tab_hetero_compare.csv"
echo "  3. Fill the PLACEHOLDER cells in paper Section 5.4"
