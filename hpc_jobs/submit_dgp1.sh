#!/bin/bash
# ==============================================================================
# FILE: hpc_jobs/submit_dgp1.sh
# PURPOSE: SLURM array job — DGP1 (Simplex true DGP), all 6 cells × 100 reps
#
# SUBMITS: 600 independent jobs (100 reps × 6 cells)
# Each job: 4 CPUs, 8GB RAM, ~30 min wall time
#
# TO SUBMIT:
#   bash hpc_jobs/submit_dgp1.sh
#
# TO MONITOR:
#   squeue -u $USER
#
# TO CANCEL ALL:
#   scancel -u $USER
# ==============================================================================

PROJECT_DIR="$HOME/PhD_Spatial_Simplex_pcprior_neutral_sim"

# Create logs directory
mkdir -p "$PROJECT_DIR/logs"

# Submit one array job per cell (6 cells total)
for SAMPLE in Small Medium Large; do
  for SPATIAL in Weak Strong; do

    JOBNAME="ss_dgp1_${SAMPLE}_${SPATIAL}"

    sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=${JOBNAME}
#SBATCH --array=1-100
#SBATCH --partition=malariamodelling
#SBATCH --cpus-per-task=4
#SBATCH --mem=7500M
#SBATCH --time=01:00:00
#SBATCH --output=${PROJECT_DIR}/logs/${JOBNAME}_%a.log
#SBATCH --error=${PROJECT_DIR}/logs/${JOBNAME}_%a.err

# Load required modules (adjust to your HPC's available modules)
module load R

# Tell R where the project is
export PROJECT_DIR="${PROJECT_DIR}"

# Run single rep — SLURM sets SLURM_ARRAY_TASK_ID automatically (1 to 100)
Rscript ${PROJECT_DIR}/04_R/03_hpc_single_rep.r \
  --rep=\${SLURM_ARRAY_TASK_ID} \
  --dgp=1 \
  --sample=${SAMPLE} \
  --spatial=${SPATIAL} \
  --suffix=dgp1
EOF

    echo "Submitted: $JOBNAME (100 reps)"
  done
done

echo ""
echo "All DGP1 jobs submitted."
echo "Monitor with: squeue -u \$USER"
