#!/bin/bash
# ==============================================================================
# Submit contamination scenario — 4 cells (2 types × 2 spatial), Medium only
# Total: 400 reps
# ==============================================================================

PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"
mkdir -p "$PROJECT_DIR/logs"

for CONTAM in random boundary; do
  for SPATIAL in Weak Strong; do

    JOBNAME="ss_contam_${CONTAM}_${SPATIAL}"

    sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=${JOBNAME}
#SBATCH --partition=malariamodelling
#SBATCH --array=1-100
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=${PROJECT_DIR}/logs/%x_%A_%a.out
#SBATCH --error=${PROJECT_DIR}/logs/%x_%A_%a.err

set -e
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

echo "Node: \$(hostname)"
echo "Rep: \$SLURM_ARRAY_TASK_ID | Contam: ${CONTAM} | Spatial: ${SPATIAL}"
echo "Start: \$(date)"

cd "${PROJECT_DIR}"
export OMP_NUM_THREADS="\$SLURM_CPUS_PER_TASK"

Rscript --vanilla 04_R/03_hpc_single_rep_contam.r \
  --rep="\$SLURM_ARRAY_TASK_ID" \
  --spatial=${SPATIAL} \
  --contam=${CONTAM}

echo "Finished: \$(date)"
EOF
    echo "Submitted: $JOBNAME"
  done
done

echo ""
echo "Contamination jobs submitted (400 reps total, Medium sample only)."
echo "Monitor with: squeue -u \$USER"
