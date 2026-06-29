#!/bin/bash
# Resubmit missing reps for DGP1 and DGP2 lower boundary
PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"

submit_cell () {
  local DGP=$1
  local SAMPLE=$2
  local SPATIAL=$3
  local ARRAY=$4
  local JOBNAME="ss_low${DGP}_${SAMPLE}_${SPATIAL}_redo"
  local TIMELIM="06:00:00"
  if [ "$SAMPLE" = "Small" ] || [ "$SAMPLE" = "Medium" ]; then
    TIMELIM="02:00:00"
  fi

  sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=${JOBNAME}
#SBATCH --partition=malariamodelling
#SBATCH --array=${ARRAY}
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=${TIMELIM}
#SBATCH --output=${PROJECT_DIR}/logs/%x_%A_%a.out
#SBATCH --error=${PROJECT_DIR}/logs/%x_%A_%a.err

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

echo "Node: \$(hostname)"
echo "Rep: \$SLURM_ARRAY_TASK_ID | DGP${DGP} ${SAMPLE}-${SPATIAL} (lower)"
echo "Start: \$(date)"

cd "\$PROJECT_DIR"
export OMP_NUM_THREADS="\$SLURM_CPUS_PER_TASK"

Rscript --vanilla 04_R/03_hpc_single_rep.r \
  --rep="\$SLURM_ARRAY_TASK_ID" \
  --dgp=${DGP} \
  --sample=${SAMPLE} \
  --spatial=${SPATIAL} \
  --suffix=dgp${DGP}_lower

echo "Finished: \$(date)"
EOF
  echo "Submitted: $JOBNAME (array: $ARRAY)"
}

# ===== DGP1 LOWER MISSING =====
submit_cell 1 Medium Strong "16"
submit_cell 1 Large  Strong "14,36,37,39,41,48,51,55,56,83,84,85,86,87,91,92,99"

# ===== DGP2 LOWER MISSING =====
submit_cell 2 Large  Weak   "35,58,68,69,72,73,78,80,81,82,83,84,85,87,89,92"
submit_cell 2 Large  Strong "3,12,63,69,70,71,72"

echo ""
echo "All missing reps resubmitted. Monitor with: squeue -u \$USER"