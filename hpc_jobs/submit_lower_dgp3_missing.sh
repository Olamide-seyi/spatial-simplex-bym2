#!/bin/bash
# Resubmit missing reps for DGP3 lower boundary
PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"

submit_cell () {
  local SAMPLE=$1
  local SPATIAL=$2
  local ARRAY=$3
  local JOBNAME="ss_low3_${SAMPLE}_${SPATIAL}_redo"

  sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=${JOBNAME}
#SBATCH --partition=malariamodelling
#SBATCH --array=${ARRAY}
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=06:00:00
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
echo "Rep: \$SLURM_ARRAY_TASK_ID | DGP3 ${SAMPLE}-${SPATIAL} (lower)"
echo "Start: \$(date)"

cd "\$PROJECT_DIR"
export OMP_NUM_THREADS="\$SLURM_CPUS_PER_TASK"

Rscript --vanilla 04_R/03_hpc_single_rep.r \
  --rep="\$SLURM_ARRAY_TASK_ID" \
  --dgp=3 \
  --sample=${SAMPLE} \
  --spatial=${SPATIAL} \
  --suffix=dgp3_lower

echo "Finished: \$(date)"
EOF
  echo "Submitted: $JOBNAME"
}

submit_cell Large Weak   "19,24,25,27,31,32,33,34,40,42,44,50,56,57,59,60,61,63,66,67,70,71,74,75,76,77,78,79,80,81,82,84,85,86,87,89,93,94,96,98,99,100"
submit_cell Large Strong "1,3,4,6,7,9,38,39,40,41,42,43,44,45,46,47,48,49,51,52,54,55,56,57,58,59,60,61,62,63,64,65,66"

echo ""
echo "Resubmitted. Monitor with: squeue -u \$USER"
