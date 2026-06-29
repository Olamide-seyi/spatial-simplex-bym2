#!/bin/bash
PROJECT_DIR="$HOME/PhD_Spatial_Simplex_pcprior_neutral_sim"
mkdir -p "$PROJECT_DIR/logs"

for SAMPLE in Small Medium Large; do
  for SPATIAL in Weak Strong; do
    JOBNAME="ss_bound2_${SAMPLE}_${SPATIAL}"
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

module load R
export PROJECT_DIR="${PROJECT_DIR}"

Rscript ${PROJECT_DIR}/04_R/03_hpc_single_rep.r \
  --rep=\${SLURM_ARRAY_TASK_ID} \
  --dgp=2 \
  --sample=${SAMPLE} \
  --spatial=${SPATIAL} \
  --suffix=dgp2_boundary
EOF
    echo "Submitted: $JOBNAME"
  done
done