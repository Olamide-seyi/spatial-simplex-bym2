#!/bin/bash
# ==============================================================================
# Submit DGP3 LOWER boundary jobs — run AFTER DGP1+DGP2 lower finishes
# ==============================================================================

PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"
mkdir -p "$PROJECT_DIR/logs"

for SAMPLE in Small Medium Large; do
  for SPATIAL in Weak Strong; do

    JOBNAME="ss_lower3_${SAMPLE}_${SPATIAL}"

    if [ "$SAMPLE" = "Large" ]; then
      TIMELIM="06:00:00"
    else
      TIMELIM="02:00:00"
    fi

    sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=${JOBNAME}
#SBATCH --partition=malariamodelling
#SBATCH --array=1-100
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
echo "Rep: \$SLURM_ARRAY_TASK_ID | DGP: 3 | Sample: ${SAMPLE} | Spatial: ${SPATIAL}"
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
  done
done

echo ""
echo "DGP3 lower boundary jobs submitted (600 jobs total)."
echo "Monitor with: squeue -u \$USER"
