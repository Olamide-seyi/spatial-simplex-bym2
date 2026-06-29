#!/bin/bash
#SBATCH --job-name=malaria_sim
#SBATCH --partition=malariamodelling
#SBATCH --array=1-600%300
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim/logs/%x_%A_%a.out
#SBATCH --error=/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim/logs/%x_%A_%a.err

set -e

PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"

# Ensure R packages in Environment
# Initialise modules inside Slurm batch shell
source /etc/profile.d/modules.sh 2>/dev/null || true
module purge
module load R/4.5.2-gfbf-2025b
module load lattice/0.22-7-gfbf-2025b-R-4.5.2
module load Matrix/1.7-4-gfbf-2025b-R-4.5.2
module load R-research-stack/2026.05-gfbf-2025b-R-4.5.2

# Do not use the old default R user library
unset R_LIBS
export R_LIBS_USER=/hpc/home/hpcuser001/R/4.5.2-gfbf-2025b-rocky9
mkdir -p "$R_LIBS_USER"

# Ignore user startup files that may force old library paths
export R_PROFILE_USER=/dev/null
export R_ENVIRON_USER=/dev/null

echo "Node: $(hostname)"
echo "GLIBC: $(getconf GNU_LIBC_VERSION)"
echo "R_LIBS_USER=$R_LIBS_USER"
echo "R_LIBS_SITE=${R_LIBS_SITE:-unset}"
# End

cd "$PROJECT_DIR"


# Uncomment this if you have a clean central R library
# export R_LIBS_SITE=/apps/R/site-library/4.5.3-rocky9

export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"

# Convert array task 1-600 into:
# 6 scenarios x 100 repetitions
TASK=$SLURM_ARRAY_TASK_ID

if [ "$TASK" -le 100 ]; then
    SAMPLE="Small"
    SPATIAL="Weak"
    REP=$TASK

elif [ "$TASK" -le 200 ]; then
    SAMPLE="Small"
    SPATIAL="Strong"
    REP=$((TASK - 100))

elif [ "$TASK" -le 300 ]; then
    SAMPLE="Medium"
    SPATIAL="Weak"
    REP=$((TASK - 200))

elif [ "$TASK" -le 400 ]; then
    SAMPLE="Medium"
    SPATIAL="Strong"
    REP=$((TASK - 300))

elif [ "$TASK" -le 500 ]; then
    SAMPLE="Large"
    SPATIAL="Weak"
    REP=$((TASK - 400))

else
    SAMPLE="Large"
    SPATIAL="Strong"
    REP=$((TASK - 500))
fi

echo "Job ID: $SLURM_JOB_ID"
echo "Array Task ID: $SLURM_ARRAY_TASK_ID"
echo "Sample: $SAMPLE"
echo "Spatial: $SPATIAL"
echo "Rep: $REP"
echo "Host: $(hostname)"
echo "Start: $(date)"

Rscript --vanilla 04_R/03_hpc_single_rep.r \
  --rep="$REP" \
  --dgp=3 \
  --sample="$SAMPLE" \
  --spatial="$SPATIAL" \
  --suffix=dgp3_boundary

echo "Finished: $(date)"
