#!/bin/bash
# ==============================================================================
# Targeted rerun for DGP3 boundary — Large-Weak and Large-Strong missing reps
# ==============================================================================
PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"

# ========== LARGE-WEAK MISSING (46 reps) ==========
sbatch <<'EOF'
#!/bin/bash
#SBATCH --job-name=dgp3b_LW_redo
#SBATCH --partition=malariamodelling
#SBATCH --array=10,11,13,18,19,20,24,25,26,29,30,31,32,34,35,36,38,58,60,62,64,65,66,68,69,70,71,72,73,75,76,77,78,79,81,83,86,87,88,89,90,91,92,93,94,95
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim/logs/%x_%A_%a.out
#SBATCH --error=/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim/logs/%x_%A_%a.err

set -e
PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"

source /etc/profile.d/modules.sh 2>/dev/null || true
module use /hpc/apps/easybuild/modules/all 2>/dev/null || true
module purge
module load R/4.5.2-gfbf-2025b
module load lattice/0.22-7-gfbf-2025b-R-4.5.2
module load Matrix/1.7-4-gfbf-2025b-R-4.5.2
module load R-research-stack/2026.05-gfbf-2025b-R-4.5.2

unset R_LIBS
export R_LIBS_USER=/hpc/home/hpcuser001/R/4.5.2-gfbf-2025b-rocky9
mkdir -p "$R_LIBS_USER"
export R_PROFILE_USER=/dev/null
export R_ENVIRON_USER=/dev/null

echo "Node: $(hostname)"
echo "Rep: $SLURM_ARRAY_TASK_ID | Sample: Large | Spatial: Weak"
echo "Start: $(date)"

cd "$PROJECT_DIR"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"

Rscript --vanilla 04_R/03_hpc_single_rep.r \
  --rep="$SLURM_ARRAY_TASK_ID" \
  --dgp=3 \
  --sample=Large \
  --spatial=Weak \
  --suffix=dgp3_boundary

echo "Finished: $(date)"
EOF

# ========== LARGE-STRONG MISSING (43 reps) ==========
sbatch <<'EOF'
#!/bin/bash
#SBATCH --job-name=dgp3b_LS_redo
#SBATCH --partition=malariamodelling
#SBATCH --array=1,3,4,5,6,7,8,28,32,37,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,67,68,69,70,71,72
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim/logs/%x_%A_%a.out
#SBATCH --error=/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim/logs/%x_%A_%a.err

set -e
PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"

source /etc/profile.d/modules.sh 2>/dev/null || true
module use /hpc/apps/easybuild/modules/all 2>/dev/null || true
module purge
module load R/4.5.2-gfbf-2025b
module load lattice/0.22-7-gfbf-2025b-R-4.5.2
module load Matrix/1.7-4-gfbf-2025b-R-4.5.2
module load R-research-stack/2026.05-gfbf-2025b-R-4.5.2

unset R_LIBS
export R_LIBS_USER=/hpc/home/hpcuser001/R/4.5.2-gfbf-2025b-rocky9
mkdir -p "$R_LIBS_USER"
export R_PROFILE_USER=/dev/null
export R_ENVIRON_USER=/dev/null

echo "Node: $(hostname)"
echo "Rep: $SLURM_ARRAY_TASK_ID | Sample: Large | Spatial: Strong"
echo "Start: $(date)"

cd "$PROJECT_DIR"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"

Rscript --vanilla 04_R/03_hpc_single_rep.r \
  --rep="$SLURM_ARRAY_TASK_ID" \
  --dgp=3 \
  --sample=Large \
  --spatial=Strong \
  --suffix=dgp3_boundary

echo "Finished: $(date)"
EOF

echo ""
echo "Both jobs submitted. Monitor with: squeue -u \$USER"