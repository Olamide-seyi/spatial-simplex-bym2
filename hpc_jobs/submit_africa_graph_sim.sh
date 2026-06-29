#!/bin/bash
# ==============================================================================
# FILE: hpc_jobs/submit_africa_graph_sim.sh
# PURPOSE: Submit SLURM array jobs for the Africa irregular-graph simulation.
#          Section 4.6 of the paper (supplementary validation on irregular 2D graph).
#
# SUBMITS: 3 scenarios × 100 reps = 300 independent jobs
# Each job: 4 CPUs | 8 GB RAM | ~90 min wall time (N=540, 4 chains × 2000 iter)
#
# USAGE (from project root on the login node):
#   bash hpc_jobs/submit_africa_graph_sim.sh
#
# MONITOR:
#   squeue -u $USER --name=ss_afg_dgp1,ss_afg_dgp3,ss_afg_hetero
#
# CHECK PROGRESS (count completed reps):
#   wc -l 05_results/simulation/africa_graph/africa_graph_scalar_dgp1.csv
#   wc -l 05_results/simulation/africa_graph/africa_graph_scalar_dgp3.csv
#   wc -l 05_results/simulation/africa_graph/africa_graph_scalar_hetero.csv
#   (each complete scenario = 200 lines of data + 1 header = 201 lines)
#
# RERUN FAILED REPS:
#   grep -v "^Scenario" 05_results/simulation/africa_graph/africa_graph_scalar_dgp1.csv | \
#     cut -d, -f3 | sort -n | uniq > completed_reps.txt
#   # Reps missing from completed_reps.txt need resubmission.
#   # The single-rep runner skips already-completed reps safely.
# ==============================================================================

PROJECT_DIR="/hpc/home/hpcuser001/project-malaria/PhD_Spatial_Simplex_pcprior_neutral_sim"
mkdir -p "$PROJECT_DIR/logs/africa_graph"

for SCENARIO in dgp1 dgp3 hetero; do

  JOBNAME="ss_afg_${SCENARIO}"

  # Wall time: extended to absorb node contention (chains take 60+ min when nodes
  # are oversubscribed). Concurrency capped at 20 (see --array below) to prevent
  # node05-gpu from being overrun.
  case "$SCENARIO" in
    dgp1)   TIMELIM="04:00:00" ;;
    dgp3)   TIMELIM="05:00:00" ;;
    hetero) TIMELIM="05:00:00" ;;
  esac

  sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=${JOBNAME}
#SBATCH --array=1-100%20
#SBATCH --partition=malariamodelling
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=${TIMELIM}
#SBATCH --output=${PROJECT_DIR}/logs/africa_graph/%x_%A_%a.out
#SBATCH --error=${PROJECT_DIR}/logs/africa_graph/%x_%A_%a.err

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

echo "Node:     \$(hostname)"
echo "Rep:      \$SLURM_ARRAY_TASK_ID"
echo "Scenario: ${SCENARIO}"
echo "Start:    \$(date)"

cd "${PROJECT_DIR}"
export OMP_NUM_THREADS="\$SLURM_CPUS_PER_TASK"
export PROJECT_DIR="${PROJECT_DIR}"

Rscript --vanilla 04_R/03_hpc_single_rep_africa_graph.r \
  --rep="\$SLURM_ARRAY_TASK_ID" \
  --scenario="${SCENARIO}"

echo "Finished: \$(date)"
EOF

  echo "Submitted: ${JOBNAME} (100 reps, wall=${TIMELIM})"
done

echo ""
echo "All Africa graph simulation jobs submitted (300 total)."
echo "Monitor with: squeue -u \$USER"
echo ""
echo "When complete, run locally to generate summary:"
echo "  Rscript -e \"source('04_R/03t_africa_graph_sim_core.r'); \\"
echo "    for (s in c('dgp1','dgp3','hetero')) summarise_africa_graph(s)\""
