#!/bin/bash
# Slurm job array for the dry soil comparison: one run of campagne_sol_sec_comparaison per task.
#   tasks 1-15  : spatial study   (tau = 0.02, h = 1/4 ... 1/64)
#   tasks 16-27 : temporal study  (h = 1/16, tau = 0.1 ... 0.0125)
#   task 28     : L-scheme with L = sup theta' at h = 1/64
#   tasks 29-64 : Picard threshold (one step, tau = 0.5 ... 20, h = 1/8, 1/16, 1/32)
# Example: sbatch --array=1-64 run_cluster_slurm.sh
# Set the partition, account and MATLAB executable for your cluster.
#SBATCH --job-name=dry_soil
#SBATCH --partition=YOUR_PARTITION
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=logs/cmp_%A_%a.out
#SBATCH --error=logs/cmp_%A_%a.err
mkdir -p logs
IDX=${SLURM_ARRAY_TASK_ID}
echo "Job $SLURM_JOB_ID, task $IDX, start $(date)"
# Run MATLAB directly: reading its output through $(...) can hang, because
# MATLAB starts a helper service that keeps the output open.
matlab -nodisplay -nosplash -nodesktop \
  -r "try, campagne_sol_sec_comparaison($IDX); catch ME, disp(getReport(ME)); end; exit;" < /dev/null
echo "End of task $IDX (code $?): $(date)"
