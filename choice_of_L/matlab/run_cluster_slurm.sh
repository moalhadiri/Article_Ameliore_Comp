#!/bin/bash
#SBATCH --job-name=choice_of_L
#SBATCH --partition=YOUR_PARTITION
##SBATCH --account=YOUR_ACCOUNT   (remove one # and set your account if needed)
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=500G
#SBATCH --array=0-35%3
#SBATCH --output=slurm-choice_of_L-%A_%a.out
#
# One Slurm task per run: task 9*(i-1)+j uses the i-th value of L and
#   j = 0..4 -> spatial study,  h = 1/4, 1/8, 1/16, 1/32, 1/64 (tau = 0.02)
#   j = 5..8 -> temporal study, tau = 0.1, 0.05, 0.025, 0.0125 (h = 1/32)
# The run h = 1/64 needs a large memory; the coarse runs need far less.
# HPC_MODE=check or HPC_MODE=summary runs the checks or collects the results.
# Set HPC_MATLAB if your MATLAB command is not called matlab.

set -u
cd "${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not set}" || exit 1
MODE=${HPC_MODE:-run}
case "$MODE" in
    run)
        TASK_ID=${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is not set}
        if [[ ! "$TASK_ID" =~ ^(0|[1-9][0-9]*)$ ]] || (( TASK_ID > 35 )); then
            echo "Error: the task index must lie between 0 and 35." >&2; exit 2
        fi
        export HPC_L_INDEX=$(( TASK_ID / 9 + 1 ))
        CASE=$(( TASK_ID % 9 ))
        if (( CASE < 5 )); then
            export HPC_CASE_INDEX=$(( CASE + 1 ))
            MATLAB_COMMAND="campaign_L('spatial')"
        else
            export HPC_CASE_INDEX=$(( CASE - 4 ))
            MATLAB_COMMAND="campaign_L('temporal')"
        fi
        ;;
    check|summary)
        MATLAB_COMMAND="campaign_L('$MODE')"
        ;;
    *) echo "Unknown HPC_MODE: $MODE" >&2; exit 2 ;;
esac
export HPC_RUN_ID=${HPC_RUN_ID:-${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:?SLURM_JOB_ID is not set}}}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

echo "Job ${SLURM_JOB_ID:-?} | task ${SLURM_ARRAY_TASK_ID:-none} | campaign $HPC_RUN_ID"
echo "L index ${HPC_L_INDEX:-none} | case ${HPC_CASE_INDEX:-none} | node $(hostname) | $(date)"
echo "Command: $MATLAB_COMMAND"

# MATLAB is started without a terminal; </dev/null avoids a hang at the
# license check on some clusters.
"${HPC_MATLAB:-matlab}" -singleCompThread -batch "$MATLAB_COMMAND" </dev/null
STATUS=$?
echo "MATLAB exit code: $STATUS | $(date)"
exit "$STATUS"
