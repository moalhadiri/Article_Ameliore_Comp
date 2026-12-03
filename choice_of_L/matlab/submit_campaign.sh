#!/bin/bash
# Submits the whole campaign: checks, then the 36 runs, then the summary.
# Usage:  HPC_PARTITIONS=your_partition ./submit_campaign.sh
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
PARTITIONS=${HPC_PARTITIONS:?set HPC_PARTITIONS to your Slurm partition(s)}
THROTTLE=${HPC_PARALLEL:-3}
[[ "$THROTTLE" =~ ^[1-9][0-9]*$ ]] || { echo 'HPC_PARALLEL must be a positive integer.' >&2; exit 2; }

submit() {
    local raw job
    raw=$(sbatch --parsable --partition="$PARTITIONS" --chdir="$PWD" \
        --kill-on-invalid-dep=yes "$@" run_cluster_slurm.sh)
    job=${raw%%;*}
    [[ "$job" =~ ^[0-9]+$ ]] || { echo "Unexpected Slurm job id: $raw" >&2; return 1; }
    printf '%s\n' "$job"
}

CHECK=$(submit --mem=4G --array=0 --job-name=choice_of_L_check \
    --export=ALL,HPC_MODE=check)
RUN_ID=$CHECK
echo "Campaign $RUN_ID | checks: $CHECK"
RUNS=$(submit --array="0-35%$THROTTLE" --dependency="afterok:$CHECK" \
    --export=ALL,HPC_MODE=run,HPC_RUN_ID="$RUN_ID")
echo "36 runs: $RUNS (at most $THROTTLE at a time)"
SUMMARY=$(submit --mem=4G --array=0 --job-name=choice_of_L_summary \
    --dependency="afterany:$RUNS" --export=ALL,HPC_MODE=summary,HPC_RUN_ID="$RUN_ID")
echo "Summary: $SUMMARY"
echo "Results: $PWD/results/campaign_$RUN_ID/"
