#!/usr/bin/env bash
# Status of one SLURM job, for Snakemake's cluster-generic executor (cluster-generic-status-cmd):
# prints running, success or failed. Without it, a job SLURM ends itself (time limit, out of memory,
# node failure, cancellation) never reports back and Snakemake waits for it indefinitely.
# Usage: status.sh <jobid>   (sbatch --parsable may print "<jobid>;<cluster>")
jobid="${1%%;*}"
state=$(sacct -j "$jobid" -X -n -P -o State 2>/dev/null | head -1)
# A job submitted moments ago may not be in the accounting database yet.
[ -n "$state" ] || state=$(squeue -j "$jobid" -h -o %T 2>/dev/null | head -1)
state=${state%% *}                       # "CANCELLED by <uid>" -> "CANCELLED"
case "$state" in
    COMPLETED) echo success ;;
    ""|PENDING|CONFIGURING|RUNNING|COMPLETING|SUSPENDED|REQUEUED|REQUEUE_HOLD|REQUEUE_FED|RESIZING|SIGNALING|STAGE_OUT|STOPPED|SPECIAL_EXIT)
        echo running ;;
    *) echo failed ;;                    # FAILED, TIMEOUT, OUT_OF_MEMORY, NODE_FAIL, CANCELLED, BOOT_FAIL, DEADLINE, PREEMPTED
esac
