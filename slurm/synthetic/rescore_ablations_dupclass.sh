#!/bin/bash
#SBATCH --job-name=rescore_abl_dupclass
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16gb
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Duplicate and pairwise classification for the crop-0 ablation and sensitivity runs (2026-12-14), the
# metrics of the paper, in place of the readwise columns they were first scored with. Nothing is rerun;
# score_ablations_dupclass.py rescores each run's <variant>/<acc>_clusters.json. Runs are read from the
# ablations worktree ($ABL_RESULTS, default ../Duplo-ablations/results); output, one TSV per run:
#   results/ablations_dupclass/partition_s<seed>.tsv        ablations_crop0/s<seed>        (Note S7)
#   results/ablations_dupclass/orient_forward_s<seed>.tsv   sensitivity_crop0/orient_forward_s<seed>
#   results/ablations_dupclass/orient_mixed_s<seed>.tsv     sensitivity_crop0/orient_mixed_s<seed>  (Note S4)
#   results/ablations_dupclass/{delta,delta_low,endpoint}_s2026.tsv                          (Note S8)
# Mixed-strand runs are scored against results/mixed_strands/s<seed>/dataset (same read names and truth).
# A run still in progress is scored as far as it has got; resubmit once it finishes.
#   sbatch slurm/synthetic/rescore_ablations_dupclass.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
A=${ABL_RESULTS:-$(dirname "$DUPLO_REPO")/Duplo-ablations/results}
O=$DUPLO_REPO/results/ablations_dupclass
SC=experiments/synthetic/score_ablations_dupclass.py
mkdir -p "$O"
activate "$BENCH_ENV"
log "Duplo $(git rev-parse --short HEAD); runs from $A"
rc=0
score() {  # <dataset> <run dir> <out name>
    [ -d "$2/duplo" ] || { log "missing $2"; rc=1; return; }
    python3 "$SC" --dataset "$1" --root "$2" --tsv "$O/$3.tsv" 2> "$O/$3.log" || { log "$3 FAILED"; rc=1; return; }
    log "$3: $(($(wc -l < "$O/$3.tsv") - 1)) rows"
}
for s in 2026 2027 2028; do
    L=$DATA_DIR/Synth_heldout_s$s; M=$DUPLO_REPO/results/mixed_strands/s$s/dataset
    score "$L" "$A/ablations_crop0/s$s" "partition_s$s"
    score "$L" "$A/sensitivity_crop0/orient_forward_s$s" "orient_forward_s$s"
    score "$M" "$A/sensitivity_crop0/orient_mixed_s$s" "orient_mixed_s$s"
done
for r in delta delta_low endpoint; do
    score "$DATA_DIR/Synth_heldout_s2026" "$A/sensitivity_crop0/${r}_s2026" "${r}_s2026"
done
log "exit $rc"
exit $rc
