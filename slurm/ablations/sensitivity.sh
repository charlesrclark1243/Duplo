#!/bin/bash
#SBATCH --job-name=abl_sensitivity
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=96gb
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# One parameter at a time (Supplementary Note S8): Duplo on held-out library 1 (enrich-viral-1,
# the library with the most near-identical parents) at all three accuracies, with a single parameter
# changed and everything else at the moderate setting. The sweep picks the parameter:
#   delta       seq_edit_frac 0.20, 0.25, 0.35, 0.40
#   delta_low   seq_edit_frac 0.15, 0.175
#   endpoint    endpoint_ani_threshold 0.60, 0.65, 0.75, 0.80
#   bins_reps   seq_max_bin_size 20,000 and 80,000; k_reps 4 and 16 (not in the paper; k_reps is an
#               option of this branch only); runs its own baseline first so run times are comparable, then counts
#               split duplicate families for every run
# The other sweeps link the default (moderate) clusters of slurm/ablations/partition.sh 2026, which
# must have run. Output: results/sensitivity/<sweep>_s2026/ (SCORES.tsv, timing.tsv).
#   sbatch slurm/ablations/sensitivity.sh delta
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
SWEEP="${1:?usage: sbatch slurm/ablations/sensitivity.sh <delta|delta_low|endpoint|bins_reps>}"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
LIB=$DATA_DIR/Synth_heldout_s2026
OUT=$DUPLO_REPO/results/sensitivity/${SWEEP}_s2026
BASE=(--baseline-from "$DUPLO_REPO/results/ablations/Synth_heldout_s2026/duplo/baseline")
# Crop-0 rerun (the paper's): CROP_LEN=0 SENS_OUT_ROOT=results/sensitivity_crop0 ABL_BASELINE=results/ablations_crop0/s2026/duplo/baseline
[ -n "${SENS_OUT_ROOT:-}" ] && OUT=$DUPLO_REPO/$SENS_OUT_ROOT/${SWEEP}_s2026
[ -n "${ABL_BASELINE:-}" ] && BASE=(--baseline-from "$DUPLO_REPO/$ABL_BASELINE")
log "crop_len=${CROP_LEN:-37} out=$OUT baseline=${BASE[*]}"
case "$SWEEP" in
    delta)     RUNS=(--run d020 "seq_edit_frac=0.20" --run d025 "seq_edit_frac=0.25"
                     --run d035 "seq_edit_frac=0.35" --run d040 "seq_edit_frac=0.40") ;;
    delta_low) RUNS=(--run d015 "seq_edit_frac=0.15" --run d0175 "seq_edit_frac=0.175") ;;
    endpoint)  RUNS=(--run e060 "endpoint_ani_threshold=0.60" --run e065 "endpoint_ani_threshold=0.65"
                     --run e075 "endpoint_ani_threshold=0.75" --run e080 "endpoint_ani_threshold=0.80") ;;
    bins_reps) BASE=()
               RUNS=(--run baseline ""
                     --run bin20k "seq_max_bin_size=20000" --run bin80k "seq_max_bin_size=80000"
                     --run k4 "k_reps=4" --run k16 "k_reps=16") ;;
    *) die "unknown sweep $SWEEP" ;;
esac
bash experiments/ablations/run_sensitivity.sh --dataset "$LIB" --outdir "$OUT" \
    --cores "${SLURM_CPUS_PER_TASK:-10}" "${BASE[@]}" "${RUNS[@]}"
if [ "$SWEEP" = bins_reps ]; then
    # Split duplicate families for every run (Duplo partitions only).
    python3 experiments/synthetic/split_families.py --libs s2026 --partitions none \
        --clusters "baseline=$OUT/duplo/baseline,bin20k=$OUT/duplo/bin20k,bin80k=$OUT/duplo/bin80k,k4=$OUT/duplo/k4,k16=$OUT/duplo/k16" \
        --out "$OUT/split_families.tsv"
fi
log done
