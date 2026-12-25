#!/bin/bash
#SBATCH --job-name=abl_orientation
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=32gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Comparing reads in both orientations during similarity clustering (--both-orientations, an option
# of this branch only; dashing2 already sketches canonical k-mers, so only the edlib step changes).
# Held-out library 1, moderate setting, all three accuracies, on the forward-strand reads and on the
# strand-mixed reads of the main branch's slurm/synthetic/mixed_strands.sh. The baselines are linked,
# not rerun: the partition-ablation baseline (forward strand; reproduces the main benchmark) and the
# main pipeline's Duplo run on the strand-mixed reads. Partitions are scored; the consensus step does
# not orient reads and is not used.
# MAIN_REPO is the main-branch checkout that holds results/mixed_strands (default ../Duplo).
# Output: results/sensitivity/orient_{mixed,forward}_s2026/.
#   sbatch slurm/ablations/orientation.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
MAIN_REPO="${MAIN_REPO:-$WORKSPACE/Duplo}"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
log "host $(hostname)  CONDA_PREFIX=${CONDA_PREFIX:-unset}"
HELP=$("$DUPLO_REPO/cpp/bin/duplo_similarity_cluster" --help 2>&1); RC=$?
grep -q -- "--both-orientations" <<< "$HELP" || {
    echo "binary check failed (exit $RC):" >&2; echo "$HELP" | head -20 >&2
    ldd "$DUPLO_REPO/cpp/bin/duplo_similarity_cluster" >&2; exit 1; }
# Crop-0 rerun (the paper's): sbatch slurm/ablations/orientation.sh <seed>, with CROP_LEN=0
# ORIENT_OUT_ROOT=results/sensitivity_crop0 MIX_SUB=crop0/ FWD_BASELINE=results/ablations_crop0/s<seed>/duplo/baseline
SEED="${1:-2026}"
MIX=$MAIN_REPO/results/mixed_strands/s$SEED
OROOT=$DUPLO_REPO/${ORIENT_OUT_ROOT:-results/sensitivity}
FWD_BASE=$DUPLO_REPO/${FWD_BASELINE:-results/ablations/Synth_heldout_s2026/duplo/baseline}
log "seed=$SEED crop_len=${CROP_LEN:-37} mixed baseline=$MIX/${MIX_SUB:-}duplo/mixed forward baseline=$FWD_BASE out=$OROOT"
bash experiments/ablations/run_sensitivity.sh --dataset "$MIX/dataset" \
    --outdir "$OROOT/orient_mixed_s$SEED" --cores "${SLURM_CPUS_PER_TASK:-10}" \
    --baseline-from "$MIX/${MIX_SUB:-}duplo/mixed" \
    --run both_orient "both_orientations=true"
bash experiments/ablations/run_sensitivity.sh --dataset "$DATA_DIR/Synth_heldout_s$SEED" \
    --outdir "$OROOT/orient_forward_s$SEED" --cores "${SLURM_CPUS_PER_TASK:-10}" \
    --baseline-from "$FWD_BASE" \
    --run both_orient "both_orientations=true"
