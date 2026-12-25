#!/bin/bash
#SBATCH --job-name=abl_partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=150gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Partitioning ablations (Supplementary Note S7) on one held-out library at the moderate
# setting: baseline (single linkage on the similarity graph, Leiden-CPM on the anchor graph), seq_leiden
# (Leiden-CPM on the similarity graph) and anchor_cc (single linkage on the anchor graph), at all three
# accuracies. Submit from this branch's checkout, whose binaries take --partition. The baseline
# should reproduce the moderate Duplo rows of the main benchmark (slurm/synthetic/full1m.sh).
# Output: results/ablations/Synth_heldout_s2026 for seed 2026, results/ablations_s<seed> otherwise
# (the paths the paper's runs used and the table generator reads).
#   sbatch slurm/ablations/partition.sh 2026      # also 2027, 2028
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
SEED="${1:?usage: sbatch slurm/ablations/partition.sh <seed>}"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
LIB=$DATA_DIR/Synth_heldout_s$SEED
case "$SEED" in 2026) OUT=$DUPLO_REPO/results/ablations/Synth_heldout_s2026 ;; *) OUT=$DUPLO_REPO/results/ablations_s$SEED ;; esac
# Crop-0 rerun (the paper's): CROP_LEN=0 ABL_OUT_ROOT=results/ablations_crop0 writes to $ABL_OUT_ROOT/s<seed>.
[ -n "${ABL_OUT_ROOT:-}" ] && OUT=$DUPLO_REPO/$ABL_OUT_ROOT/s$SEED
log "crop_len=${CROP_LEN:-37} out=$OUT"
log "ablations HEAD: $(git rev-parse HEAD); cpp/workflow clean: $(git diff --quiet HEAD -- cpp workflow && echo yes || echo NO)"
log "binary md5: $(md5sum < cpp/bin/duplo_similarity_cluster | cut -d' ' -f1)"
# Build the Snakemake conda environments once up front, so a failure shows here, not as nine
# failed runs.
mkdir -p "$OUT/reads/acc090"
ln -sf "$(readlink -f "$LIB/acc090/dedup.fq.gz")" "$OUT/reads/acc090/dedup.fq.gz"
snakemake --profile workflow/profiles/hpc --nolock --conda-create-envs-only \
    --config reads="$OUT/reads" output="$OUT/duplo/" run_id=baseline \
    -- "$OUT/duplo/baseline/acc090_clusters.json" || die "conda environment creation failed"
bash experiments/ablations/run_ablations.sh --dataset "$LIB" --outdir "$OUT" \
    --setting moderate --profile hpc
