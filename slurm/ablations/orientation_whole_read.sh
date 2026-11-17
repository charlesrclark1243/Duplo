#!/bin/bash
#SBATCH --job-name=abl_orient_whole
#SBATCH --account=boucher
#SBATCH --qos=boucher-b
#SBATCH --partition=hpg-default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64gb
#SBATCH --time=4-00:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Whole-read orientation (ablation, 2026-11-17). orientation.sh showed that comparing reads in both
# orientations in similarity clustering (--both-orientations) keeps 80% of the copy pairs of two-strand
# families together, but the endpoint filter then splits 28% of them, because it orients each read by its
# 30 bp anchors (Supplementary Note S4). This run adds --orient-whole-read (anchor_orient_whole_read=true):
# each clustered read is oriented by whole-read edit distance to its cluster's reference read before its
# anchors are cut. Held-out dataset 1, moderate setting, all three accuracies, crop_len=37 as in
# orientation.sh. Runs:
#   both_orient        both_orientations=true                                 (linked from orientation.sh)
#   both_orient_whole  both_orientations=true anchor_orient_whole_read=true   (new)
# The baseline (default Duplo) is linked as in orientation.sh. Partitions are scored; the consensus step
# does not orient reads and is not used.
#   sbatch slurm/ablations/orientation_whole_read.sh mixed      # strand-mixed reads
#   sbatch slurm/ablations/orientation_whole_read.sh forward    # forward-strand reads (no-harm check)
# Output: results/sensitivity/orient_whole_{mixed,forward}_s2026/
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
MAIN_REPO="${MAIN_REPO:-$WORKSPACE/Duplo}"
SET="${1:?usage: sbatch slurm/ablations/orientation_whole_read.sh mixed|forward}"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$DUPLO_ENV"
# This branch's Makefile builds with -march=native: rebuild on the compute node so the binaries match it.
make -C cpp -B > "logs/orient_whole_build_${SLURM_JOB_ID:-local}.log" 2>&1 || die "build failed"
activate "$BENCH_ENV"
log "host $(hostname); $(git rev-parse --short HEAD) ($(git branch --show-current)) + uncommitted --orient-whole-read"
"$DUPLO_REPO/cpp/bin/duplo_assemble_final_clusters" --help 2>&1 | grep -q -- "--orient-whole-read" || die "binary lacks --orient-whole-read"
"$DUPLO_REPO/cpp/bin/duplo_similarity_cluster" --help 2>&1 | grep -q -- "--both-orientations" || die "binary lacks --both-orientations"
case "$SET" in
    mixed)   DS=$MAIN_REPO/results/mixed_strands/s2026/dataset; BASE=$MAIN_REPO/results/mixed_strands/s2026/duplo/mixed
             PREV=$DUPLO_REPO/results/sensitivity/orient_mixed_s2026/duplo/both_orient ;;
    forward) DS=$DATA_DIR/Synth_heldout_s2026; BASE=$DUPLO_REPO/results/ablations/Synth_heldout_s2026/duplo/baseline
             PREV=$DUPLO_REPO/results/sensitivity/orient_forward_s2026/duplo/both_orient ;;
    *) die "SET must be mixed or forward" ;;
esac
OUT=$DUPLO_REPO/results/sensitivity/orient_whole_${SET}_s2026
mkdir -p "$OUT/duplo"
[ -e "$OUT/duplo/both_orient" ] || ln -s "$(readlink -f "$PREV")" "$OUT/duplo/both_orient"
bash experiments/ablations/run_sensitivity.sh --dataset "$DS" --outdir "$OUT" --cores "${SLURM_CPUS_PER_TASK:-32}" \
    --baseline-from "$BASE" \
    --run both_orient "both_orientations=true" \
    --run both_orient_whole "both_orientations=true anchor_orient_whole_read=true"
grep -h "Anchor emission" "$OUT"/duplo/both_orient_whole/snakemake_logs/*emit_anchors*.log 2>/dev/null
log "done"
