#!/bin/bash
#SBATCH --job-name=synth_gradient_srcremoved
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# The "sources removed" line of Supplementary Figure S2: the coordinate-based markers on every gradient cell,
# aligned to library 1's viral panel without its source sequences (degraded-reference tier "exact")
# plus the host, the condition of Figure 2's sources-removed bars. Cells are mirrored into $M with
# their reads and truth symlinked, so nothing under the original cells is written.
# Needs gradient.sh and degraded_reference.sh (for the panel).
#   sbatch slurm/synthetic/gradient_srcremoved.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
CHAIN0=$DATA_DIR/Synth_heldout_s2026_chain
PANEL=$DEGRADED_DIR/Synth_heldout_s2026/panels/panel_exact.fasta
HOST=$(lib 2026)/host.fna
M=$DATA_DIR/Synth_heldout_s2026_chain_srcremoved
G=$(res 2026)/gradient
[ -s "$PANEL" ] || die "missing $PANEL (run slurm/synthetic/degraded_reference.sh, or set DEGRADED_DIR)"
mkdir -p "$M"
ln -sfn "$CHAIN0/grid.tsv" "$M/grid.tsv"
awk -F'\t' 'NR>1{print $1}' "$CHAIN0/grid.tsv" | while read -r lbl; do
    mkdir -p "$M/$lbl"
    ln -sfn "$CHAIN0/$lbl/reads" "$M/$lbl/reads"
    ln -sfn "$CHAIN0/$lbl/truth" "$M/$lbl/truth"
done
[ -s "$M/ref_srcremoved_host.fa" ] || cat "$PANEL" "$HOST" > "$M/ref_srcremoved_host.fa"
# GRAD_OUT points at an empty directory, so the real gradient tables are never rescored here.
cd "$DUPLO_REPO"
CHAIN=$M COMBINED_REF=$M/ref_srcremoved_host.fa SKIP_REF_CHECK=1 GRAD_OUT=$M/unused \
    PARTS=index,gradient JOBS=2 THREADS=2 bash "$SYN/run_markdup_hostref.sh" || die "markdup failed"
# Score the markers only: --repo and --blat-results point nowhere, so Duplo and TELSVirus are skipped.
python3 "$SYN/score_gradient.py" --out-root "$M" --repo "$M/none" --blat-results "$M/none" \
    --setting moderate --out "$M/gradient_scores_srcremoved.tsv" || die "scoring failed"
# The moderate table plus the sources-removed rows under their own tool names (a new file; the
# moderate table is read, never written).
{ cat "$G/gradient_scores_moderate.tsv"
  awk -F'\t' 'BEGIN{OFS="\t"} NR>1 && $8 ~ / \(viral\+host\)$/ {sub(/ \(viral\+host\)$/, " (sources removed)", $8); print}' \
      "$M/gradient_scores_srcremoved.tsv"
} > "$G/gradient_scores_moderate_with_srcremoved.tsv"
cd "$SYN"
python3 plot_gradient_simple.py --scores "$G/gradient_scores_moderate_with_srcremoved.tsv" \
    --out "$G/gradient_pair_f1_s2026_srcremoved"
