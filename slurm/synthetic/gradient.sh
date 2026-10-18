#!/bin/bash
#SBATCH --job-name=synth_gradient
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64gb
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Parent-similarity gradient on held-out library 1 (seed 2026; paper Section 2.2.2, Figure 3,
# Supplementary Note S2): 100-parent subsamples built by the banded chain walk at 14 floors
# (mean - 2.5 sd to mean + 4 sd), ten seeds each, every method at every setting.
# score_gradient.py reads Duplo's and TELSVirus's gradient outputs from fixed locations, so anything
# already there is moved aside first. Needs ani.sh 2026.
# Output: $DATA_DIR/Synth_heldout_s2026_chain/ (cells), results/heldout/s2026/gradient/ (scores).
#   sbatch slurm/synthetic/gradient.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
BASE=$(lib 2026); U8=$(ani 2026)/founder_ani_u8.npy; ANI_IDS=$(ani 2026)/founder_ani_matrix.tsv.ids
CHAIN=$DATA_DIR/Synth_heldout_s2026_chain; OUTDIR=$(res 2026)/gradient
export BASE U8 ANI_IDS CHAIN OUTDIR SNAKE_JOBS=1 MARKDUP_JOBS=1
[ -e "$CHAIN" ] && die "$CHAIN already exists"
[ -e "$OUTDIR" ] && die "$OUTDIR already exists"
move_aside "$(res 2026)/found_before/gradient_duplo" "$DUPLO_REPO/results/rampsim_synth"
move_aside "$(res 2026)/found_before/gradient_blat"  "$TELSVIRUS_REPO/results/rampsim_synth"
mkdir -p "$OUTDIR"
cd "$DUPLO_REPO"
bash "$SYN/run_gradient.sh" --setting all 2>&1 | tee "$OUTDIR/run_$(date +%Y%m%d_%H%M).log"
exit "${PIPESTATUS[0]}"
