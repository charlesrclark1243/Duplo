#!/bin/bash
#SBATCH --job-name=synth_hostref_gradient
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Coordinate-based markers on every gradient cell aligned to the complete reference (viral panel +
# host), then the gradient is rescored and redrawn with these rows (Supplementary Figure S2). Needs gradient.sh and
# hostref_full.sh 2026 (which builds the index).
#   sbatch slurm/synthetic/hostref_gradient.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
DATASET=$(lib 2026)
export DATASET COMBINED_REF=$DATASET/refs_combined.fa FULL_OUT; FULL_OUT=$(res 2026)/markdup_hostref
export CHAIN=$DATA_DIR/Synth_heldout_s2026_chain GRAD_OUT; GRAD_OUT=$(res 2026)/gradient
cd "$DUPLO_REPO"
PARTS=gradient,score JOBS=4 THREADS=3 bash "$SYN/run_markdup_hostref.sh"
