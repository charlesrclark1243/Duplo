#!/bin/bash
#SBATCH --job-name=synth_gradient_nn_identity
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16gb
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Identity of each DNA fragment's most similar relative in its similarity subset, original and extended
# band floors (Supplementary Note S2). Output: results/heldout/s2026/gradient_nn_identity.tsv.
#   sbatch slurm/synthetic/gradient_nn_identity.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
cd "$DUPLO_REPO"
python3 experiments/synthetic/gradient_nn_identity.py \
    --chains "$DATA_DIR/Synth_heldout_s2026_chain,$DATA_DIR/Synth_heldout_s2026_chain_ext" \
    --out results/heldout/s2026/gradient_nn_identity.tsv
log done
