#!/bin/bash
#SBATCH --job-name=synth_chain_fullrange
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32gb
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Where can the banded chain walk still build 100-parent subsamples on held-out library 1
# (Supplementary Note S2)? The gradient's walk (seeds 0-9, band 0.1, nback 3, k 100) over every
# half-sigma floor in [0, 1] (--full-range); selection only, no reads extracted.
# Output: $DATA_DIR/Synth_heldout_s2026_chain_fullrange/grid.tsv.
#   sbatch slurm/synthetic/chain_fullrange.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
BASE=$(lib 2026); U8=$(ani 2026)/founder_ani_u8.npy; ANI_IDS=$(ani 2026)/founder_ani_matrix.tsv.ids
export BASE U8 ANI_IDS CHAIN=$DATA_DIR/Synth_heldout_s2026_chain_fullrange
cd "$SYN"
python3 sample_chain.py --seeds 0-9 --band 0.1 --nback 3 --k 100 --select-only --full-range
log done
