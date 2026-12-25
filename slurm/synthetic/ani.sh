#!/bin/bash
#SBATCH --job-name=synth_ani
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=96gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Pairwise parent identity (one minus edit distance over the longer length, no edit-distance ceiling) of
# one held-out library, for the similarity subsets and the merge diagnostics: parent_ani -M, then build_u8_matrix.py.
# Output: $DATA_DIR/Synth_heldout_s<seed>_ani/founder_ani_{matrix.tsv,matrix.tsv.ids,u8.npy}.
#   sbatch slurm/synthetic/ani.sh 2026          # also 2027, 2028
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: sbatch slurm/synthetic/ani.sh <seed>}"
activate "$BENCH_ENV"
BASE=$(lib "$SEED"); OUT=$(ani "$SEED")
[ -e "$OUT/founder_ani_u8.npy" ] && die "$OUT already has a u8 matrix"
mkdir -p "$OUT"
[ -x "$SYN/datagen/parent_ani" ] || make -C "$SYN/datagen" || die "could not build parent_ani"
log "parent_ani -M -> $OUT/founder_ani_matrix.tsv"
( cd "$OUT" && "$SYN/datagen/parent_ani" -f "$BASE/founders.fa" -t "$BASE/founders.tsv" \
    -p "${SLURM_CPUS_PER_TASK:-32}" -o founder_ani -M "$OUT/founder_ani_matrix.tsv" ) || die "parent_ani failed"
log "build_u8_matrix.py -> $OUT/founder_ani_u8.npy"
# build_u8_matrix.py reads and writes the directory named by DATA_DIR.
DATA_DIR="$OUT" python3 "$SYN/datagen/build_u8_matrix.py" || die "build_u8_matrix.py failed"
[ -s "$OUT/founder_ani_u8.npy" ] && [ -s "$OUT/founder_ani_matrix.tsv.ids" ] || die "matrix not written"
log done
