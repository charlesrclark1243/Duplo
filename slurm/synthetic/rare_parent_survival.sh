#!/bin/bash
#SBATCH --job-name=synth_rare_parent_survival
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Parent survival on the three held-out libraries at the default setting (Supplementary Methods, Merge diagnostics;
# Supplementary Note S6): is each on-target parent represented in the output or absorbed into
# another molecule's group, for Duplo and for the coordinate-based grouping, tabulated by family size
# and by the identity and abundance ratio of its nearest more abundant neighbor.
# Output: results/rare_parent/ (summary.tsv, s<seed>_parents.tsv).
#   sbatch slurm/synthetic/rare_parent_survival.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
cd "$DUPLO_REPO"
# Crop-0 rerun (the paper's): DUPLO_SUBDIR=crop0/ RP_OUT=results/rare_parent_crop0
OUT=${RP_OUT:-results/rare_parent}
mkdir -p "$OUT"
rm -f "${OUT:?}/summary.tsv" "${OUT:?}"/s20*_parents.tsv
# A failed run is logged and the rest still run; the job then exits nonzero so sacct shows FAILED.
failed=()
for P in duplo coord; do for L in s2026 s2027 s2028; do
    python3 experiments/synthetic/rare_parent_survival.py --lib "$L" --accs acc090,acc095,acc099 \
        --out "$OUT" --partition "$P" --duplo-subdir "${DUPLO_SUBDIR:-}" || { log "FAILED $P $L"; failed+=("$P $L"); }
done; done
[ ${#failed[@]} -eq 0 ] || die "failed runs: ${failed[*]}"
log done
