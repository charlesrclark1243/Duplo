#!/bin/bash
#SBATCH --job-name=synth_tied_majority
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Parents represented only through a tied majority (Results; Methods): a parent counts as represented
# when it is the majority parent of at least one output sequence, ties included; this counts those
# represented only through a tie. Duplo's clusters on the seven-strain PCR libraries (devider_hiv_*.sh,
# every parent) and on the three held-out libraries at every accuracy (full1m.sh's moderate run, the
# alignments of hostref_full.sh, on-target parents), with experiments/synthetic/tied_majority.py.
# Duplo clusters are the crop-0 runs used throughout the paper (2026-12-18; the seven-strain libraries
# are no longer in the paper). Output: results/review_checks/tied_majority.tsv (rewritten).
#   sbatch slurm/synthetic/tied_majority.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
OUT=results/review_checks
mkdir -p $OUT
rm -f "${OUT:?}/tied_majority.tsv"
for s in 2026 2027 2028; do
    for acc in acc090 acc095 acc099; do
        log "s$s $acc"
        python "$SYN/tied_majority.py" heldout --label "s$s,$acc" --out $OUT/tied_majority.tsv \
            --truth "$(lib "$s")/$acc/truth.tsv" \
            --clusters "$(res "$s")/crop0/full_1m_duplo/fullbench_moderate/${acc}_clusters.json" \
            --bam "$(res "$s")/markdup_hostref/$acc.sorted.bam"
    done
done
log "done -> $OUT/tied_majority.tsv"
