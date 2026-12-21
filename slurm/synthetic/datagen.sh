#!/bin/bash
#SBATCH --job-name=synth_datagen
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# One held-out synthetic library (Methods, Synthetic datasets; Supplementary Note S10): RAmpSim capture from the
# TELSVirus panel and the Sus scrofa host, PCR, and PBSIM3 at 90, 95 and 99% accuracy.
# experiments/synthetic/datagen/fetch_inputs.sh must have placed and md5-verified the inputs first.
# RAmpSim's fragment sampling cannot be seeded, so a rerun gives a different library; the libraries
# of the paper are archived as the datasets of record.
#   sbatch slurm/synthetic/datagen.sh 2026      # also 2027, 2028
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: sbatch slurm/synthetic/datagen.sh <seed>}"
MODULES="$MODULES rust/1.87.0"        # RAmpSim is cloned and built with cargo on first use
activate "$BENCH_ENV"
OUT=$(lib "$SEED")
[ -e "$OUT" ] && die "$OUT already exists; refusing to reuse it"
log "run_pipeline.sh SEED=$SEED -> $OUT (Duplo $(git -C "$DUPLO_REPO" rev-parse HEAD))"
SEED=$SEED OUT_BASE=$OUT THREADS=${SLURM_CPUS_PER_TASK:-16} bash "$SYN/datagen/run_pipeline.sh"
rc=$?
log "run_pipeline.sh exited $rc"
# run_pipeline.sh has no set -e, so check that every product exists before dependent jobs start.
ok=1
grep -qE "^seed: +$SEED " "$OUT/PROVENANCE.txt" || { log "ERROR: PROVENANCE seed is not $SEED"; ok=0; }
for a in acc090 acc095 acc099; do
    for f in dedup.fq.gz truth.tsv realized_accuracy.tsv; do
        [ -s "$OUT/$a/$f" ] || { log "ERROR: missing $OUT/$a/$f"; ok=0; }
    done
done
[ "$rc" = 0 ] && [ "$ok" = 1 ] || exit 1
cat "$OUT"/acc*/realized_accuracy.tsv
