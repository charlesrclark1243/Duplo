#!/bin/bash
#SBATCH --job-name=runtime_prep_nested
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=16gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Runtime and memory benchmark, nested design, step 1: from the pool of all 26 serum libraries
# (results/runtime_bench_nested/pool/combined.fastq.gz, 20,943,608 reads), nested subsamples of
# 2^17 to 2^24 reads for one seed (each size contains every smaller one; nested_subsample.py).
# Output: $BENCH_DIR/reads/k{17..24}/bench/bench.fastq.gz and $BENCH_DIR/reads/counts.tsv.
#   BENCH_DIR=results/runtime_bench_nested/s2026 BENCH_SEED=2026 sbatch slurm/runtime/prep_nested.sh
# slurm/runtime/submit_nested.sh submits this for each seed together with the bench jobs.
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
B="${BENCH_DIR:?set BENCH_DIR}"; SEED="${BENCH_SEED:?set BENCH_SEED}"
POOL="${BENCH_POOL:-results/runtime_bench_nested/pool/combined.fastq.gz}"
N="${BENCH_POOL_N:-20943608}"
KS="${BENCH_KS:-17 18 19 20 21 22 23 24}"
mkdir -p "$B/reads"
log "seed $SEED: nested subsamples k=$KS of $POOL ($N reads) -> $B/reads"
python3 experiments/common/nested_subsample.py --in "$POOL" --n "$N" --seed "$SEED" --ks $KS \
    --outdir "$B/reads" > "$B/reads/counts.tsv.tmp" || die "nested_subsample.py failed"
mv "$B/reads/counts.tsv.tmp" "$B/reads/counts.tsv"
log "done: $(wc -l < "$B/reads/counts.tsv") subsamples"
