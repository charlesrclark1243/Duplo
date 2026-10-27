#!/bin/bash
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
OUT=results/experiments/titrations/uncapped_telsvirus_bcfix
mkdir -p "$OUT"
for s in "${1:?}"; do
    case $s in apr03) rep=rep1 ;; apr07) rep=rep2 ;; apr15) rep=rep3 ;; esac
    for r in results/titrations/tls/$rep/bc0?_dedup.fastq.gz; do
        bc=$(basename "$r" _dedup.fastq.gz)
        mkdir -p "$OUT/$s"
        ./experiments/common/viral_targets.sh --reads "$r" \
            --viral-genomes resources/MN073106.1.fna \
            --strain-db resources/strain_db.tsv \
            --outdir "$OUT/$s" --prefix "blat_$bc" \
            --threads "${SLURM_CPUS_PER_TASK:-8}" --sftclp-cutoff 1.00 \
            --pileup-max-depth 0 \
            > "$OUT/$s/blat_${bc}_targets.log" 2>&1 \
            || { echo "FAILED $s $bc"; exit 1; }
    done
done
