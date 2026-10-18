#!/bin/bash
#SBATCH --job-name=serum_consensus_vs_members
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=0-06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Real-data consensus check for the paper's serum section: every Duplo consensus (delta = 0.175 run)
# against the reads of its own cluster, both aligned to MN073106.1, at every dilution point
# (experiments/haplotypes/consensus_vs_members.py). Per-cluster rows and per-size-class summaries
# go to results/consensus_vs_members/.
#   sbatch slurm/serum/consensus_vs_members.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
REF=resources/MN073106.1.fna
OUT=results/consensus_vs_members
mkdir -p "$OUT"; rm -f "${OUT:?}/summary.tsv"
T="${SLURM_CPUS_PER_TASK:-8}"
TMP=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/cvm.XXXX")
echo "minimap2 $(minimap2 --version)  ref $REF  $(date '+%F %T')"
for apr in apr03 apr07 apr15; do for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
    d=results/titrations/$apr
    [ -s $d/${bc}_clusters.json ] || continue
    echo "=== $apr $bc $(date '+%T')"
    zcat $d/${bc}_dedup.fastq.gz | awk 'NR%4==1{split($1,a," "); k=(a[1]~/_cons[0-9]+$/)} k' > $TMP/cons.fq
    minimap2 -ax map-ont --secondary=no -t "$T" $REF $TMP/cons.fq 2>/dev/null > $TMP/c.sam
    minimap2 -ax map-ont --secondary=no -t "$T" $REF $d/${bc}_trimmed.fastq.gz 2>/dev/null > $TMP/m.sam
    python3 experiments/haplotypes/consensus_vs_members.py --members-sam $TMP/m.sam --cons-sam $TMP/c.sam \
        --clusters $d/${bc}_clusters.json --titration $apr --barcode $bc \
        --per-cluster $OUT/${apr}_${bc}_per_cluster.tsv --summary $OUT/summary.tsv \
        || echo "FAILED $apr $bc"
done; done
rm -rf "${TMP:?}"
echo "done $(date '+%F %T')"
