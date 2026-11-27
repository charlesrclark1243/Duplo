#!/bin/bash
#SBATCH --job-name=serum_cons_vs_members_ed
#SBATCH --partition=hpg-default
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48gb
#SBATCH --time=0-06:00:00
#SBATCH --array=0-26
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Serum consensus check rescored with the simulated-data identity, one minus the normalized edit
# distance (1 - ED / sequence length; edlib infix alignment to MN073106.1), instead of BLAST
# identity (consensus_vs_members.sh). One array task per dilution point (3 replicates x 9).
# Per-cluster rows and per-point summaries go to results/consensus_vs_members_ed/; combine with
#   head -1 <first>_summary.tsv > summary.tsv; tail -qn +2 *_summary.tsv >> summary.tsv
#   sbatch -A <account> --qos <qos> --mail-user=<you> slurm/serum/consensus_vs_members_ed.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
APRS=(apr03 apr07 apr15); BCS=(bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09)
i=${SLURM_ARRAY_TASK_ID:-0}; apr=${APRS[$((i / 9))]}; bc=${BCS[$((i % 9))]}
REF=resources/MN073106.1.fna
OUT=results/consensus_vs_members_ed
d=results/titrations/$apr
mkdir -p "$OUT"
[ -s $d/${bc}_clusters.json ] || { log "no clusters for $apr $bc; skipping"; exit 0; }
T="${SLURM_CPUS_PER_TASK:-16}"
TMP=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/cvme.XXXX")
log "minimap2 $(minimap2 --version)  ref $REF  $apr $bc"
zcat $d/${bc}_dedup.fastq.gz | awk 'NR%4==1{split($1,a," "); k=(a[1]~/_cons[0-9]+$/)} k' > $TMP/cons.fq
minimap2 -ax map-ont --secondary=no -t "$T" $REF $TMP/cons.fq 2>/dev/null > $TMP/c.sam
minimap2 -ax map-ont --secondary=no -t "$T" $REF $d/${bc}_trimmed.fastq.gz 2>/dev/null > $TMP/m.sam
python3 experiments/haplotypes/consensus_vs_members_ed.py --ref $REF --members-sam $TMP/m.sam --cons-sam $TMP/c.sam \
    --clusters $d/${bc}_clusters.json --titration $apr --barcode $bc --threads "$T" \
    --per-cluster $OUT/${apr}_${bc}_per_cluster.tsv --summary $OUT/${apr}_${bc}_summary.tsv \
    || die "scoring failed for $apr $bc"
rm -rf "${TMP:?}"
log "done $apr $bc"
