#!/bin/bash
#SBATCH --job-name=serum_titrations
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Every serum arm through the same downstream chain (Methods, Serum dilution series): Picard MarkDuplicates,
# SAMtools markdup and pbmarkdup on Duplo's preprocessed reads, then host removal, alignment to the
# PRRSV panel, and genome fraction and mean depth of MN073106.1 with TELSVirus's target scoring
# (soft-clip cutoff 1.0, samtools mpileup's default depth cap of 8,000). Results are cached per
# dilution point, so a rerun only recomputes what is missing.
# Run after slurm/serum/duplo.sh and slurm/serum/telsvirus.sh for all three replicates.
# Output: results/experiments/titrations/ (metrics_long.tsv, targets/, coverage profiles).
#   sbatch slurm/serum/titrations.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
grep -q '^PILEUP_MAX_DEPTH=8000$' experiments/common/viral_targets.sh \
    || die "experiments/common/viral_targets.sh is not capped at 8000"
apr=${1:?usage: titrations_replicate.sh apr03|apr07|apr15}
case "$apr" in apr03) rep=rep1;; apr07) rep=rep2;; apr15) rep=rep3;; *) die "invalid replicate";; esac
export TITRATION=$apr
BASE=results/experiments/titrations
STAGE=$BASE/tls_bcfix_replicates/$apr
mkdir -p "$STAGE/scoring/targets" "$BASE/targets/$apr"
# Only this replicate's cached files are shared. Summaries remain isolated.
ln -sfn "$DUPLO_REPO/$BASE/$apr" "$STAGE/scoring/$apr"
ln -sfn "$DUPLO_REPO/$BASE/targets/$apr" "$STAGE/scoring/targets/$apr"
expected=9; [ "$apr" = apr03 ] && expected=8
for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
    [ "$apr/$bc" = apr03/bc07 ] && continue
    [ -s "results/titrations/tls/$rep/${bc}_dedup.fastq.gz" ] || die "missing completed input $rep/$bc"
done
./experiments/titrations/run_titrations.sh \
 --duplo-dir "results/titrations/$apr" --blat-reads "$apr=results/titrations/tls/$rep" \
 --host-genome resources/hosts/Sus_Scrofa_ref_genome.fna.gz \
 --viral-genomes resources/all_prrsv.genomes.fna --strain-db resources/strain_db.tsv \
 --target-stats --targets-panel resources/MN073106.1.fna --sftclp-cutoff 1.00 \
 --outdir "$STAGE/scoring" --threads "${SLURM_CPUS_PER_TASK:-8}" --tools blat
for mode in read_metrics read_metrics_split; do
 OUT="$STAGE/$mode" ARMS=telsvirus bash slurm/serum/read_metrics_replicate.sh
done
OUT="$STAGE/quality_filter" bash slurm/serum/quality_filter_replicate.sh
# Reuse the established TELSVirus-only uncapped job with a replicate-local loop.
bash slurm/serum/telsvirus_uncapped_replicate.sh "$apr"
python3 - "$STAGE" "$expected" <<'CHECK'
import csv, sys
from pathlib import Path
p=Path(sys.argv[1]); expected=int(sys.argv[2])
for mode in ('read_metrics','read_metrics_split'):
    with (p/mode/'read_metrics.tsv').open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    assert len(rows)==expected, (mode,len(rows),expected)
with (p/'quality_filter/quality_filter.tsv').open() as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
assert len(rows)==4*expected, ('quality_filter',len(rows),expected)
with (p/'scoring/metrics_long.tsv').open() as f:
    rows=[r for r in csv.DictReader(f,delimiter='\t') if r['Tool']=='blat']
assert len(rows)==expected, ('scoring',len(rows),expected)
CHECK
touch "$STAGE/complete"
