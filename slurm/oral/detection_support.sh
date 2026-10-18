#!/bin/bash
#SBATCH --job-name=oral_detection_support
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Virus detection under stricter criteria (Supplementary Table S28): Table 2 counts a virus as
# detected with one aligned read; this repeats the count at 5, 10 and 50 reads and with a panel
# accession covered over 80% or 20% of its length, from the oral alignments of rel_abundances.sh
# (no deduplicator is rerun). TOOLS picks the arms (default: the columns of Table S28).
# Output: results/experiments/oral/detection_support/detection_support.tsv.
#   sbatch slurm/oral/detection_support.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
TOOLS=${TOOLS:-pre_dedup,duplo,picard,samtools}
OUT=results/experiments/oral/detection_support
SDB=$TELSVIRUS_REPO/resources/test/strain_db.tsv
mkdir -p "$OUT"
for c in 80 20; do
    python3 experiments/common/abundance_profiles.py --results-dir results/experiments/oral --strain-db "$SDB" \
        --out-prefix "$OUT/oral_cov$c" --tools "$TOOLS" --min-cov "$c"
done
python3 experiments/common/detection_support.py \
    --prefix "$OUT/oral_cov80" --cov-label 80 --prefix "$OUT/oral_cov20" --cov-label 20 \
    --tools "${TOOLS#pre_dedup,}" --min-reads 1,5,10,50 --out "$OUT/detection_support.tsv"
