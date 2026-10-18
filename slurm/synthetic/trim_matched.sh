#!/bin/bash
#SBATCH --job-name=synth_trim_matched
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48gb
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Matched trimming (Supplementary Note S3): Picard MarkDuplicates, SAMtools markdup and FastDup rerun
# on Duplo's own trimmed reads (37 bp cropped from each end) of one held-out library, aligned to the
# same complete reference as hostref_full.sh and scored the same way.
# Output: results/heldout/s<seed>/markdup_trimmed/SCORES_trimmed.tsv. Needs full1m.sh first.
#   sbatch --array=2026-2028 slurm/synthetic/trim_matched.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED=${SLURM_ARRAY_TASK_ID:?run as an array over the seed: --array=2026-2028}
activate "$BENCH_ENV"
DATASET=$(lib "$SEED")
REF=$DATASET/refs_combined.fa
TRIM=$(res "$SEED")/full_1m_duplo/fullbench_moderate
OUT=$(res "$SEED")/markdup_trimmed
[ -e "$OUT/SCORES_trimmed.tsv" ] && die "$OUT/SCORES_trimmed.tsv already exists"
[ -f "$REF.map-ont.mmi" ] || die "no index $REF.map-ont.mmi (run hostref_full.sh first)"
mkdir -p "$OUT"
cd "$DUPLO_REPO"
for acc in acc090 acc095 acc099; do
    log "$acc: align + mark ($TRIM/${acc}_trimmed.fastq.gz)"
    THREADS=${SLURM_CPUS_PER_TASK:-4} MARKDUP_TOOLS=picard,samtools,fastdup \
        bash "$SYN/markdup.sh" "$TRIM/${acc}_trimmed.fastq.gz" "$OUT/$acc" "$REF" all || die "$acc failed"
    # marked BAMs are not needed once the duplicate lists are written
    rm -f "${OUT:?}/${acc:?}.picard.bam" "${OUT:?}/${acc:?}.smdup.bam" "${OUT:?}/${acc:?}.fastdup.bam"
done
log "scoring"
python3 "$SYN/score_full_1m.py" --dataset "$DATASET" --markdup-dir "$OUT" \
    --duplo-dir /dev/null \
    --exclude duplo,telsvirus,pbmarkdup,fastx,cdhitdup,seqkit,clumpify,triededup,dupaway \
    --tsv "$OUT/SCORES_trimmed.tsv" | tee "$OUT/SCORES_trimmed.txt"
log done
