#!/bin/bash
#SBATCH --job-name=synth_mixed_strands
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=96gb
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Reads from both strands (Supplementary Note S4, Table S10). Every synthetic read lies on the forward
# strand of its source; here a seeded random half of held-out library 1's reads is
# reverse-complemented (names and truth unchanged), then Duplo (moderate) and Picard MarkDuplicates,
# SAMtools markdup and FastDup on the complete reference are scored, and the both-ends grouping is
# scored on the same alignments. Output: results/mixed_strands/s2026/ (SCORES.tsv, both_ends.tsv).
#   sbatch slurm/synthetic/mixed_strands.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
SEED=2026
DS=$(lib $SEED)
OUT=$DUPLO_REPO/results/mixed_strands/s$SEED
[ -e "$OUT/SCORES.tsv" ] && die "$OUT/SCORES.tsv exists"
mkdir -p "$OUT/reads" "$OUT/markdup" "$OUT/dataset"
T=${SLURM_CPUS_PER_TASK:-10}
# A dataset directory the scorer can read: the original truth tables, the mixed reads.
for acc in acc090 acc095 acc099; do
    mkdir -p "$OUT/reads/$acc" "$OUT/dataset/$acc"
    [ -s "$OUT/reads/$acc/dedup.fq.gz" ] || python3 "$SYN/mix_strands.py" --in "$DS/$acc/dedup.fq.gz" \
        --out "$OUT/reads/$acc/dedup.fq.gz" --seed $SEED
    ln -sf "$DS/$acc/truth.tsv" "$OUT/dataset/$acc/truth.tsv"
    ln -sf "$OUT/reads/$acc/dedup.fq.gz" "$OUT/dataset/$acc/dedup.fq.gz"
done
cd "$DUPLO_REPO"
for acc in acc090 acc095 acc099; do
    CL="$OUT/duplo/mixed/${acc}_clusters.json"
    if [ ! -s "$CL" ]; then
        log "Duplo $acc"; t0=$(date +%s)
        snakemake --profile workflow/profiles/local --cores "$T" --config \
            reads="$OUT/reads" output="$OUT/duplo/" run_id=mixed \
            barcodes="$DUPLO_REPO/resources/test/RapidBarcode.fasta" crop_len=37 \
            length_tol=0.05 seq_jaccard_threshold=0.10 seq_edit_frac=0.30 endpoint_ani_threshold=0.70 \
            --nolock "$CL" > "$OUT/duplo_${acc}.log" 2>&1 || die "Duplo $acc failed"
        echo -e "$acc\t$(( $(date +%s) - t0 ))" >> "$OUT/duplo_seconds.tsv"
    fi
    log "align + mark $acc"
    THREADS=$T MARKDUP_TOOLS=picard,samtools,fastdup bash "$SYN/markdup.sh" \
        "$OUT/reads/$acc/dedup.fq.gz" "$OUT/markdup/$acc" "$DS/refs_combined.fa" all || die "markdup $acc failed"
    rm -f "${OUT:?}/markdup/${acc:?}".{picard,smdup,fastdup}.bam
done
log "scoring"
python3 "$SYN/score_full_1m.py" --dataset "$OUT/dataset" --markdup-dir "$OUT/markdup" \
    --duplo-dir "$OUT/duplo/mixed" \
    --exclude telsvirus,pbmarkdup,fastx,cdhitdup,seqkit,clumpify,triededup,dupaway \
    --tsv "$OUT/SCORES.tsv" | tee "$OUT/SCORES.txt" || die "score_full_1m.py failed"
for acc in acc090 acc095 acc099; do
    python3 "$SYN/both_ends_coord.py" --truth "$DS/$acc/truth.tsv" --bam "$OUT/markdup/$acc.sorted.bam" \
        --label "s$SEED $acc complete_mixed" --tsv "$OUT/both_ends.tsv"
done
log "done -> $OUT/SCORES.tsv, $OUT/both_ends.tsv"
