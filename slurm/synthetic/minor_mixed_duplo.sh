#!/bin/bash
#SBATCH --job-name=synth_minor_mixed_duplo
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Minor haplotypes on reads from both strands, Duplo side (Supplementary Note S11): Duplo at the
# moderate setting (as run_condition.sh) on the strand-mixed reads of minor_mixed_strands.sh, scored
# by score_minor and score_alleles against the strand-mixed input alignment. Run
# minor_mixed_strands.sh first. Output: results/minor_haplotypes/mixed_strands/runs/<condition>/summary_duplo.tsv.
#   sbatch --array=0-27%3 slurm/synthetic/minor_mixed_duplo.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
HERE=$SYN/minor_haplotypes
ROOT=$DUPLO_REPO/results/minor_haplotypes
mapfile -t CONDS < <(ls "$ROOT/runs" | sort)
COND=${CONDS[${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-27%3}]}
D=$ROOT/data/$COND
RUN=$ROOT/mixed_strands/runs/$COND
T=${SLURM_CPUS_PER_TASK:-8}
[ -s "$RUN/summary_duplo.tsv" ] && { log "$COND: already done"; exit 0; }
[ -s "$RUN/summary.tsv" ] || die "$COND: run minor_mixed_strands.sh first"
DIV=${COND#div}; DIV=${DIV%%_*}
PCT=${COND##*_minor}; FRAC=$(python3 -c "print($PCT/100)")
REF=$D/fragments.fa.ref.fa
cd "$DUPLO_REPO"
rm -f "${RUN:?}/summary_duplo.tsv.part"
for tag in acc090 acc095 acc099; do
    mkdir -p "$RUN/duplo_reads/$tag"; ln -sf "$RUN/reads/$tag.fq.gz" "$RUN/duplo_reads/$tag/dedup.fq.gz"
    CL="$RUN/duplo/$COND/${tag}_clusters.json"; OUTFQ="$RUN/duplo/$COND/${tag}_dedup.fastq.gz"
    if [ ! -s "$CL" ]; then
        log "Duplo $COND $tag (mixed strands)"; t0=$(date +%s)
        snakemake --profile workflow/profiles/local --cores "$T" --config \
            reads="$RUN/duplo_reads" output="$RUN/duplo/" run_id="$COND" \
            barcodes="$DUPLO_REPO/resources/test/RapidBarcode.fasta" crop_len=37 \
            length_tol=0.05 seq_jaccard_threshold=0.10 seq_edit_frac=0.30 endpoint_ani_threshold=0.70 \
            --nolock "$CL" "$OUTFQ" > "$RUN/duplo_${tag}.log" 2>&1 || die "Duplo $tag failed"
        echo -e "$COND\t$tag\t$(( $(date +%s) - t0 ))" >> "$RUN/duplo_seconds.tsv"
    fi
    BAM="$RUN/duplo/$COND/${tag}_dedup.sorted.bam"
    if [ ! -s "$BAM.bai" ]; then
        minimap2 -ax map-ont -t "$T" "$REF.map-ont.mmi" "$OUTFQ" 2>/dev/null \
            | samtools sort -@ "$T" -o "$BAM" - && samtools index "$BAM"
    fi
    label=$(printf '%s\t%s\t%s' "$DIV" "$FRAC" "$tag")
    python3 "$HERE/score_minor.py" --truth "$D/$tag/truth.tsv" --snps "$D/fragments.fa.snps.tsv" \
        --partition duplo --input "$CL" --label "$label" \
        --summary "$RUN/summary_duplo.tsv.part" --prefix "$RUN/$tag"
    python3 "$HERE/score_alleles.py" --truth "$D/$tag/truth.tsv" --snps "$D/fragments.fa.snps.tsv" \
        --input-bam "$RUN/coord/$tag.sorted.bam" --output-bam "$BAM" --partition duplo \
        --label "$label" --summary "$RUN/summary_duplo.tsv.part"
done
mv "$RUN/summary_duplo.tsv.part" "$RUN/summary_duplo.tsv"
log "$COND done"
