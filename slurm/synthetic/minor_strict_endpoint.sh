#!/bin/bash
#SBATCH --job-name=synth_minor_strict_endpoint
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Minor haplotypes with a stricter endpoint filter (Supplementary Note S11): Duplo with
# endpoint_ani_threshold 0.75 and every other parameter at the moderate setting (as
# run_condition.sh), on the seven 25% mixtures (array index = divergence) at all three accuracies,
# scored by score_minor and score_alleles against the same input alignment as the default runs.
# Run minor_haplotypes.sh first. Output: results/minor_haplotypes/strict_endpoint/runs/<condition>/.
#   sbatch --array=0-6 slurm/synthetic/minor_strict_endpoint.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
HERE=$SYN/minor_haplotypes
ROOT=$DUPLO_REPO/results/minor_haplotypes
DIVS=(0.3 0.5 1 2 3 4 5)
DIV=${DIVS[${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-6}]}
COND=div${DIV}_minor25
D=$ROOT/data/$COND
BASE=$ROOT/runs/$COND
RUN=$ROOT/strict_endpoint/runs/$COND
T=${SLURM_CPUS_PER_TASK:-8}
[ -s "$RUN/summary.tsv" ] && { log "$COND: already done"; exit 0; }
mkdir -p "$RUN/reads"
REF=$D/fragments.fa.ref.fa
cd "$DUPLO_REPO"
rm -f "${RUN:?}/summary.tsv.part"
for tag in acc090 acc095 acc099; do
    mkdir -p "$RUN/reads/$tag"; ln -sf "$D/$tag/dedup.fq.gz" "$RUN/reads/$tag/dedup.fq.gz"
    CL="$RUN/duplo/$COND/${tag}_clusters.json"; OUTFQ="$RUN/duplo/$COND/${tag}_dedup.fastq.gz"
    if [ ! -s "$CL" ]; then
        log "Duplo phi_end 0.75 $COND $tag"; t0=$(date +%s)
        snakemake --profile workflow/profiles/local --cores "$T" --config \
            reads="$RUN/reads" output="$RUN/duplo/" run_id="$COND" \
            barcodes="$DUPLO_REPO/resources/test/RapidBarcode.fasta" crop_len=37 \
            length_tol=0.05 seq_jaccard_threshold=0.10 seq_edit_frac=0.30 endpoint_ani_threshold=0.75 \
            --nolock "$CL" "$OUTFQ" > "$RUN/duplo_${tag}.log" 2>&1 || die "Duplo $tag failed"
        echo -e "$COND\t$tag\t$(( $(date +%s) - t0 ))" >> "$RUN/duplo_seconds.tsv"
    fi
    BAM="$RUN/duplo/$COND/${tag}_dedup.sorted.bam"
    if [ ! -s "$BAM.bai" ]; then
        minimap2 -ax map-ont -t "$T" "$REF.map-ont.mmi" "$OUTFQ" 2>/dev/null \
            | samtools sort -@ "$T" -o "$BAM" - && samtools index "$BAM"
    fi
    label=$(printf '%s\t%s\t%s' "$DIV" 0.25 "$tag")
    python3 "$HERE/score_minor.py" --truth "$D/$tag/truth.tsv" --snps "$D/fragments.fa.snps.tsv" \
        --partition duplo --input "$CL" --label "$label" \
        --summary "$RUN/summary.tsv.part" --prefix "$RUN/$tag"
    python3 "$HERE/score_alleles.py" --truth "$D/$tag/truth.tsv" --snps "$D/fragments.fa.snps.tsv" \
        --input-bam "$BASE/coord/$tag.sorted.bam" --output-bam "$BAM" --partition duplo \
        --label "$label" --summary "$RUN/summary.tsv.part"
done
mv "$RUN/summary.tsv.part" "$RUN/summary.tsv"
log "$COND done"
