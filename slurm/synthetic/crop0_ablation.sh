#!/bin/bash
#SBATCH --job-name=synth_crop0_ablation
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Crop ablation on the two-haplotype libraries (Results and Discussion; Supplementary Table S33).
# RVHaplo reported a site that is not a substitution site only on Duplo's output, always 30-37 bp
# from an end of the genome, where Duplo crops 37 bp from each end of a read without a barcode
# (crop_len). Duplo runs exactly as minor_mixed_duplo.sh on the same strand-mixed reads with
# crop_len=0 the only change (needs the trimmer of commit 327e28b, which accepts --crop 0), then
# RVHaplo exactly as minor_rvhaplo.sh's duplo arm. One array task per (condition, accuracy), 84.
# Duplo's intermediates stay in $TMPDIR (node-local where the cluster provides one). Kept:
#   results/minor_haplotypes/mixed_strands/runs/<condition>/duplo_crop0/<acc>_{clusters.json,dedup.fastq.gz,duplo.log}
#   results/minor_haplotypes/rvhaplo/duplo_crop0/<condition>_<acc>/
#   sbatch --array=0-83%3 slurm/synthetic/crop0_ablation.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
MH=results/minor_haplotypes
mapfile -t CONDS < <(ls "$MH/mixed_strands/runs" | sort)
[ ${#CONDS[@]} -gt 0 ] || die "no conditions under $MH/mixed_strands/runs"
ACCS=(acc090 acc095 acc099)
i=${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-83}
C=${CONDS[$((i / 3))]}; ACC=${ACCS[$((i % 3))]}
T=${SLURM_CPUS_PER_TASK:-8}
RD=$MH/mixed_strands/runs/$C
REF=$MH/data/$C/fragments.fa.ref.fa
KEEP=$RD/duplo_crop0
OUTFQ=$KEEP/${ACC}_dedup.fastq.gz
OUT=$MH/rvhaplo/duplo_crop0/${C}_${ACC}
log "task $i: $C $ACC on $(hostname)"
for f in "$RD/reads/$ACC.fq.gz" "$REF"; do [ -s "$f" ] || die "missing $f"; done
mkdir -p "$KEEP" "$OUT"
activate "$BENCH_ENV"
if [ ! -s "$OUTFQ" ]; then
    S=${TMPDIR:-$DUPLO_REPO/results/tmp}/crop0_${C}_${ACC}
    mkdir -p "$S/reads/$ACC"; ln -sf "$DUPLO_REPO/$RD/reads/$ACC.fq.gz" "$S/reads/$ACC/dedup.fq.gz"
    t0=$(date +%s)
    snakemake --profile workflow/profiles/local --cores "$T" --config \
        reads="$S/reads" output="$S/out/" run_id="$C" \
        barcodes="$DUPLO_REPO/resources/test/RapidBarcode.fasta" crop_len=0 \
        length_tol=0.05 seq_jaccard_threshold=0.10 seq_edit_frac=0.30 endpoint_ani_threshold=0.70 \
        --nolock "$S/out/$C/${ACC}_clusters.json" "$S/out/$C/${ACC}_dedup.fastq.gz" \
        > "$KEEP/${ACC}_duplo.log" 2>&1 || die "Duplo failed (see $KEEP/${ACC}_duplo.log)"
    echo -e "$C\t$ACC\t$(( $(date +%s) - t0 ))" >> "$KEEP/duplo_seconds.tsv"
    grep -m1 'crop length' "$S/out/$C/${ACC}_trimmed.log" || true
    cp "$S/out/$C/${ACC}_clusters.json" "$KEEP/" && cp "$S/out/$C/${ACC}_dedup.fastq.gz" "$OUTFQ.tmp" \
        && mv "$OUTFQ.tmp" "$OUTFQ" || die "copy back failed"
    rm -rf "${S:?}"
fi
log "reads: $OUTFQ ($(zcat "$OUTFQ" | awk 'END{print NR/4}'))"
t0=$(date +%s); s0=$(date '+%F %T')
./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$OUTFQ" --ref "$REF" --outdir "$OUT" \
    --phase all --jobs 1 --threads "$T" < /dev/null
rc=$?
printf 'library\tacc\tarm\tstart\tend\tseconds\texit\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$C" "$ACC" duplo_crop0 "$s0" "$(date '+%F %T')" $(( $(date +%s) - t0 )) $rc > "$OUT/timing.tsv"
cat "$OUT"/runs/*.status 2>/dev/null
log "exit $rc"
exit $rc
