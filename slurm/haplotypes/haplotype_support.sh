#!/bin/bash
#SBATCH --job-name=hap_haplotype_support
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Serum haplotypes on the fixed reference (Supplementary Table S31, Figure S11, Note S12; Discussion),
# once every fixed-reference run has finished (rvhaplo_fixedref.sh duplo, rvhaplo_fixedref_full.sh
# pre_dedup / picard / samtools):
#   1. fixedref_stability.py   haplotypes and variable sites per arm and point
#                              -> results/haplotypes_fixedref/stability_full.tsv
#   2. haplotype_support.py    are the haplotypes fragments, chimeras, or real? Span, baseline and
#                              linkage checks against the reads before deduplication, aligned here to
#                              MN073106.1 (four points at a time, alignments temporary)
#                              -> results/haplotypes_fixedref/haplotype_support.tsv
#   3. summarize_haplotype_support.py -> results/haplotypes_fixedref/haplotype_support_summary.tsv
# Draw the figure with experiments/haplotypes/plot_haplotypes_vs_predup.py (usage in its header).
#   sbatch slurm/haplotypes/haplotype_support.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
F=results/haplotypes_fixedref
log "1. stability"
[ -s $F/stability_full.tsv ] && cp $F/stability_full.tsv $F/stability_full.prev.tsv
python experiments/haplotypes/fixedref_stability.py --dir $F --arms pre_dedup,duplo,picard,samtools \
    --out $F/stability_full.tsv || die "fixedref_stability.py failed"

log "2. haplotype support"
OUT=$F/haplotype_support
rm -rf "${OUT:?}"; mkdir -p "$OUT"
one() {
    p=$1; rep=${p%_*}; bc=${p#*_}
    R=results/titrations/$rep/${bc}_trimmed.fastq.gz
    [ -s "$R" ] || return 0
    B=$OUT/$p.bam
    minimap2 -ax map-ont --secondary=no -t 4 resources/MN073106.1.fna "$R" 2>/dev/null \
        | samtools view -b -F 0x904 -q 1 - | samtools sort -@ 2 -o "$B" - && samtools index "$B"
    python experiments/haplotypes/haplotype_support.py --point "$p" --bam "$B" --max-reads 500000 --out "$OUT/$p.tsv"
    rm -f "${B:?}" "${B:?}.bai"
}
export -f one; export OUT
for rep in apr03 apr07 apr15; do for i in 1 2 3 4 5 6 7 8 9; do echo ${rep}_bc0$i; done; done | xargs -P 4 -I{} bash -c 'one {}'
f=$(ls "$OUT"/*.tsv | head -1); head -1 "$f" > $F/haplotype_support.tsv
for f in "$OUT"/*.tsv; do tail -n +2 "$f"; done >> $F/haplotype_support.tsv
log "rows: $(tail -n +2 $F/haplotype_support.tsv | wc -l)"

log "3. summary"
python experiments/haplotypes/summarize_haplotype_support.py --support $F/haplotype_support.tsv \
    --stability $F/stability_full.tsv --out $F/haplotype_support_summary.tsv || die "summary failed"
log "done"
