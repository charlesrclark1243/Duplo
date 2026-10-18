#!/bin/bash
#SBATCH --job-name=hap_rvhaplo_fixedref
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# RVHaplo on one fixed reference, MN073106.1, for comparing haplotype abundance across the dilution
# series (paper Section 5.8): target selection can choose different accessions at different points,
# a fixed reference keeps haplotypes comparable. The reads are each arm's host-removed reads from its
# main run (rvhaplo.sh or rvhaplo_sizematched.sh), so host removal is identical. The single-sequence
# panel resources/MN073106.1.fna is used because dereplicating the full panel folds MN073106.1 into
# its identical twin MN073103.1. Everything else is run_rvhaplo_perref.sh at the main runs' settings.
# Resumable: a point recorded with exit 0 in <arm>_timing.tsv or <arm>_timing_resume.tsv is skipped,
# and run_rvhaplo_perref.sh continues an interrupted point from its .done markers. If the job times
# out, submit it again with the same arm.
# Output: results/haplotypes_fixedref/<arm>_<rep>_<bc>/.
#   sbatch slurm/haplotypes/rvhaplo_fixedref.sh duplo   # arms: duplo, picard_sub, samtools_sub, ...
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
ARM="${1:?usage: sbatch slurm/haplotypes/rvhaplo_fixedref.sh <arm>}"
cd "$DUPLO_REPO"
activate "$DUPLO_ENV"
SRC=results/haplotypes_final
OUT=results/haplotypes_fixedref
REF=resources/MN073106.1.fna
TARGETS=$OUT/targets_MN073106.1.txt
mkdir -p $OUT
[ -s $TARGETS ] || echo MN073106.1 > $TARGETS
FIRST=$OUT/${ARM}_timing.tsv
# The first job writes <arm>_timing.tsv; a resubmission appends to <arm>_timing_resume.tsv.
if [ -s "$FIRST" ]; then TIMING=$OUT/${ARM}_timing_resume.tsv; else TIMING=$FIRST; fi
[ -s "$TIMING" ] || printf 'arm\ttitration\tbarcode\tread_bytes\tstart\tend\tseconds\texit\n' > "$TIMING"
is_done() {  # <rep> <bc> -> 0 if an earlier job finished it with exit 0
    cat "$FIRST" "$OUT/${ARM}_timing_resume.tsv" 2>/dev/null | awk -F'\t' -v r="$1" -v b="$2" \
        '$2==r && $3==b && $8==0 {f=1} END {exit !f}'
}
LIST=$(mktemp)
for REP in apr03 apr07 apr15; do for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
    r=$SRC/${ARM}_${REP}_${bc}/selection/non_host.fastq.gz
    if [ -s "$r" ]; then
        is_done $REP $bc && continue
        printf '%s\t%s\t%s\t%s\n' $REP $bc "$r" "$(stat -c%s "$r")" >> "$LIST"
    elif [ "$REP$bc" != apr03bc07 ]; then echo "MISSING (main run did not reach it): $r"; fi
done; done
sort -t$'\t' -k4,4n "$LIST" -o "$LIST"
log "job ${SLURM_JOB_ID:-local} on $(hostname)  arm=$ARM  remaining=$(wc -l < "$LIST")"
while IFS=$'\t' read -r REP bc reads bytes; do
    log "=== $ARM $REP $bc ($bytes bytes)"
    t0=$(date +%s); s0=$(date '+%F %T')
    ./experiments/haplotypes/run_rvhaplo_perref.sh \
        --reads "$reads" \
        --ref $REF \
        --targets $TARGETS \
        --outdir $OUT/${ARM}_${REP}_${bc} \
        --phase all --jobs 1 --threads "${SLURM_CPUS_PER_TASK:-32}" < /dev/null
    rc=$?
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $ARM $REP $bc $bytes "$s0" "$(date '+%F %T')" $(( $(date +%s) - t0 )) $rc >> "$TIMING"
    [ $rc -eq 0 ] || echo "FAILED: ${ARM}_${REP}_${bc} (exit $rc)"
done < "$LIST"
rm -f "${LIST:?}"
log "all samples done -> $TIMING"
