#!/bin/bash
#SBATCH --job-name=hap_rvhaplo_sizematched
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# RVHaplo on the size-matched arms (paper Section 5.8): exactly as slurm/haplotypes/rvhaplo.sh, but on
# each tool's reads subsampled to Duplo's counts (make_tool_subsamples.sh; tools picard_sub,
# samtools_sub, telsvirus_sub, pbmarkdup_sub) or on random subsamples of the input
# (make_subsamples.sh; subsample_s1-3), one job per arm over all 26 dilution points, two days.
# Output: results/haplotypes_final/<arm>_<rep>_<bc>/ and <arm>_<sel>_timing.tsv.
#   sbatch slurm/haplotypes/rvhaplo_sizematched.sh picard_sub all
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
TOOL="${1:?usage: sbatch slurm/haplotypes/rvhaplo_sizematched.sh <picard_sub|samtools_sub|telsvirus_sub|pbmarkdup_sub|subsample_s1|subsample_s2|subsample_s3> <apr03|apr07|apr15|all>}"
SEL="${2:?usage: sbatch slurm/haplotypes/rvhaplo_sizematched.sh <arm> <apr03|apr07|apr15|all>}"
cd "$DUPLO_REPO"
activate "$DUPLO_ENV"
reads_for() {  # <rep> <bc> -> this arm's reads
    case "$TOOL" in
        subsample_s1|subsample_s2|subsample_s3)
                   echo "results/titrations_subsample/seed${TOOL#subsample_s}/$1/$2_dedup.fastq.gz" ;;
        picard_sub|samtools_sub|telsvirus_sub|pbmarkdup_sub)
                   echo "results/titrations_toolsub/${TOOL%_sub}/$1/$2_dedup.fastq.gz" ;;
        *) echo "unknown arm $TOOL" >&2; return 1 ;;
    esac
}
case "$SEL" in all) REPS="apr03 apr07 apr15" ;; apr03|apr07|apr15) REPS="$SEL" ;; *) die "bad selection $SEL" ;; esac
OUT=results/haplotypes_final
mkdir -p $OUT
TIMING=$OUT/${TOOL}_${SEL}_timing.tsv
LIST=$(mktemp)
for REP in $REPS; do for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
    r=$(reads_for $REP $bc) || exit 1
    if [ -s "$r" ]; then printf '%s\t%s\t%s\t%s\n' $REP $bc "$r" "$(stat -c%s "$r")" >> "$LIST"
    elif [ "$REP$bc" != apr03bc07 ]; then echo "MISSING: $r"; fi   # replicate 1 has no bc07
done; done
sort -t$'\t' -k4,4n "$LIST" -o "$LIST"
log "job ${SLURM_JOB_ID:-local} on $(hostname)  arm=$TOOL  set=$SEL  samples=$(wc -l < "$LIST")"
printf 'tool\ttitration\tbarcode\tread_bytes\tstart\tend\tseconds\texit\n' > "$TIMING"
while IFS=$'\t' read -r REP bc reads bytes; do
    log "=== $TOOL $REP $bc ($bytes bytes)"
    t0=$(date +%s); s0=$(date '+%F %T')
    ./experiments/haplotypes/run_rvhaplo_perref.sh \
        --reads "$reads" \
        --ref resources/allvirusgenomes_poly-a_removed_hand_edit.fasta \
        --outdir $OUT/${TOOL}_${REP}_${bc} \
        --select-targets \
        --strain-db resources/strain_db.tsv \
        --host resources/hosts/Sus_Scrofa_ref_genome.fna.gz \
        --phase all --jobs 1 --threads "${SLURM_CPUS_PER_TASK:-32}" < /dev/null
    rc=$?
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $TOOL $REP $bc $bytes "$s0" "$(date '+%F %T')" $(( $(date +%s) - t0 )) $rc >> "$TIMING"
    [ $rc -eq 0 ] || echo "FAILED: ${TOOL}_${REP}_${bc} (exit $rc)"
done < "$LIST"
rm -f "${LIST:?}"
log "all samples done -> $TIMING"
