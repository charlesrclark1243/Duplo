#!/bin/bash
#SBATCH --job-name=hap_rvhaplo
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# RVHaplo on one tool's deduplicated serum reads (paper Sections 2.5 and 5.8, Table 3): identical
# settings for every tool, no size preflight, one four-day budget per job; a timeout is a result.
# run_rvhaplo_perref.sh: host removal, TELSVirus target selection against the full viral panel,
# alignment to each selected reference alone, RVHaplo (pinned fork, commit 50d4869). Nothing is
# cached, so every step is inside the timed job. Dilution points run in ascending read-file size, so
# a job that times out has finished as many as possible.
# Output: results/haplotypes_final/<tool>_<rep>_<bc>/ and <tool>_<rep>_timing.tsv.
#   sbatch slurm/haplotypes/rvhaplo.sh picard apr03     # tools: duplo telsvirus picard samtools pbmarkdup
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
TOOL="${1:?usage: sbatch slurm/haplotypes/rvhaplo.sh <duplo|telsvirus|picard|samtools|pbmarkdup> <apr03|apr07|apr15|all>}"
SEL="${2:?usage: sbatch slurm/haplotypes/rvhaplo.sh <tool> <apr03|apr07|apr15|all>}"
cd "$DUPLO_REPO"
activate "$DUPLO_ENV"
reads_for() {  # <rep> <bc> -> this tool's deduplicated reads
    local rep
    case "$1" in apr03) rep=rep1 ;; apr07) rep=rep2 ;; apr15) rep=rep3 ;; esac
    case "$TOOL" in
        duplo)     echo "results/titrations/$1/$2_dedup.fastq.gz" ;;
        telsvirus) echo "results/titrations/tls/$rep/$2_dedup.fastq.gz" ;;
        picard|samtools|pbmarkdup) echo "results/experiments/titrations/$1/$TOOL/$2_dedup.fastq.gz" ;;
        *) echo "unknown tool $TOOL" >&2; return 1 ;;
    esac
}
case "$SEL" in all) REPS="apr03 apr07 apr15" ;; apr03|apr07|apr15) REPS="$SEL" ;; *) die "bad selection $SEL" ;; esac
OUT=results/haplotypes_final
mkdir -p $OUT
TIMING=$OUT/${TOOL}_${SEL}_timing.tsv
# The work list (titration, barcode, reads, bytes), sorted by read-file size, ascending.
LIST=$(mktemp)
for REP in $REPS; do for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
    r=$(reads_for $REP $bc) || exit 1
    if [ -s "$r" ]; then printf '%s\t%s\t%s\t%s\n' $REP $bc "$r" "$(stat -c%s "$r")" >> "$LIST"
    elif [ "$REP$bc" != apr03bc07 ]; then echo "MISSING: $r"; fi   # replicate 1 has no bc07
done; done
sort -t$'\t' -k4,4n "$LIST" -o "$LIST"
log "job ${SLURM_JOB_ID:-local} on $(hostname)  tool=$TOOL  set=$SEL  samples=$(wc -l < "$LIST")"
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
