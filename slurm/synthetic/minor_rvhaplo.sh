#!/bin/bash
#SBATCH --job-name=synth_minor_rvhaplo
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# RVHaplo against a known answer (main-text Section 2.2.6; Supplementary Note S11): the two-haplotype
# libraries hold exactly var0 and var1 at a known share with known substitution sites, so the
# haplotypes RVHaplo reconstructs can be scored (ground_truth_score.sh). One array task per
# (condition, accuracy, arm), 28 x 3 x 3 = 252; every arm is a full output on the strand-mixed reads:
#   pre_dedup  the reads before deduplication;  duplo  Duplo's output (minor_mixed_duplo.sh);
#   picard     the reads Picard MarkDuplicates kept (the reads minus minor_mixed_strands.sh's picard_dups).
# RVHaplo runs as on the serum series (run_rvhaplo_perref.sh, RVHaplo's defaults) against the major
# haplotype. Run minor_mixed_strands.sh and minor_mixed_duplo.sh first.
# Output: results/minor_haplotypes/rvhaplo/<arm>/<condition>_<acc>/ (timing.tsv in each).
#   sbatch --array=0-251 slurm/synthetic/minor_rvhaplo.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
MH=results/minor_haplotypes
mapfile -t CONDS < <(ls "$MH/mixed_strands/runs" | sort)
[ ${#CONDS[@]} -gt 0 ] || die "no conditions under $MH/mixed_strands/runs"
ACCS=(acc090 acc095 acc099); ARMS=(pre_dedup duplo picard)
i=${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-251}
C=${CONDS[$((i / 9))]}; ACC=${ACCS[$(((i / 3) % 3))]}; ARM=${ARMS[$((i % 3))]}
T=${SLURM_CPUS_PER_TASK:-8}
RD=$MH/mixed_strands/runs/$C
REF=$MH/data/$C/fragments.fa.ref.fa
OUT=$MH/rvhaplo/$ARM/${C}_${ACC}
mkdir -p "$OUT"
log "task $i: $C $ACC $ARM on $(hostname)"
[ -s "$REF" ] || die "missing $REF"
activate "$BENCH_ENV"
case "$ARM" in
    pre_dedup) in=$RD/reads/$ACC.fq.gz ;;
    duplo)     in=$RD/duplo/$C/${ACC}_dedup.fastq.gz ;;
    picard)
        in=$OUT/picard_kept.fq.gz
        if [ ! -s "$in" ]; then
            seqkit grep -v -f "$RD/coord/$ACC.picard_dups.txt" "$RD/reads/$ACC.fq.gz" -o "$in.tmp.gz" \
                && mv "$in.tmp.gz" "$in" || die "picard reads failed"
        fi ;;
esac
[ -s "$in" ] || die "missing $in"
log "reads: $in ($(zcat "$in" | awk 'END{print NR/4}'))"
t0=$(date +%s); s0=$(date '+%F %T')
./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$in" --ref "$REF" --outdir "$OUT" \
    --phase all --jobs 1 --threads "$T" < /dev/null
rc=$?
printf 'library\tacc\tarm\tstart\tend\tseconds\texit\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$C" "$ACC" "$ARM" "$s0" "$(date '+%F %T')" $(( $(date +%s) - t0 )) $rc > "$OUT/timing.tsv"
# run_rvhaplo_perref.sh exits 0 even when RVHaplo fails; show its status.
cat "$OUT"/runs/*.status 2>/dev/null
log "exit $rc"
exit $rc
