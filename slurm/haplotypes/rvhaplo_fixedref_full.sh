#!/bin/bash
#SBATCH --job-name=hap_rvhaplo_fixedref_full
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=200gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Fixed-reference RVHaplo on each tool's FULL output (Supplementary Table S31, Figure S11, Note S12):
# every arm's full output against the reads before deduplication, as a reader would run haplotyping
# on what a deduplicator returns. Duplo's arm is rvhaplo_fixedref.sh duplo (already its full output).
# Arms: pre_dedup (Duplo's trimmed reads, results/titrations), picard, samtools (and pbmarkdup,
# telsvirus, not in the paper). Host-removed reads are the arm's full-size main run's
# (rvhaplo.sh: results/haplotypes_final/<arm>_<rep>_<bc>/selection/non_host.fastq.gz) where that
# exists; otherwise the same host removal as select_targets.sh runs here, in the rvhaplo environment.
# Then exactly rvhaplo_fixedref.sh: run_rvhaplo_perref.sh on MN073106.1 alone.
# Without <point>, every point of the replicate in turn, skipping points already finished (a .done
# marker with a status); a point that finished with no haplotype is kept, not rerun.
# Output: results/haplotypes_fixedref/<arm>_<rep>_<bc>/; timing results/haplotypes_fixedref/<arm>_full_timing/.
#   sbatch slurm/haplotypes/rvhaplo_fixedref_full.sh pre_dedup apr03         # also picard, samtools; apr07, apr15
#   sbatch slurm/haplotypes/rvhaplo_fixedref_full.sh picard apr15 bc04       # one point
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
ARM="${1:?usage: sbatch slurm/haplotypes/rvhaplo_fixedref_full.sh <arm> <apr03|apr07|apr15> [bcNN]}"
REP="${2:?usage: sbatch slurm/haplotypes/rvhaplo_fixedref_full.sh <arm> <apr03|apr07|apr15> [bcNN]}"
ONLY="${3:-}"
RVHAPLO_ENV="${RVHAPLO_ENV:-rvhaplo}"
case "$ARM" in pre_dedup|picard|samtools|pbmarkdup|telsvirus) ;; *) die "bad arm $ARM" ;; esac
case "$REP" in apr03) rep=rep1 ;; apr07) rep=rep2 ;; apr15) rep=rep3 ;; *) die "bad replicate $REP" ;; esac
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
T="${SLURM_CPUS_PER_TASK:-32}"
OUT=results/haplotypes_fixedref
TARGETS=$OUT/targets_MN073106.1.txt
TD=$OUT/${ARM}_full_timing
mkdir -p "$TD"
[ -s $TARGETS ] || echo MN073106.1 > $TARGETS

point() {   # <bc>: one dilution point; returns RVHaplo's exit status
    local bc=$1 in PT NONHOST D bytes t0 s0 rc
    case "$ARM" in
        pre_dedup)                 in=results/titrations/$REP/${bc}_trimmed.fastq.gz ;;
        picard|samtools|pbmarkdup) in=results/experiments/titrations/$REP/$ARM/${bc}_dedup.fastq.gz ;;
        telsvirus)                 in=results/titrations/tls/$rep/${bc}_dedup.fastq.gz ;;
    esac
    PT=$OUT/${ARM}_${REP}_${bc}
    mkdir -p "$PT"
    NONHOST=results/haplotypes_final/${ARM}_${REP}_${bc}/selection/non_host.fastq.gz
    if [ -s "$NONHOST" ]; then
        log "$bc: host-removed reads from the full-size main run: $NONHOST"
    else
        [ -s "$in" ] || { log "$bc: MISSING $in"; return 1; }
        NONHOST=$PT/host/non_host.fastq.gz
        if [ ! -s "$NONHOST" ]; then
            log "$bc: removing host reads from $in"
            D=$PT/host; mkdir -p "$D"
            (   # select_targets.sh's host removal, in its environment
                activate "$RVHAPLO_ENV"
                minimap2 --secondary=no -t "$T" -a resources/hosts/Sus_Scrofa_ref_genome.fna.gz "$in" 2>/dev/null \
                    | samtools view -Sb - | samtools sort -@ "$T" -o "$D/host_sorted.bam" - || exit 1
                samtools index "$D/host_sorted.bam"
                samtools view -h -F 2048 -b "$D/host_sorted.bam" | samtools idxstats - > "$D/host.idxstats"
                samtools view -h -f 4 -b "$D/host_sorted.bam" -o "$D/host_removed.bam"
                samtools fastq "$D/host_removed.bam" 2>/dev/null | bgzip -@ "$T" -c > "$NONHOST.tmp" \
                    && mv "$NONHOST.tmp" "$NONHOST" || exit 1
                rm -f "${D:?}/host_sorted.bam" "${D:?}/host_sorted.bam.bai" "${D:?}/host_removed.bam"
            ) || { log "$bc: host removal failed"; return 1; }
        fi
    fi
    activate "$DUPLO_ENV"
    bytes=$(stat -c%s "$NONHOST")
    t0=$(date +%s); s0=$(date '+%F %T')
    ./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$NONHOST" --ref resources/MN073106.1.fna \
        --targets $TARGETS --outdir "$PT" --phase all --jobs 1 --threads "$T" < /dev/null
    rc=$?
    printf 'arm\ttitration\tbarcode\tread_bytes\tstart\tend\tseconds\texit\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$ARM" "$REP" "$bc" "$bytes" "$s0" "$(date '+%F %T')" $(( $(date +%s) - t0 )) $rc > "$TD/${REP}_${bc}.tsv"
    # run_rvhaplo_perref.sh exits 0 even when RVHaplo fails; show it.
    grep -h failed "$PT"/runs/*.status 2>/dev/null && log "$bc: RVHaplo reported a failure (status above)"
    return $rc
}

failed=0
for bc in ${ONLY:-bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09}; do
    [ "$REP:$bc" = apr03:bc07 ] && continue          # replicate 1 has no bc07
    PT=$OUT/${ARM}_${REP}_${bc}
    if [ -f "$PT/runs/MN073106.1.done" ]; then
        if [ -s "$PT/runs/MN073106.1.status" ]; then log "skip finished $ARM $REP $bc: $(cat "$PT/runs/MN073106.1.status")"
        else log "ERROR: done marker without status: $PT"; failed=1; fi
        continue
    fi
    log "=== $ARM $REP $bc"
    if point "$bc" && [ -f "$PT/runs/MN073106.1.done" ] && [ -s "$PT/runs/MN073106.1.status" ]; then
        log "finished $ARM $REP $bc: $(cat "$PT/runs/MN073106.1.status")"
    else
        log "INCOMPLETE $ARM $REP $bc"; failed=1
    fi
done
log "$ARM $REP done, incomplete=$failed"
exit $failed
