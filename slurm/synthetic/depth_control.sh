#!/bin/bash
#SBATCH --job-name=synth_depth_control
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Depth control for the known-answer haplotype tests (main-text Section 2.2.6; Supplementary Tables
# S32-S33): does Duplo's advantage over Picard MarkDuplicates come from deduplication or only from
# depth? Two arms per library, each a seeded random subsample (seed 1) of a full output:
#   raw_at_duplo     the reads before deduplication, at the size of Duplo's output
#   duplo_at_picard  Duplo's output, at the size of the reads Picard MarkDuplicates kept
# then RVHaplo exactly as for the full outputs (run_rvhaplo_perref.sh, RVHaplo's defaults).
# One array task per (library, arm), 186 in all:
#   0-167    two-haplotype libraries (condition x accuracy x arm; minor_rvhaplo.sh's inputs), against
#            the major haplotype -> results/minor_haplotypes/rvhaplo/<arm>/<condition>_<acc>/
#   168-185  seven-strain PCR libraries (devider_hiv_rvhaplo.sh's inputs), against OR483991.1
#            -> results/devider_hiv7/<condition>/rvhaplo/<arm>/
# Run minor_rvhaplo.sh (its picard arm writes picard_kept.fq.gz) and devider_hiv_prepare.sh first.
#   sbatch --array=0-185%6 slurm/synthetic/depth_control.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
MH=results/minor_haplotypes
mapfile -t CONDS < <(ls "$MH/mixed_strands/runs" | sort)
[ ${#CONDS[@]} -gt 0 ] || die "no conditions under $MH/mixed_strands/runs"
ACCS=(acc090 acc095 acc099); ARMS=(raw_at_duplo duplo_at_picard)
i=${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-185}
NMINOR=$(( ${#CONDS[@]} * 6 ))
if [ "$i" -lt "$NMINOR" ]; then
    KIND=minor; C=${CONDS[$((i / 6))]}; ACC=${ACCS[$(((i / 2) % 3))]}; ARM=${ARMS[$((i % 2))]}
    LIB=${C}_${ACC}; RD=$MH/mixed_strands/runs/$C
    RAW=$RD/reads/$ACC.fq.gz; DUPLO=$RD/duplo/$C/${ACC}_dedup.fastq.gz
    PICARD=$MH/rvhaplo/picard/${LIB}/picard_kept.fq.gz
    REF=$MH/data/$C/fragments.fa.ref.fa; OUT=$MH/rvhaplo/$ARM/$LIB
else
    j=$((i - NMINOR)); [ "$j" -lt 18 ] || die "task $i out of range"
    KIND=hiv7; LIB=pcr_${ACCS[$((j / 6))]}_s$((2026 + (j / 2) % 3)); ARM=${ARMS[$((j % 2))]}
    R=results/devider_hiv7/$LIB
    RAW=$R/reads.fq.gz; DUPLO=$R/duplo/$LIB/sample_dedup.fastq.gz; PICARD=$R/picard_kept.fq.gz
    REF=$DATA_DIR/devider_hiv7/reference.fasta; OUT=$R/rvhaplo/$ARM
fi
case "$ARM" in
    raw_at_duplo)    SRC=$RAW;   SIZE_OF=$DUPLO ;;
    duplo_at_picard) SRC=$DUPLO; SIZE_OF=$PICARD ;;
esac
for f in "$SRC" "$SIZE_OF" "$REF"; do [ -s "$f" ] || die "missing $f"; done
mkdir -p "$OUT"
T=${SLURM_CPUS_PER_TASK:-4}
activate "$BENCH_ENV"
N=$(zcat "$SIZE_OF" | awk 'END{print NR/4}')
IN=$OUT/subsample.fq.gz
if [ ! -s "$IN" ]; then
    # Shuffle to a file, then take the first N: piping shuffle into head fails under pipefail (SIGPIPE).
    seqkit shuffle -s 1 "$SRC" -o "$OUT/shuffled.tmp.fq.gz" 2>/dev/null \
        && seqkit head -n "$N" "$OUT/shuffled.tmp.fq.gz" -o "$IN.tmp.gz" && mv "$IN.tmp.gz" "$IN" \
        || die "subsample failed"
    rm -f "$OUT/shuffled.tmp.fq.gz"
fi
log "$KIND $LIB $ARM: $(zcat "$IN" | awk 'END{print NR/4}') of $(zcat "$SRC" | awk 'END{print NR/4}') reads (target $N)"
./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$IN" --ref "$REF" --outdir "$OUT" \
    --phase all --jobs 1 --threads "$T" < /dev/null
rc=$?
cat "$OUT"/runs/*.status 2>/dev/null
log "exit $rc"
exit $rc
