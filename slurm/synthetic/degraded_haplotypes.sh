#!/bin/bash
#SBATCH --job-name=synth_degraded_haplotypes
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Does Picard MarkDuplicates' haplotyping hold up without the exact reference (user, 2026-11-03)?
# On the two-haplotype libraries, Picard's kept reads beat a random subset of Duplo's output of the same
# size, with the reads aligned to the exact major haplotype. Here the coordinate-based grouping is
# recomputed on an alignment to a degraded major haplotype (about 95% identity: mutate_reference.py, the
# same reference for every library of a divergence level), and RVHaplo still runs on the exact major
# haplotype, so only the deduplication changes. One array task per library (28 conditions x 3
# accuracies = 84), each running these arms in turn (RVHaplo as minor_rvhaplo.sh, run_rvhaplo_perref.sh,
# RVHaplo's defaults):
#   picard_deg95        the reads Picard MarkDuplicates kept on the degraded alignment (all reads minus
#                       the flagged duplicates, as the picard arm; unaligned reads are never flagged)
#   raw_at_picard_deg95 the reads before deduplication, a seeded random subset (seed 1) at that count
#   duplo_at_picard_deg95  Duplo's output at that count (all of it if Picard kept more)
#   raw_at_picard       the reads before deduplication at the count of the exact-reference picard arm,
#                       the missing exact-reference counterpart of raw_at_picard_deg95
# Inputs as minor_rvhaplo.sh and depth_control.sh: strand-mixed reads, Duplo's output, the exact-reference
# picard arm. Alignment rate and Picard's flagged count go to <task dir>/picard_deg95/align_stats.tsv.
# Output root results/minor_haplotypes_degraded/ (data/ and mixed_strands/ link to minor_haplotypes/,
# so score_rvhaplo.py --root results/minor_haplotypes_degraded scores the new arms on their own):
#   rvhaplo/<arm>/<condition>_<acc>/;  refs/<divergence>_deg95.fa
#   sbatch -A boucher --qos=boucher --array=0-83%1 slurm/synthetic/degraded_haplotypes.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
MH=results/minor_haplotypes
DG=results/minor_haplotypes_degraded
mkdir -p "$DG/refs" "$DG/rvhaplo"
[ -e "$DG/data" ] || ln -s ../minor_haplotypes/data "$DG/data"
[ -e "$DG/mixed_strands" ] || ln -s ../minor_haplotypes/mixed_strands "$DG/mixed_strands"
mapfile -t CONDS < <(ls "$MH/mixed_strands/runs" | sort)
[ ${#CONDS[@]} -eq 28 ] || die "expected 28 conditions under $MH/mixed_strands/runs, found ${#CONDS[@]}"
ACCS=(acc090 acc095 acc099)
i=${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-83}
C=${CONDS[$((i / 3))]}; ACC=${ACCS[$((i % 3))]}; LIB=${C}_${ACC}
DIV=${C%%_minor*}
T=${SLURM_CPUS_PER_TASK:-8}
RD=$MH/mixed_strands/runs/$C
RAW=$RD/reads/$ACC.fq.gz
DUPLO=$RD/duplo/$C/${ACC}_dedup.fastq.gz
PICARD_EXACT=$MH/rvhaplo/picard/$LIB/picard_kept.fq.gz
REF=$MH/data/$C/fragments.fa.ref.fa
for f in "$RAW" "$DUPLO" "$PICARD_EXACT" "$REF"; do [ -s "$f" ] || die "missing $f"; done
log "task $i: $LIB on $(hostname), $T threads"
activate "$BENCH_ENV"
nreads() { zcat "$1" | awk 'END{print NR/4}'; }

# ---- degraded reference (one per divergence level; built once, flock against a parallel task) ----
DEG=$DG/refs/${DIV}_deg95.fa
(
    flock 9
    [ -s "$DEG" ] || python experiments/synthetic/minor_haplotypes/mutate_reference.py --in "$REF" --out "$DEG" \
        --sub 0.042 --indel 0.002 --seed 2026
    bash experiments/synthetic/markdup.sh - - "$DEG" index
) 9> "$DG/refs/.lock"
[ -s "$DEG" ] || die "no degraded reference $DEG"

# ---- Picard on the degraded alignment -----------------------------------------------------------
PD=$DG/rvhaplo/picard_deg95/$LIB
mkdir -p "$PD"
KEPT=$PD/picard_kept.fq.gz
if [ ! -s "$KEPT" ]; then
    W=$TMPDIR/coord
    mkdir -p "$W"
    THREADS=$T bash experiments/synthetic/markdup.sh "$RAW" "$W/$ACC" "$DEG" align || die "alignment failed"
    THREADS=$T bash experiments/synthetic/markdup.sh - "$W/$ACC" "$DEG" picard || die "picard failed"
    total=$(nreads "$RAW")
    mapped=$(samtools view -c -F 0x904 "$W/$ACC.sorted.bam")
    clipped=$(samtools view -F 0x904 "$W/$ACC.sorted.bam" | awk '$6 ~ /^[0-9]+S/ || $6 ~ /[0-9]+S$/ {n++} END{print n+0}')
    flagged=$(wc -l < "$W/$ACC.picard_dups.txt")
    printf 'library\treads\tprimary_aligned\tsoft_clipped\tpicard_flagged\n%s\t%s\t%s\t%s\t%s\n' \
        "$LIB" "$total" "$mapped" "$clipped" "$flagged" > "$PD/align_stats.tsv"
    cp "$W/$ACC.picard_metrics.txt" "$W/$ACC.picard_dups.txt" "$PD/"
    seqkit grep -v -f "$W/$ACC.picard_dups.txt" "$RAW" -o "$KEPT.tmp.gz" && mv "$KEPT.tmp.gz" "$KEPT" \
        || die "picard reads failed"
    rm -rf "$W"
fi
cat "$PD/align_stats.tsv"
N_DEG=$(nreads "$KEPT")
N_EXACT=$(nreads "$PICARD_EXACT")
N_DUPLO=$(nreads "$DUPLO")
log "Picard kept $N_DEG reads on the degraded reference, $N_EXACT on the exact one; Duplo kept $N_DUPLO"

# ---- arms ---------------------------------------------------------------------------------------
subsample() {   # <source> <n> <out>: seeded random subset; shuffle to a file first (pipefail and SIGPIPE)
    local src=$1 n=$2 out=$3
    [ -s "$out" ] && return 0
    seqkit shuffle -s 1 "$src" -o "$out.shuf.fq.gz" 2>/dev/null \
        && seqkit head -n "$n" "$out.shuf.fq.gz" -o "$out.tmp.gz" && mv "$out.tmp.gz" "$out" \
        || die "subsample of $src failed"
    rm -f "$out.shuf.fq.gz"
}
rvhaplo() {     # <arm> <reads>
    local arm=$1 in=$2 out=$DG/rvhaplo/$1/$LIB
    mkdir -p "$out"
    if ls "$out"/runs/*.done >/dev/null 2>&1; then log "$arm: done already"; return 0; fi
    log "$arm: RVHaplo on $(nreads "$in") reads"
    local t0; t0=$(date +%s)
    ./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$in" --ref "$REF" --outdir "$out" \
        --phase all --jobs 1 --threads "$T" < /dev/null
    local rc=$?
    printf 'library\tacc\tarm\tseconds\texit\n%s\t%s\t%s\t%s\t%s\n' "$C" "$ACC" "$arm" $(( $(date +%s) - t0 )) $rc > "$out/timing.tsv"
    cat "$out"/runs/*.status 2>/dev/null
}
rvhaplo picard_deg95 "$KEPT"
A=$DG/rvhaplo/raw_at_picard_deg95/$LIB; mkdir -p "$A"; subsample "$RAW" "$N_DEG" "$A/subsample.fq.gz"
rvhaplo raw_at_picard_deg95 "$A/subsample.fq.gz"
A=$DG/rvhaplo/duplo_at_picard_deg95/$LIB; mkdir -p "$A"
if [ "$N_DEG" -lt "$N_DUPLO" ]; then subsample "$DUPLO" "$N_DEG" "$A/subsample.fq.gz"
else log "Picard kept more reads than Duplo ($N_DEG >= $N_DUPLO): duplo_at_picard_deg95 uses all of Duplo's output"
     ln -sf "$(readlink -f "$DUPLO")" "$A/subsample.fq.gz"; fi
rvhaplo duplo_at_picard_deg95 "$A/subsample.fq.gz"
A=$DG/rvhaplo/raw_at_picard/$LIB; mkdir -p "$A"; subsample "$RAW" "$N_EXACT" "$A/subsample.fq.gz"
rvhaplo raw_at_picard "$A/subsample.fq.gz"
log "done"
