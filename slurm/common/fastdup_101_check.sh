#!/bin/bash
#SBATCH --job-name=fastdup_101_check
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --tmp=200G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# FastDup 1.0.1 (upstream release with our BamWrap::length() fix, zzhofict/FastDup PR #6; slurm/env.sh
# FASTDUP_BIN) on every alignment FastDup marked for the paper, compared with the stored output of the fork
# that produced the published results (commit dc7249a). 1.0.1 changes no duplicate-marking code relative to
# the fork (git diff dc7249a v1.0.1: version string, a --compression-level option, an @RG check), so the
# outputs are expected to be identical; if they are, no downstream number can change.
#   task 0      serum: results/experiments/titrations/<apr03|apr07|apr15>/fastdup/<bc>.sorted.bam; the
#               deduplicated FASTQ is rebuilt as run_titrations.sh builds it (samtools view -F 0x400 |
#               samtools fastq) and its decompressed bytes are compared with the stored <bc>_dedup.fastq.gz
#   tasks 1-3   oral: results/experiments/oral/oral_samples/fastdup/<SRR>.sorted.bam (48 samples per task),
#               compared the same way
#   tasks 4-6   simulated, seed 2026/2027/2028: the duplicate read set (flag 0x400) on the complete
#               reference (markdup_hostref), the mixed-strand reads (mixed_strands) and the reduced viral
#               database (realigned as fastdup_fork.sh does), compared with the stored fastdup_dups.txt.
#               Paper scores for these come from position groups (score_dup_class.py), not FastDup's flags.
# The similarity subsets (gradient) are not rerun: their scores also use position groups only.
# Output: results/fastdup_101_check/task<N>.tsv (set, sample, stored, new, identical); exits nonzero if any
# comparison fails or differs.
#   sbatch --array=0-6 slurm/common/fastdup_101_check.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
TASK=${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-6}
T=${SLURM_CPUS_PER_TASK:-16}
"$FASTDUP_BIN" --version 2>/dev/null | grep -qx '1.0.1' || die "FASTDUP_BIN ($FASTDUP_BIN) is not FastDup 1.0.1"
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/fastdup_101_$TASK; mkdir -p "$W"
OUT=results/fastdup_101_check; mkdir -p "$OUT"; TSV=$OUT/task$TASK.tsv
printf 'set\tsample\tstored\tnew\tidentical\n' > "$TSV"
log "task $TASK on $(hostname); $FASTDUP_BIN $(sha256sum "$FASTDUP_BIN" | cut -c1-12); Duplo $(git rev-parse --short HEAD)"
bad=0

mark() {  # <sorted.bam> <marked.bam>
    timeout "${FASTDUP_TIMEOUT:-3600}" "$FASTDUP_BIN" --input "$1" --output "$2" --metrics "$2.metrics.txt" \
        --num-threads "$T" >/dev/null 2>&1
}
record() {  # <set> <sample> <stored> <new> <identical>
    printf '%s\t%s\t%s\t%s\t%s\n' "$@" >> "$TSV"
    [ "$5" = yes ] || { bad=1; log "  DIFFERS or FAILED: $1 $2"; }
}
fastq_check() {  # <set> <sample> <sorted.bam> <stored dedup.fastq.gz>
    local m=$W/$2.marked.bam a b
    [ -s "$3" ] && [ -s "$4" ] || { record "$1" "$2" NA NA missing_input; return; }
    if ! mark "$3" "$m"; then record "$1" "$2" NA NA fastdup_failed; rm -f "$m"*; return; fi
    a=$(zcat "$4" | md5sum | cut -c1-32)
    b=$(samtools view -h -F 0x400 -b "$m" | samtools fastq - 2>/dev/null | md5sum | cut -c1-32)
    record "$1" "$2" "$a" "$b" "$([ "$a" = "$b" ] && echo yes || echo NO)"
    rm -f "$m"*
}
dups_check() {  # <set> <sample> <sorted.bam> <stored fastdup_dups.txt>
    local m=$W/$2.marked.bam a b
    [ -s "$3" ] && [ -s "$4" ] || { record "$1" "$2" NA NA missing_input; return; }
    if ! mark "$3" "$m"; then record "$1" "$2" NA NA fastdup_failed; rm -f "$m"*; return; fi
    samtools view -f 0x400 "$m" | cut -f1 | sort -u > "$W/new.dups"
    sort -u "$4" > "$W/old.dups"
    a=$(wc -l < "$W/old.dups"); b=$(wc -l < "$W/new.dups")
    record "$1" "$2" "$a" "$b" "$(cmp -s "$W/old.dups" "$W/new.dups" && echo yes || echo NO)"
    rm -f "$m"* "$W/new.dups" "$W/old.dups"
}

case $TASK in
0)
    for r in apr03 apr07 apr15; do
        for bam in results/experiments/titrations/$r/fastdup/bc*.sorted.bam; do
            s=$(basename "$bam" .sorted.bam); log "serum $r $s"
            fastq_check serum "${r}_$s" "$bam" "results/experiments/titrations/$r/fastdup/${s}_dedup.fastq.gz"
        done
    done ;;
1|2|3)
    F=results/experiments/oral/oral_samples/fastdup
    mapfile -t ALL < <(ls "$F"/*.sorted.bam | sort)
    [ ${#ALL[@]} -eq 144 ] || die "expected 144 oral BAMs in $F, found ${#ALL[@]}"
    for bam in "${ALL[@]:$(( (TASK - 1) * 48 )):48}"; do
        s=$(basename "$bam" .sorted.bam); log "oral $s"
        fastq_check oral "$s" "$bam" "$F/${s}_dedup.fastq.gz"
    done ;;
4|5|6)
    SEED=$(( 2022 + TASK )); R=results/heldout/s$SEED
    for a in acc090 acc095 acc099; do
        log "s$SEED complete reference $a"
        dups_check markdup_hostref "s${SEED}_$a" "$R/markdup_hostref/$a.sorted.bam" "$R/markdup_hostref/$a.fastdup_dups.txt"
        log "s$SEED mixed strands $a"
        dups_check mixed_strands "s${SEED}_$a" "results/mixed_strands/s$SEED/markdup/$a.sorted.bam" \
            "results/mixed_strands/s$SEED/markdup/$a.fastdup_dups.txt"
    done
    # reduced viral database ("exact" tier), rebuilt and realigned exactly as slurm/synthetic/fastdup_fork.sh does
    source "$DUPLO_REPO/slurm/synthetic/common.sh"
    DEG=$WORKSPACE/Duplo-ablations/results/degraded_reference/Synth_heldout_s$SEED; LIB=$DATA_DIR/Synth_heldout_s$SEED
    PANEL=$SYN/datagen/inputs/allvirusgenomes_poly-a_removed_hand_edit.fasta
    python3 - "$PANEL" "$DEG/panels/removed_exact.txt" "$W/panel_exact.fasta" <<'PY' || die "panel failed"
import sys
panel, removed, out = sys.argv[1:]
rm = {l.strip() for l in open(removed) if l.strip()}
with open(panel) as f, open(out, "w") as o:
    name, buf = None, []
    def flush():
        if name is not None and name not in rm: o.write(f">{name}\n{''.join(buf)}\n")
    for ln in f:
        if ln.startswith(">"): flush(); name, buf = ln[1:].split()[0], []
        else: buf.append(ln.strip())
    flush()
PY
    cat "$W/panel_exact.fasta" "$DATA_DIR/Synth_heldout_s2026/host.fna" > "$W/ref.fasta"
    THREADS=$T bash experiments/synthetic/markdup.sh - - "$W/ref.fasta" index >/dev/null 2>&1 || die "index failed"
    for a in acc090 acc095 acc099; do
        log "s$SEED reduced (exact) $a: align"
        THREADS=$T bash experiments/synthetic/markdup.sh "$LIB/$a/dedup.fq.gz" "$W/exact_$a" "$W/ref.fasta" align \
            > "$W/exact_$a.log" 2>&1 || { record reduced_exact "s${SEED}_$a" NA NA align_failed; continue; }
        dups_check reduced_exact "s${SEED}_$a" "$W/exact_$a.sorted.bam" "$DEG/exact/$a.fastdup_dups.txt"
    done ;;
*) die "task $TASK: expected 0-6" ;;
esac
rm -rf "${W:?}"
column -t "$TSV"
[ "$bad" -eq 0 ] || die "some comparisons differ or failed: see $TSV"
log "done: every output identical"
