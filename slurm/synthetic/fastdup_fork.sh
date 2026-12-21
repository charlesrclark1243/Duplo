#!/bin/bash
#SBATCH --job-name=fastdup_fork
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --tmp=200G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# FastDup on the simulated datasets with our fork ($FASTDUP_BIN, slurm/env.sh: v1.0.0 + the BamWrap::length()
# overflow fix, upstream PR zzhofict/FastDup#6), added 2026-12-04. For every sorted BAM FastDup was run on in the
# paper's simulated results, FastDup v1.0.0 (Bioconda) and the fork mark the same BAM; their duplicate read sets
# are compared with each other and with the stored list, and the fork's list replaces the stored one (the
# original is kept as <acc>.fastdup_dups.v1.0.0.txt). Simulated reads are at most 4.7 kb, far below the
# 32 KB records that trigger the bug, so the sets are expected to be identical.
#   markdup_hostref   complete reference (viral database + host): Figure 2, Tables S1-S3   (archive)
#   markdup_trimmed   the same, on reads trimmed as Duplo trims them                      (archive)
#   mixed_strands     half of the reads reverse-complemented: Table S10                     (on disk)
#   reduced (exact)   viral database without the source genomes, + host: Figure 2, S1-S3  (rebuilt as
#                     score_dup_class.sh rebuilds it; realigned, so v1.0.0 and the fork are compared on the new
#                     alignment and the stored lists in Duplo-ablations are left as they are)
# Output: results/fastdup_fork/s<seed>.tsv (set, accuracy, v1.0.0, fork, original, identical?)
#   ARCHIVE_DIR=<dir> sbatch slurm/synthetic/fastdup_fork.sh 2026
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: fastdup_fork.sh <seed>}"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
T=${SLURM_CPUS_PER_TASK:-16}
V1=$(command -v fastdup)   # Bioconda FastDup 1.0.0 in $BENCH_ENV
[ -x "$V1" ] && [ -x "$FASTDUP_BIN" ] && [ "$V1" != "$FASTDUP_BIN" ] || die "need both FastDup v1.0.0 ($V1) and the fork ($FASTDUP_BIN)"
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/fastdup_fork_s$SEED; mkdir -p "$W"
R=results/heldout/s$SEED; ARCH=${ARCHIVE_DIR:?set ARCHIVE_DIR}/Duplo/results/heldout/s$SEED
OUT=results/fastdup_fork; mkdir -p "$OUT"; TSV=$OUT/s$SEED.tsv
printf 'seed\tset\taccuracy\tv1_dups\tfork_dups\toriginal_dups\tfork_eq_v1\tfork_eq_original\n' > "$TSV"
log "seed $SEED on $(hostname); v1.0.0 $V1; fork $FASTDUP_BIN ($(cat "$WORKSPACE/FastDup-fork/BUILD_INFO.txt" 2>/dev/null | cut -c1-7))"
dups() { samtools view -f 0x400 "$1" | cut -f1 | sort -u; }
check() {  # <set> <acc> <bam> <stored list dir> [replace: yes|no]
    local set=$1 acc=$2 bam=$3 dir=$4 rep=${5:-yes} o=$W/$1_$2
    timeout 3600 "$V1" --input "$bam" --output $o.v1.bam --metrics $o.v1.txt --num-threads $T >/dev/null 2>&1 || log "  v1.0.0 FAILED on $set $acc"
    timeout 3600 "$FASTDUP_BIN" --input "$bam" --output $o.fork.bam --metrics $o.fork.txt --num-threads $T >/dev/null 2>&1 || log "  fork FAILED on $set $acc"
    dups $o.v1.bam > $o.v1.dups; dups $o.fork.bam > $o.fork.dups
    local st=$dir/$acc.fastdup_dups.txt eqv eqo norig=NA
    cmp -s $o.v1.dups $o.fork.dups && eqv=yes || eqv=NO
    if [ -s "$st" ]; then norig=$(wc -l < "$st"); cmp -s <(sort -u "$st") $o.fork.dups && eqo=yes || eqo=NO; else eqo=NA; fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $SEED $set $acc $(wc -l < $o.v1.dups) $(wc -l < $o.fork.dups) $norig $eqv $eqo >> "$TSV"
    if [ "$rep" = yes ] && [ -s "$st" ] && [ "$eqv" = yes ]; then
        [ -e "$dir/$acc.fastdup_dups.v1.0.0.txt" ] || cp -p "$st" "$dir/$acc.fastdup_dups.v1.0.0.txt"
        cp $o.fork.dups "$st"; cp $o.fork.txt "$dir/$acc.fastdup_metrics.txt"
    fi
    rm -f $o.v1.bam $o.fork.bam
}
for set in markdup_hostref markdup_trimmed; do
    tar -C "$W" -xzf "$ARCH/$set.tar.gz" $set/acc090.sorted.bam $set/acc095.sorted.bam $set/acc099.sorted.bam || die "extract $set"
    for a in acc090 acc095 acc099; do log "$set $a"; check $set $a "$W/$set/$a.sorted.bam" "$R/$set"; done
    rm -rf "$W/$set"
done
for a in acc090 acc095 acc099; do log "mixed_strands $a"; check mixed_strands $a results/mixed_strands/s$SEED/markdup/$a.sorted.bam results/mixed_strands/s$SEED/markdup; done
# reduced viral database ("exact" tier), rebuilt as slurm/synthetic/score_dup_class.sh rebuilds it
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
    log "reduced (exact) $a: align"
    THREADS=$T bash experiments/synthetic/markdup.sh "$LIB/$a/dedup.fq.gz" "$W/exact_$a" "$W/ref.fasta" align > "$W/exact_$a.log" 2>&1 || die "align $a failed"
    check reduced_exact $a "$W/exact_$a.sorted.bam" "$DEG/exact" no   # realigned: compare only, keep the stored lists
done
rm -rf "${W:?}"
log "done: $TSV"; column -t "$TSV"
