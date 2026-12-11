#!/bin/bash
#SBATCH --job-name=dupclass
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=96gb
#SBATCH --tmp=150G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Duplicate classification (score_full_1m.py dup_class_level; added 2026-12-01) for the main comparison
# on one held-out dataset (main-text Figure 2), with both references. A read is a duplicate if its DNA
# fragment produced two or more reads, and is called one if the method places it in a group of two or more.
#   complete  Duplo and TELSVirus (crop 0), pbmarkdup and the exact-matching methods (their adapters'
#             clusters.json), and Picard MarkDuplicates, SAMtools markdup and FastDup (position groups
#             of the sorted BAM to the viral database + host, extracted from the markdup_hostref archive)
#   reduced   the reference-based methods on the "exact" tier of the degraded-reference experiment. Its BAMs
#             were not kept, so the tier is rebuilt as run_degraded_reference.sh built it: the viral
#             database minus panels/removed_exact.txt, in database order, plus the host genome; reads
#             aligned with markdup.sh (minimap2 -ax map-ont, samtools sort).
# Pairwise P/R/F1 are recomputed from the same groups; they must equal the published pair_F1
# (SCORES_tls.tsv, SCORES.tsv, SCORES_hostref.tsv, scores_exact.tsv), which checks every input.
# Both-ends groupings (both_ends_coord.py; Supplementary Tables S25, S28) on the same BAMs, as both_ends.sh.
# Output: results/heldout/s<seed>/dupclass/{SCORES_dupclass_{complete,reduced},both_ends_dupclass}.tsv
#   ARCHIVE_DIR=<dir> sbatch slurm/synthetic/score_dup_class.sh 2026
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
SEED="${1:?usage: score_dup_class.sh <seed>}"
T=${SLURM_CPUS_PER_TASK:-32}
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/dupclass_s$SEED
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
SYN=experiments/synthetic
R=results/heldout/s$SEED
LIB=$DATA_DIR/Synth_heldout_s$SEED
DEG=$WORKSPACE/Duplo-ablations/results/degraded_reference/Synth_heldout_s$SEED
ARCH=${ARCHIVE_DIR:?set ARCHIVE_DIR (slurm/env.sh): the complete-reference BAMs are read from its archive}/Duplo/results/heldout/s$SEED/markdup_hostref.tar.gz
PANEL=$SYN/datagen/inputs/allvirusgenomes_poly-a_removed_hand_edit.fasta
HOST=$DATA_DIR/Synth_heldout_s2026/host.fna   # the same Sscrofa11.1 copy for every seed (checked by pair_F1)
OUT=$R/dupclass
mkdir -p "$W" "$OUT"
for f in "$LIB/acc090/truth.tsv" "$ARCH" "$DEG/panels/removed_exact.txt" "$PANEL" "$HOST"; do
    [ -s "$f" ] || die "missing $f"
done
log "seed $SEED on $(hostname); work $W"

log "complete reference: extracting sorted BAMs from $ARCH"
tar -C "$W" -I pigz -xf "$ARCH" markdup_hostref/acc090.sorted.bam markdup_hostref/acc095.sorted.bam \
    markdup_hostref/acc099.sorted.bam || die "extract failed"
python3 $SYN/score_dup_class.py --dataset "$LIB" \
    --duplo-dir $R/crop0/full_1m_duplo/fullbench_moderate --blat-dir $R/crop0/full_1m_blat/fullbench_moderate \
    --baselines-dir $R/full_1m/moderate/baselines --bam-dir "$W/markdup_hostref" \
    --tsv $OUT/SCORES_dupclass_complete.tsv || die "complete scoring failed"
rm -f $OUT/both_ends_dupclass.tsv
for a in acc090 acc095 acc099; do
    python3 $SYN/both_ends_coord.py --truth "$LIB/$a/truth.tsv" --bam "$W/markdup_hostref/$a.sorted.bam" \
        --label "s$SEED $a complete" --tsv $OUT/both_ends_dupclass.tsv || die "both ends complete $a failed"
done
rm -rf "$W/markdup_hostref"

log "reduced reference: rebuilding the exact tier"
python3 - "$PANEL" "$DEG/panels/removed_exact.txt" "$W/panel_exact.fasta" <<'EOF' || die "panel failed"
import sys
panel, removed, out = sys.argv[1:]
rm = {l.strip() for l in open(removed) if l.strip()}
n = k = 0
with open(panel) as f, open(out, "w") as o:
    name, buf = None, []
    def flush():
        global k
        if name is not None and name not in rm:
            o.write(f">{name}\n{''.join(buf)}\n"); k += 1
    for ln in f:
        if ln.startswith(">"):
            flush(); name, buf = ln[1:].split()[0], []; n += 1
        else:
            buf.append(ln.strip())
    flush()
print(f"panel_exact: kept {k} of {n} ({len(rm)} listed for removal)", file=sys.stderr)
EOF
cat "$W/panel_exact.fasta" "$HOST" > "$W/ref.fasta"
THREADS=$T bash $SYN/markdup.sh - - "$W/ref.fasta" index || die "index failed"
mkdir -p "$W/exact"
for a in acc090 acc095 acc099; do
    log "align $a"
    THREADS=$T bash $SYN/markdup.sh "$LIB/$a/dedup.fq.gz" "$W/exact/$a" "$W/ref.fasta" align \
        > "$W/exact/${a}_align.log" 2>&1 || die "align $a failed (see log)"
done
python3 $SYN/score_dup_class.py --dataset "$LIB" --bam-dir "$W/exact" \
    --tsv $OUT/SCORES_dupclass_reduced.tsv || die "reduced scoring failed"
for a in acc090 acc095 acc099; do
    python3 $SYN/both_ends_coord.py --truth "$LIB/$a/truth.tsv" --bam "$W/exact/$a.sorted.bam" \
        --label "s$SEED $a sources_removed" --tsv $OUT/both_ends_dupclass.tsv || die "both ends removed $a failed"
done
rm -rf "${W:?}"
log "done"
