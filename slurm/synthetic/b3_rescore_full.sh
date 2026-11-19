#!/bin/bash
#SBATCH --job-name=b3_rescore_full
#SBATCH --account=boucher
#SBATCH --qos=boucher
#SBATCH --partition=hpg-default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --tmp=150G
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# B-cubed rescoring of one held-out dataset at the default setting (main-text Figure 2; Supplementary Tables
# S1-S4, S8), with experiments/synthetic/b3_rescore.py. Nothing is rerun except the alignment behind the
# "source genomes removed" coordinate grouping, whose BAMs were not kept: the exact-tier panel is rebuilt as
# build_degraded_panel.py builds it (the full viral panel in order, minus panels/removed_exact.txt) plus the
# host genome, and the reads are aligned with markdup.sh, the aligner call of run_degraded_reference.sh.
# Every rebuilt grouping is checked by its pairwise F1 against the published tables (abs_diff column).
# Archived inputs are extracted to node-local disk. Output: results/heldout/s<seed>/b3/SCORES_b3.tsv
#   sbatch slurm/synthetic/b3_rescore_full.sh 2026     # also 2027, 2028
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: sbatch slurm/synthetic/b3_rescore_full.sh <seed>}"
T=${SLURM_CPUS_PER_TASK:-16}
ARCHIVE_DIR=${ARCHIVE_DIR:-/orange/boucher/cclark9/blue_archive}
ABL=${ABLATIONS_REPO:-$WORKSPACE/Duplo-ablations}
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/b3_full_s$SEED
R=$(res "$SEED"); OUT=$R/b3; HA=$ARCHIVE_DIR/Duplo/results/heldout/s$SEED
mkdir -p "$W" "$OUT"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
log "seed $SEED on $(hostname), $T cores; work $W"
x() { local a=$1; shift; log "extracting $(basename "$a") ($*)"; tar -C "$W" -I pigz -xf "$a" --wildcards "$@" || tar -C "$W" -xzf "$a" --wildcards "$@" || die "extract failed: $a"; }

# dataset (truth, reads, host genome)
LIB=$(lib "$SEED")
if [ ! -s "$LIB/acc090/truth.tsv" ] || [ ! -s "$LIB/acc090/dedup.fq.gz" ] || [ ! -s "$LIB/host.fna" ]; then
    x "$ARCHIVE_DIR/data/Synth_heldout_s$SEED.tar.gz" '*/acc0*/truth.tsv' '*/acc0*/dedup.fq.gz' '*/host.fna'
    LIB=$W/Synth_heldout_s$SEED
fi
# groupings of the published runs
x "$HA/full_1m_duplo.tar.gz" 'full_1m_duplo/fullbench_moderate/acc0*_clusters.json'
x "$HA/full_1m_blat.tar.gz"  'full_1m_blat/fullbench_moderate/acc0*_clusters.json'
x "$HA/markdup_hostref.tar.gz" 'markdup_hostref/acc0*.sorted.bam'

# rebuilt "source genomes removed" alignment (exact tier)
PANEL=$DUPLO_REPO/experiments/synthetic/datagen/inputs/allvirusgenomes_poly-a_removed_hand_edit.fasta
RM=$ABL/results/degraded_reference/Synth_heldout_s$SEED/panels/removed_exact.txt
[ -s "$PANEL" ] && [ -s "$RM" ] || die "missing $PANEL or $RM"
RD=$W/removed; mkdir -p "$RD"
python3 - "$PANEL" "$RM" "$RD/panel_exact.fasta" <<'EOF'
import sys
panel, rm, out = sys.argv[1:]
drop = {l.strip() for l in open(rm) if l.strip()}
n = k = 0; keep = False
with open(panel) as f, open(out, "w") as o:
    for ln in f:
        if ln.startswith(">"):
            n += 1; keep = ln[1:].split()[0] not in drop; k += keep
        if keep:
            o.write(ln if ln.startswith(">") else ln.strip() + "\n")
print(f"exact-tier panel: {k} of {n} accessions kept ({len(drop)} removed)")
EOF
cat "$RD/panel_exact.fasta" "$LIB/host.fna" > "$RD/ref.fasta"
THREADS=$T bash "$SYN/markdup.sh" - - "$RD/ref.fasta" index || die "index failed"
for acc in acc090 acc095 acc099; do
    log "aligning $acc to the exact-tier reference"
    THREADS=$T bash "$SYN/markdup.sh" "$LIB/$acc/dedup.fq.gz" "$RD/$acc" "$RD/ref.fasta" align > "$RD/${acc}_align.log" 2>&1 \
        || die "alignment failed for $acc (see $RD/${acc}_align.log)"
done

python3 "$SYN/b3_rescore.py" --dataset "$LIB" --out "$OUT/SCORES_b3.tsv" \
    --duplo "$W/full_1m_duplo/fullbench_moderate" \
    --duplo-crop0 "$R/crop0/full_1m_duplo/fullbench_moderate" \
    --blat "$W/full_1m_blat/fullbench_moderate" \
    $([ -s "$R/crop0/full_1m_blat/fullbench_moderate/acc099_clusters.json" ] && echo --blat-crop0 "$R/crop0/full_1m_blat/fullbench_moderate") \
    --hostref "$W/markdup_hostref" --removed "$RD" --baselines "$R/full_1m/moderate/baselines" \
    --pub-scores "$R/full_1m/moderate/SCORES.tsv" --pub-hostref "$R/markdup_hostref/SCORES_hostref.tsv" \
    --pub-removed "$ABL/results/degraded_reference/Synth_heldout_s$SEED/scores_exact.tsv" \
    > "$OUT/SCORES_b3.txt" 2>&1 || die "b3_rescore failed (see $OUT/SCORES_b3.txt)"
log "groupings whose pairwise F1 differs from the published value by > 0.0005:"
awk -F'\t' 'NR>1 && $11!="NA" && $11+0>0.0005' "$OUT/SCORES_b3.tsv" | tee "$OUT/mismatches.tsv"
rm -rf "${W:?}"
log "done -> $OUT/SCORES_b3.tsv"
