#!/bin/bash
#SBATCH --job-name=crop0_consensus_accuracy
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --tmp=100G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Simulated consensus accuracy (main-text Figure 4, Supplementary Table S5) on Duplo's crop_len=0 clusters (crop0_full1m.sh),
# like every other simulated analysis; otherwise identical to consensus_accuracy.sh v2. With crop 0 and no
# barcodes in simulated reads, Duplo's trimmed reads are the input reads, so the library's dedup.fq.gz is
# used. Libraries not in $DATA_DIR are extracted from $ARCHIVE_DIR to node-local disk.
# v3 (added 2026-12-11) is the conservative rescoring of the same sampled clusters (consensus_accuracy_v3.py),
# here with --crop-target 0, since crop-0 reads are not cropped. The length check (v2 only) compares consensus
# length with the parent at the same crop (--crop 0; its default, 37, is the old crop).
# Output: results/consensus_accuracy_<v2|v3>_crop0/ (per_cluster.tsv, summary.tsv, summary_pooled.tsv; v2 also
# length_check.tsv)
#   ARCHIVE_DIR=<dir> sbatch -A <account> --qos <qos> --mail-user=<you> slurm/synthetic/crop0_consensus_accuracy.sh [v2|v3]
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
cd "$DUPLO_REPO"
V=${1:-v2}
case "$V" in v2) EXTRA=() ;; v3) EXTRA=(--crop-target 0) ;; *) die "version must be v2 or v3" ;; esac
PY=experiments/consensus_accuracy/consensus_accuracy_$V.py
OUT=results/consensus_accuracy_${V}_crop0
TMP=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
mkdir -p "$OUT"
log "script $PY (blob $(git hash-object "$PY")), spoa $(spoa --version)"
for s in 2026 2027 2028; do
    L=$(lib "$s")
    if [ ! -s "$L/acc090/dedup.fq.gz" ]; then
        A=${ARCHIVE_DIR:+$ARCHIVE_DIR/data/Synth_heldout_s$s.tar.gz}
        [ -n "$A" ] && [ -s "$A" ] || die "no dataset at $L (set ARCHIVE_DIR)"
        log "extracting $A"; tar -C "$TMP" -I pigz -xf "$A" || tar -C "$TMP" -xzf "$A" || die "extract failed"
        L=$TMP/Synth_heldout_s$s
    fi
    D=$(res "$s")/crop0/full_1m_duplo/fullbench_moderate
    for acc in acc090 acc095 acc099; do
        grep -q 'Base crop length is 0 ' "$D/${acc}_trimmed.log" || die "$D/${acc}_trimmed.log is not crop 0"
        log "s$s $acc"
        python3 "$PY" run --library "s$s" --accuracy "$acc" \
            --clusters "$D/${acc}_clusters.json" --reads "$L/$acc/dedup.fq.gz" \
            --truth "$L/$acc/truth.tsv" --founders "$L/founders.fa" \
            --n 20000 --threads "${SLURM_CPUS_PER_TASK:-16}" --spoa spoa --tmpdir "$TMP" --out "$OUT/cells" "${EXTRA[@]}" \
            || die "s$s $acc failed"
    done
    cp "$L/founders.fa" "$OUT/founders_s$s.fa"
done
python3 "$PY" summarize --out "$OUT" "$OUT"/cells/*.per_cluster.tsv | tee "$OUT/summary_printed.txt" || die "summarize failed"
[ "$V" = v2 ] && { python3 experiments/consensus_accuracy/consensus_length_check.py --per-cluster "$OUT/per_cluster.tsv" \
    --founders "s2026=$OUT/founders_s2026.fa" --founders "s2027=$OUT/founders_s2027.fa" \
    --founders "s2028=$OUT/founders_s2028.fa" --crop 0 --out "$OUT/length_check.tsv" || die "length check failed"; }
log done
