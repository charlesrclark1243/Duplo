#!/bin/bash
#SBATCH --job-name=synth_consensus_accuracy
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Consensus accuracy (Supplementary Methods, Consensus sequence identity; main-text Figure 4, Supplementary Note S5, Table S5): for
# 20,000 of Duplo's moderate clusters per library and accuracy, the SPOA consensus and single member
# reads against the true parent, then pooled. v2 is the main scoring (infix alignment to the whole
# parent) and also checks consensus length; v3 is the conservative rescoring against the parent
# cropped by 37 bp at each end. Needs full1m.sh for each seed.
# Output: results/consensus_accuracy_<version>/ (per_cluster.tsv, summary.tsv, summary_pooled.tsv).
#   sbatch slurm/synthetic/consensus_accuracy.sh v2
#   sbatch slurm/synthetic/consensus_accuracy.sh v3
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
V="${1:?usage: sbatch slurm/synthetic/consensus_accuracy.sh <v2|v3>}"
case "$V" in v2|v3) ;; *) die "version must be v2 or v3" ;; esac
activate "$BENCH_ENV"
cd "$DUPLO_REPO"
PY=experiments/consensus_accuracy/consensus_accuracy_$V.py
OUT=results/consensus_accuracy_$V
TMP=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}
log "script $PY (blob $(git hash-object "$PY")), spoa $(spoa --version)"
for s in 2026 2027 2028; do for acc in acc090 acc095 acc099; do
    duplo=$(res "$s")/full_1m_duplo/fullbench_moderate
    log "s$s $acc"
    python3 "$PY" run --library "s$s" --accuracy "$acc" \
        --clusters "$duplo/${acc}_clusters.json" --reads "$duplo/${acc}_trimmed.fastq.gz" \
        --truth "$(lib "$s")/$acc/truth.tsv" --founders "$(lib "$s")/founders.fa" \
        --n 20000 --threads "${SLURM_CPUS_PER_TASK:-16}" --spoa spoa --tmpdir "$TMP" --out "$OUT/cells" \
        || die "s$s $acc failed"
done; done
python3 "$PY" summarize --out "$OUT" "$OUT"/cells/*.per_cluster.tsv | tee "$OUT/summary_printed.txt" || die "summarize failed"
if [ "$V" = v2 ]; then
    python3 experiments/consensus_accuracy/consensus_length_check.py --per-cluster "$OUT/per_cluster.tsv" \
        --founders "s2026=$(lib 2026)/founders.fa" --founders "s2027=$(lib 2027)/founders.fa" \
        --founders "s2028=$(lib 2028)/founders.fa" --out "$OUT/length_check.tsv"
fi
log done
