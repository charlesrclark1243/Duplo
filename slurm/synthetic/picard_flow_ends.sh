#!/bin/bash
#SBATCH --job-name=synth_picard_flow_ends
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Picard MarkDuplicates with its both-ends rule for single-end reads (Supplementary Note S4,
# Grouping by both alignment ends). Picard 3.5.0 uses the 3' end of unpaired reads only in flow mode; this runs it at
# exact ends and with 5 bp tolerance on both ends, beside its defaults, on one held-out library at
# every accuracy, with (a) the complete reference (the BAMs of hostref_full.sh) and (b) the
# sources-removed reference (panel_exact of degraded_reference.sh plus the host, realigned here as
# both_ends.sh does), and scores them with experiments/synthetic/picard_flow_ends.py. Large
# intermediates stay in scratch space and are deleted. One array task per library.
# Output: results/both_ends_coord/picard_flow_s<seed>.tsv.
#   sbatch --array=0-2 slurm/synthetic/picard_flow_ends.sh          # seeds 2026, 2027, 2028
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
s=$((2026 + ${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-2}))
DS=$(lib "$s")
FULL=$(res "$s")/markdup_hostref
PANEL=$DEGRADED_DIR/Synth_heldout_s$s/panels/panel_exact.fasta
HOSTFA=$SYN/datagen/inputs/GCF_000003025.6_Sscrofa11.1_genomic.fna.gz
OUT=$DUPLO_REPO/results/both_ends_coord/picard_flow_s$s.tsv
TH=${SLURM_CPUS_PER_TASK:-4}
[ -e "$OUT" ] && die "$OUT exists"
for f in "$DS/acc090/truth.tsv" "$FULL/acc090.sorted.bam" "$PANEL" "$HOSTFA"; do [ -s "$f" ] || die "missing $f"; done
mkdir -p "$(dirname "$OUT")"
T=$(mktemp -d "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/picard_flow_s$s.XXXXXX") || die "no scratch directory"

mark() {   # <input bam> <accuracy> <reference label>; output BAMs go to scratch
    local in=$1 acc=$2 label="$2 $3" p
    p=$T/$(basename "${1%.bam}")
    picard -Xmx40g MarkDuplicates I="$in" O="$p.default.bam" M="$p.default.txt" > "$p.default.log" 2>&1 \
        || die "picard default $label (see $p.default.log)"
    picard -Xmx40g MarkDuplicates I="$in" O="$p.flow0.bam" M="$p.flow0.txt" \
        FLOW_MODE=true FLOW_USE_END_IN_UNPAIRED_READS=true > "$p.flow0.log" 2>&1 \
        || die "picard flow exact $label (see $p.flow0.log)"
    picard -Xmx40g MarkDuplicates I="$in" O="$p.flow5.bam" M="$p.flow5.txt" \
        FLOW_MODE=true FLOW_USE_END_IN_UNPAIRED_READS=true \
        FLOW_UNPAIRED_START_UNCERTAINTY=5 FLOW_UNPAIRED_END_UNCERTAINTY=5 > "$p.flow5.log" 2>&1 \
        || die "picard flow 5 bp $label (see $p.flow5.log)"
    python3 "$SYN/picard_flow_ends.py" --truth "$DS/$acc/truth.tsv" --input "$in" \
        --default "$p.default.bam" --flow0 "$p.flow0.bam" --flow "$p.flow5.bam" \
        --label "s$s $label" --tsv "$OUT.part" || die "score $label"
    rm -f "${p:?}".default.bam "${p:?}".flow0.bam "${p:?}".flow5.bam
}

for acc in acc090 acc095 acc099; do
    log "s$s $acc complete reference"
    mark "$FULL/$acc.sorted.bam" "$acc" complete
done
log "s$s sources-removed reference + index"
REF=$T/ref_s$s.fa
{ cat "$PANEL"; zcat "$HOSTFA"; } > "$REF"
minimap2 -x map-ont -d "$REF.mmi" "$REF" -t "$TH" 2>/dev/null || die "index"
for acc in acc090 acc095 acc099; do
    log "s$s $acc align to sources-removed reference"
    B=$T/srcrm_$acc.bam
    minimap2 -ax map-ont -t "$TH" "$REF.mmi" "$DS/$acc/dedup.fq.gz" 2>/dev/null \
        | samtools sort -@ "$TH" -m 1G -o "$B" - && samtools index "$B" || die "align $acc"
    mark "$B" "$acc" sources_removed
    rm -f "${B:?}" "${B:?}.bai"
done
mv "$OUT.part" "$OUT"
rm -rf "${T:?}"
log "done -> $OUT"
