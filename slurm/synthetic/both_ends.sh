#!/bin/bash
#SBATCH --job-name=synth_both_ends
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Coordinate-based grouping by both ends of the actual alignment (Supplementary Note S4, Table S25),
# on the three held-out libraries at all accuracies, with (a) the complete reference (the BAMs of
# hostref_full.sh) and (b) the sources-removed reference (panel_exact of degraded_reference.sh plus
# the host), realigned here into scratch space and deleted after.
# Output: results/both_ends_coord/both_ends.tsv.
#   sbatch slurm/synthetic/both_ends.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
OUT=$DUPLO_REPO/results/both_ends_coord
TMP=$(mktemp -d "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/both_ends.XXXXXX") || die "no scratch directory"
HOSTFA=$SYN/datagen/inputs/GCF_000003025.6_Sscrofa11.1_genomic.fna.gz
TSV=$OUT/both_ends.tsv
[ -e "$TSV" ] && die "$TSV exists"
mkdir -p "$OUT"
T=${SLURM_CPUS_PER_TASK:-4}
for s in 2026 2027 2028; do
    DS=$(lib "$s")
    for acc in acc090 acc095 acc099; do
        python3 "$SYN/both_ends_coord.py" --truth "$DS/$acc/truth.tsv" \
            --bam "$(res "$s")/markdup_hostref/$acc.sorted.bam" --label "s$s $acc complete" --tsv "$TSV"
    done
    PANEL=$DEGRADED_DIR/Synth_heldout_s$s/panels/panel_exact.fasta
    REF=$TMP/ref_s$s.fa
    log "s$s: sources-removed reference + index"
    { cat "$PANEL"; zcat "$HOSTFA"; } > "$REF"
    minimap2 -x map-ont -d "$REF.mmi" "$REF" -t "$T" 2>/dev/null
    for acc in acc090 acc095 acc099; do
        log "s$s $acc: align to sources-removed reference"
        minimap2 -ax map-ont -t "$T" "$REF.mmi" "$DS/$acc/dedup.fq.gz" 2>/dev/null \
            | samtools sort -@ "$T" -m 512M -o "$TMP/s${s}_$acc.bam" - && samtools index "$TMP/s${s}_$acc.bam"
        python3 "$SYN/both_ends_coord.py" --truth "$DS/$acc/truth.tsv" \
            --bam "$TMP/s${s}_$acc.bam" --label "s$s $acc sources_removed" --tsv "$TSV"
        rm -f "${TMP:?}/s${s}_$acc.bam" "${TMP:?}/s${s}_$acc.bam.bai"
    done
    rm -f "${REF:?}" "${REF:?}.mmi"
done
rmdir "${TMP:?}" 2>/dev/null
log "done -> $TSV"
