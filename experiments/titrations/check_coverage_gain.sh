#!/usr/bin/env bash
# Where does a deduplicated arm cover target positions that the pre-dedup reads do not?
#
# At a few low-depth titration points Duplo's genome fraction on the selected target exceeds
# the pre-dedup value (Table tab-titration). Removing reads cannot add coverage, so the extra
# positions come from how the pileup is scored: mpileup's depth cap discards pre-dedup reads at
# deep positions, the consensus reads' flat base quality passes its Q13 filter where the input
# reads' bases did not, or a deduplicated read aligns where no input read did.
# check_coverage_gain.py attributes each position to one of the three and describes the reads.
#
# run_titrations.sh does not keep its BAMs, so each affected point is re-scored here with
# viral_targets.sh --keep-bam, using the exact inputs and settings recorded in the original
# run's .provenance files. The regenerated per-position depth track must be identical to the
# original one, or the script stops: the analysis is only valid on the alignment that produced
# the reported numbers.
#
# Usage:
#   check_coverage_gain.sh [--titrations-dir DIR] [--tool duplo] [--outdir DIR] [--threads N]
# Defaults: results/experiments/titrations, duplo, <titrations-dir>/coverage_gain, 2.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
VT="$REPO/experiments/common/viral_targets.sh"

TDIR="$REPO/results/experiments/titrations"
TOOL="duplo"
OUTDIR=""
THREADS=2

die() { echo "error: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

while [ $# -gt 0 ]; do
    case "$1" in
        --titrations-dir) TDIR="$2"; shift 2 ;;
        --tool)           TOOL="$2"; shift 2 ;;
        --outdir)         OUTDIR="$2"; shift 2 ;;
        --threads)        THREADS="$2"; shift 2 ;;
        -h|--help)        sed -n '2,20p' "$0" | sed 's/^# \?//'; exit 0 ;;
        *)                die "unknown argument: $1" ;;
    esac
done
[ -n "$OUTDIR" ] || OUTDIR="$TDIR/coverage_gain"
METRICS="$TDIR/metrics_long.tsv"
[ -f "$METRICS" ] || die "not found: $METRICS"
for t in minimap2 samtools python3; do
    command -v "$t" >/dev/null || die "$t not on PATH"
done
mkdir -p "$OUTDIR"

# Points where the tool's genome fraction on the pinned accession exceeds pre-dedup's.
mapfile -t POINTS < <(python3 - "$METRICS" "$TOOL" <<'EOF'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
idx = {(r["Sample"], r["Titration"], r["Tool"]): r for r in rows}
for (s, t, tool), r in sorted(idx.items()):
    if tool != sys.argv[2]:
        continue
    pre = idx.get((s, t, "pre_dedup"))
    if pre and r["PinnedAccession"] == pre["PinnedAccession"] \
            and float(r["PinnedGenomeFrac"]) > float(pre["PinnedGenomeFrac"]):
        print(s, t, r["PinnedAccession"], pre["PinnedGenomeFrac"], r["PinnedGenomeFrac"],
              sep="\t")
EOF
)
[ ${#POINTS[@]} -gt 0 ] || { log "no point where $TOOL exceeds pre_dedup; nothing to do"; exit 0; }
log "${#POINTS[@]} point(s) where $TOOL's genome fraction exceeds pre_dedup's"

prov() { awk -F'\t' -v k="$2" '$1 == k { sub(/ .*/, "", $2); print $2 }' "$1"; }

# rescore <sample> <arm> <titration>: re-run viral_targets.sh with --keep-bam from provenance.
rescore() {
    local sample="$1" arm="$2" s="$3"
    local orig="$TDIR/targets/$sample/${arm}_${s}" out="$OUTDIR/$sample"
    local p="$orig.provenance"
    [ -f "$p" ] || die "missing provenance: $p"
    [ "$(prov "$p" host_removal)" = SKIPPED ] || die "$p: host removal not handled here"
    local strain; strain="$(prov "$p" default_strain)"
    mkdir -p "$out"
    if [ ! -s "$out/${arm}_${s}.sftclp.bam" ]; then
        "$VT" --reads "$(prov "$p" reads)" \
              --viral-genomes "$(prov "$p" panel)" \
              --strain-db "$(prov "$p" strain_db)" \
              $([ "$strain" = NONE ] || echo --default-strain "$strain") \
              --sftclp-cutoff "$(prov "$p" sftclp_cutoff)" \
              --pileup-max-depth "$(prov "$p" pileup_max_depth)" \
              --outdir "$out" --prefix "${arm}_${s}" --threads "$THREADS" --keep-bam \
              > "$out/${arm}_${s}_targets.log" 2>&1 \
            || die "viral_targets.sh failed for $sample/$arm/$s; see $out/${arm}_${s}_targets.log"
    fi
    if ! cmp -s "${orig}_depth.tsv" "$out/${arm}_${s}_depth.tsv"; then
        die "$sample/$arm/$s: regenerated depth track differs from the original run's"
    fi
}

SUMMARY="$OUTDIR/coverage_gain_summary.tsv"
POSITIONS="$OUTDIR/coverage_gain_positions.tsv"
READS="$OUTDIR/coverage_gain_reads.tsv"
rm -f "$SUMMARY" "$POSITIONS" "$READS"

for line in "${POINTS[@]}"; do
    IFS=$'\t' read -r sample s acc gf_pre gf_tool <<< "$line"
    log "$sample/$s ($acc): pre_dedup $gf_pre%, $TOOL $gf_tool%"
    rescore "$sample" pre_dedup "$s"
    rescore "$sample" "$TOOL" "$s"
    pfx="$OUTDIR/$sample/${TOOL}_${s}_gain"
    python3 "$HERE/check_coverage_gain.py" \
        --pre-bam "$OUTDIR/$sample/pre_dedup_${s}.sftclp.bam" \
        --dedup-bam "$OUTDIR/$sample/${TOOL}_${s}.sftclp.bam" \
        --accession "$acc" \
        --max-depth "$(prov "$TDIR/targets/$sample/${TOOL}_${s}.provenance" pileup_max_depth)" \
        --sample "$sample" --titration "$s" --outprefix "$pfx"
    for kind in summary positions reads; do
        dest="$OUTDIR/coverage_gain_${kind}.tsv"
        if [ -s "$dest" ]; then tail -n +2 "${pfx}_${kind}.tsv" >> "$dest"
        else cp "${pfx}_${kind}.tsv" "$dest"; fi
    done
done

log "done"
log "  summary  : $SUMMARY"
log "  positions: $POSITIONS"
log "  reads    : $READS"
