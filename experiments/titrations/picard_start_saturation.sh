#!/usr/bin/env bash
# Is Picard MarkDuplicates' output on a single reference capped by its duplicate key?
#
# With the serum reads aligned to MN073106.1 alone (Jobs/picard_singleref.sh), Picard's output
# levels off near 30,000 reads at every deep dilution point, whatever the input size. For
# single-end reads Picard calls two reads duplicates when they share an unclipped 5' coordinate
# and strand, so on a 15,072 bp genome it can keep at most ~2 x 15,072 reads. This repeats the
# picard_singleref.sh alignment and MarkDuplicates call exactly and counts those keys
# (picard_start_keys.py) in the input and in Picard's survivors. If the cap is the cause, Picard
# keeps one read per key, and at deep points the input's key count approaches ~2L.
#
# Read counts are checked against results/picard_singleref/summary.tsv (MatchesSingleref), so
# the table is known to describe the same Picard run as that summary.
#
# Usage: picard_start_saturation.sh [--outdir DIR] [--threads N]
# Default outdir: results/picard_singleref/start_saturation
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
REF="$REPO/resources/MN073106.1.fna"
PRIOR="$REPO/results/picard_singleref/summary.tsv"
OUT="$REPO/results/picard_singleref/start_saturation"
T=8

while [ $# -gt 0 ]; do
    case "$1" in
        --outdir)  OUT="$2"; shift 2 ;;
        --threads) T="$2"; shift 2 ;;
        -h|--help) sed -n '2,17p' "$0" | sed 's/^# \?//'; exit 0 ;;
        *)         echo "unknown argument: $1" >&2; exit 1 ;;
    esac
done
for t in minimap2 samtools picard python3; do
    command -v "$t" >/dev/null || { echo "error: $t not on PATH" >&2; exit 1; }
done
mkdir -p "$OUT"

GLEN=$(awk '!/^>/{n += length($0)} END{print n}' "$REF")
TSV="$OUT/start_saturation.tsv"
printf 'Titration\tBarcode\tGenomeLen\tKeyCeiling\tReadsIn\tKeysIn\tReadsOut\tKeysOut\tMultiReadKeysOut\tMaxReadsPerKeyOut\tKeysInOverCeiling\tMatchesSingleref\n' > "$TSV"

cd "$REPO"
for apr in apr03 apr07 apr15; do for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
    fq=results/titrations/$apr/${bc}_trimmed.fastq.gz; [ -s "$fq" ] || continue
    w=$OUT/${apr}_${bc}
    # Same alignment and MarkDuplicates call as Jobs/picard_singleref.sh.
    minimap2 -ax map-ont --secondary=no -R "@RG\tID:$bc\tSM:$bc\tPL:ONT" -t "$T" "$REF" "$fq" 2>/dev/null \
        | samtools sort -@ "$T" -o "$w.sorted.bam" - && samtools index "$w.sorted.bam" \
        || { echo "FAILED align $apr $bc"; continue; }
    picard MarkDuplicates I="$w.sorted.bam" O="$w.marked.bam" M="$w.metrics.txt" >/dev/null 2>&1 \
        || { echo "FAILED picard $apr $bc"; continue; }

    read -r rin kin _ _ < <(samtools view -F 0x904 "$w.sorted.bam" | python3 "$HERE/picard_start_keys.py")
    read -r rout kout mout maxout < <(samtools view -F 0xD04 "$w.marked.bam" | python3 "$HERE/picard_start_keys.py")
    match=$(awk -F'\t' -v a="$apr" -v b="$bc" -v i="$rin" -v o="$rout" \
        '$1==a && $2==b { print ($3==i && $4==o) ? "yes" : "no"; f=1 } END{ if(!f) print "NA" }' "$PRIOR")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$apr" "$bc" "$GLEN" $((2 * GLEN)) \
        "$rin" "$kin" "$rout" "$kout" "$mout" "$maxout" \
        "$(awk -v k="$kin" -v c=$((2 * GLEN)) 'BEGIN{printf "%.4f", k/c}')" "$match" >> "$TSV"
    echo "$apr $bc reads_in=$rin keys_in=$kin reads_out=$rout keys_out=$kout matches_singleref=$match"
    rm -f "$w.sorted.bam" "$w.sorted.bam.bai" "$w.marked.bam"
done; done
echo "done $(date '+%F %T')  ->  $TSV"
