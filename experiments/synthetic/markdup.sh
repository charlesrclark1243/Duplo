#!/usr/bin/env bash
# markdup.sh <reads.fq.gz> <out_prefix> [ref]
# Align single-end ONT reads to the viral reference, then Picard MarkDuplicates and
# samtools markdup; extract flagged (0x400) read IDs for read/pair-level scoring.
set -euo pipefail
READS="$1"; PREFIX="$2"
REF="${3:-${VIRAL_REF:-}}"
if [ -z "$REF" ]; then
  echo "markdup.sh: no reference. Pass one as \$3 or set VIRAL_REF." >&2
  echo "  Picard/samtools are coordinate-based, so they need an alignment target;" >&2
  echo "  the benchmarks use the TELSVirus viral panel (see run_full_1m.sh)." >&2
  exit 1
fi

# Cache the minimap2 index next to the ref (built once, reused across all datasets)
IDX="${REF}.map-ont.mmi"
[ -f "$IDX" ] || minimap2 -x map-ont -d "$IDX" "$REF" 2>/dev/null
# The @RG line is REQUIRED, not cosmetic: minimap2 emits none, and fastdup SEGFAULTS on a BAM
# without one (verified -- core dump on a valid 2.5M-record BAM, clean run once a read group is
# present). A single read group means one library, so Picard and samtools markdup behave exactly
# as they did without it; their flagged sets were confirmed unchanged.
SAMPLE="$(basename "$PREFIX")"
minimap2 -ax map-ont -R "@RG\tID:bench\tSM:${SAMPLE}\tPL:ONT" "$IDX" "$READS" -t 8 2>/dev/null \
  | samtools sort -o "${PREFIX}.sorted.bam" -
samtools index "${PREFIX}.sorted.bam"

picard MarkDuplicates I="${PREFIX}.sorted.bam" O="${PREFIX}.picard.bam" \
  M="${PREFIX}.picard_metrics.txt" 2>/dev/null
samtools markdup "${PREFIX}.sorted.bam" "${PREFIX}.smdup.bam"

samtools view -f 0x400 "${PREFIX}.picard.bam" | cut -f1 | sort -u > "${PREFIX}.picard_dups.txt"
samtools view -f 0x400 "${PREFIX}.smdup.bam"  | cut -f1 | sort -u > "${PREFIX}.smdup_dups.txt"

# FastDup: a third coordinate-based marker over the same sorted BAM. Its own --help states it
# "Use[s] the same algorithm as picard MarkDuplicates and output[s] identical results", so it is
# a performance reimplementation rather than a different criterion -- its rows are EXPECTED to
# match Picard's, and a divergence would mean one of the two is not behaving as documented.
FASTDUP_N="skipped"
if command -v fastdup >/dev/null 2>&1; then
  if fastdup --input "${PREFIX}.sorted.bam" --output "${PREFIX}.fastdup.bam" \
             --metrics "${PREFIX}.fastdup_metrics.txt" --num-threads 8 >/dev/null 2>&1; then
    samtools view -f 0x400 "${PREFIX}.fastdup.bam" | cut -f1 | sort -u > "${PREFIX}.fastdup_dups.txt"
    FASTDUP_N=$(wc -l < "${PREFIX}.fastdup_dups.txt")
  else
    FASTDUP_N="FAILED"
  fi
fi

echo "${PREFIX}: picard=$(wc -l < "${PREFIX}.picard_dups.txt") samtools=$(wc -l < "${PREFIX}.smdup_dups.txt") fastdup=${FASTDUP_N}"
