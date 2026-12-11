#!/usr/bin/env bash
# markdup.sh <reads.fq.gz> <out_prefix> [ref] [phase]
# Align single-end ONT reads to the viral reference, then Picard MarkDuplicates, samtools markdup
# and FastDup; extract flagged (0x400) read IDs for read/pair-level scoring.
#
# phase (default: all) runs one piece on its own, so a caller can run each tool across datasets
# before moving on to the next:
#   index     build the minimap2 index next to the ref (reads/out_prefix are ignored)
#   align     minimap2 -> sorted, indexed BAM  ({prefix}.sorted.bam)
#   picard | samtools | fastdup    one marker over an existing sorted BAM
#   all       index + align + every marker in MARKDUP_TOOLS
# THREADS (default 8) sets minimap2/samtools/FastDup threads; Picard is single-threaded.
set -euo pipefail
READS="$1"; PREFIX="$2"
REF="${3:-${VIRAL_REF:-}}"
PHASE="${4:-all}"
THREADS="${THREADS:-8}"
if [ -z "$REF" ]; then
  echo "markdup.sh: no reference. Pass one as \$3 or set VIRAL_REF." >&2
  echo "  Picard/samtools are coordinate-based, so they need an alignment target;" >&2
  echo "  the benchmarks use the TELSVirus viral panel (see run_full_1m.sh)." >&2
  exit 1
fi
# MARKDUP_TOOLS: comma list of the markers phase=all runs.
MARKDUP_TOOLS="${MARKDUP_TOOLS:-picard,samtools,fastdup}"
want() { case ",$MARKDUP_TOOLS," in *",$1,"*) return 0 ;; esac; return 1; }

# Cache the minimap2 index next to the ref (built once, reused across all datasets). Callers
# that align several datasets in parallel must run phase=index first, or they race to write it.
IDX="${REF}.map-ont.mmi"
do_index() { [ -f "$IDX" ] || minimap2 -x map-ont -d "$IDX" "$REF" 2>/dev/null; }

do_align() {
  # The @RG line is REQUIRED, not cosmetic: minimap2 emits none, and fastdup SEGFAULTS on a BAM
  # without one (verified -- core dump on a valid 2.5M-record BAM, clean run once a read group
  # is present). A single read group means one library, so Picard and samtools markdup behave
  # exactly as they did without it; their flagged sets were confirmed unchanged.
  local sample; sample="$(basename "$PREFIX")"
  minimap2 -ax map-ont -R "@RG\tID:bench\tSM:${sample}\tPL:ONT" "$IDX" "$READS" -t "$THREADS" \
      2>/dev/null \
    | samtools sort -@ "$THREADS" -o "${PREFIX}.sorted.bam" -
  samtools index "${PREFIX}.sorted.bam"
}

do_picard() {
  picard MarkDuplicates I="${PREFIX}.sorted.bam" O="${PREFIX}.picard.bam" \
    M="${PREFIX}.picard_metrics.txt" 2>/dev/null
  samtools view -f 0x400 "${PREFIX}.picard.bam" | cut -f1 | sort -u > "${PREFIX}.picard_dups.txt"
  echo "${PREFIX}: picard=$(wc -l < "${PREFIX}.picard_dups.txt")"
}

do_samtools() {
  samtools markdup -@ "$THREADS" "${PREFIX}.sorted.bam" "${PREFIX}.smdup.bam"
  samtools view -f 0x400 "${PREFIX}.smdup.bam"  | cut -f1 | sort -u > "${PREFIX}.smdup_dups.txt"
  echo "${PREFIX}: samtools=$(wc -l < "${PREFIX}.smdup_dups.txt")"
}

# FastDup: a third coordinate-based marker over the same sorted BAM. Its own --help states it
# "Use[s] the same algorithm as picard MarkDuplicates and output[s] identical results", so it is
# a performance reimplementation rather than a different criterion -- its rows are EXPECTED to
# match Picard's, and a divergence would mean one of the two is not behaving as documented.
do_fastdup() {
  local FD="${FASTDUP_BIN:-fastdup}"   # our fork by default (slurm/env.sh)
  if ! command -v "$FD" >/dev/null 2>&1; then
    echo "${PREFIX}: fastdup=skipped (not on PATH)"; return 0
  fi
  if "$FD" --input "${PREFIX}.sorted.bam" --output "${PREFIX}.fastdup.bam" \
             --metrics "${PREFIX}.fastdup_metrics.txt" --num-threads "$THREADS" >/dev/null 2>&1; then
    samtools view -f 0x400 "${PREFIX}.fastdup.bam" | cut -f1 | sort -u > "${PREFIX}.fastdup_dups.txt"
    echo "${PREFIX}: fastdup=$(wc -l < "${PREFIX}.fastdup_dups.txt")"
  else
    echo "${PREFIX}: fastdup=FAILED"; return 1
  fi
}

case "$PHASE" in
  index)    do_index ;;
  align)    do_align ;;
  picard)   do_picard ;;
  samtools) do_samtools ;;
  fastdup)  do_fastdup ;;
  all)
    do_index; do_align
    want picard   && do_picard
    want samtools && do_samtools
    # A FastDup failure is reported, not fatal, as it always was in this mode.
    want fastdup  && { do_fastdup || true; }
    :   # a trailing false `want` must not become the script's exit status
    ;;
  *) echo "markdup.sh: unknown phase '$PHASE'" >&2; exit 1 ;;
esac
