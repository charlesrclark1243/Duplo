#!/usr/bin/env bash
# =============================================================================
# Choose which viruses are present in a sample, using TELSVirus's own selection logic.
#
# This reproduces the TELSVirus Snakefile chain outside Snakemake, calling the SAME scripts
# (copied byte-identical into experiments/common/telsvirus/), so Duplo and TELSVirus select the
# same targets from the same reads. Each step below mirrors one Snakefile rule's shell command:
#
#   align_reads_to_host              minimap2 --secondary=no, reads vs the host genome
#   host_sam_to_bam / remove_host_dna  keep only reads UNMAPPED to the host (-f 4)
#   non_host_reads                   samtools fastq -> the reads selection actually runs on
#   viral_bed                        panel .fai -> BED of every reference and its length
#   align_to_viruses_with_secondary  minimap2 --q-occ-frac 0 -f 0 against the whole panel
#   viruses_sam_to_bam               sort, then sftclipper.py --cutoff 0.5
#   mpileup                          samtools mpileup --output-QNAME | awk '{print $1"\t"$4}'
#   find_viral_targets               breadth > 80%, then ONE accession per virus, max breadth
#
# Host removal is part of the method, not a convenience: TELSVirus selects targets from
# non_host.fastq.gz, never from the raw or deduplicated reads.
#
# What the selection actually measures. find_viral_targets.py scores each reference by BREADTH
# (fraction of positions with depth > 0) and keeps those above 80%, then takes the broadest
# reference per virus, with mean depth only breaking exact ties. It uses no MAPQ, identity or
# alignment score.
#
# Breadth is informative here only because references COMPETE: one panel-wide alignment gives
# each read a single primary, so the closest strain attracts the most reads and the broadest
# coverage. Note the rule name is misleading -- secondary alignments do NOT contribute.
# samtools mpileup's default --ff is UNMAP,SECONDARY,QCFAIL,DUP, and even when included,
# minimap2 writes secondaries without SEQ, so they add zero depth (verified on apr03/bc01: +181
# references in the pileup, +0 summed depth). Selection therefore runs on primaries only, and
# among near-identical strains the winner partly reflects arbitrary primary assignment -- on
# apr03/bc01 MN073108.1 beat MN073110.1 by 0.04 percentage points of breadth.
#
# find_viral_targets.py groups by the VIRUS NAME in the strain db, which is why the output is a
# handful of targets rather than hundreds: the per-reference sweep on apr03/bc01 produced 942
# successful references spanning 3 viruses, 925 of them PRRSV reconstructing one population.
# A virus with no reference above 80% breadth gets no target at all.
#
# The trade-off is explicit: one accession per virus means co-infecting strains of the SAME virus
# collapse to a single reference, and resolving them becomes RVHaplo's job rather than the
# aligner's. State that in any methods section.
#
# Usage:
#   select_targets.sh --reads S.fastq.gz --ref panel.fasta --strain-db db.tsv \
#                     --host host.fna.gz --outdir DIR
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
TELS="$REPO/experiments/common/telsvirus"

READS=""; REF=""; STRAIN_DB=""; OUTDIR=""; HOST=""; SKIP_HOST=0
THREADS="$(nproc 2>/dev/null || echo 8)"
CUTOFF=0.5          # sftclipper: max soft-clipped fraction of a read
ENV_NAME="rvhaplo"

usage() { sed -n '3,30p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; cat <<'EOF'

Options:
  --reads FILE       reads for one sample. Required.
  --ref FILE         reference panel FASTA. Required.
  --strain-db FILE   accession<TAB>virus table. Required: selection groups by virus name.
  --outdir DIR       where to write targets and intermediates. Required.
  --threads N        threads for minimap2/samtools (default: nproc).
  --cutoff F         sftclipper soft-clip cutoff (default 0.5, TELSVirus's value).
  --host FILE        host genome FASTA(.gz). Required: TELSVirus selects from host-removed reads.
                     For pig: TELSVirus/resources/downloaded_ref_files/Sus_Scrofa_ref_genome.fna.gz
  --skip-host-removal  select from the reads as given. NOT TELSVirus-faithful; use only when the
                     reads are already host-free.
  -h, --help         this message.

Output:
  <outdir>/targets.txt          one accession per line, ready for run_rvhaplo_perref.sh --targets
  <outdir>/targets.bed          what find_viral_targets.py wrote
  <outdir>/viral_targets.log    every reference scored: accession, strain, coverage, depth
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --reads) READS="$2"; shift 2 ;;
    --ref) REF="$2"; shift 2 ;;
    --strain-db) STRAIN_DB="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --cutoff) CUTOFF="$2"; shift 2 ;;
    --host) HOST="$2"; shift 2 ;;
    --skip-host-removal) SKIP_HOST=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage >&2; exit 1 ;;
  esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -n "$READS" ] || die "--reads is required"
[ -n "$REF" ] || die "--ref is required"
[ -n "$STRAIN_DB" ] || die "--strain-db is required"
[ -n "$OUTDIR" ] || die "--outdir is required"
for f in "$READS" "$REF" "$STRAIN_DB"; do [ -f "$f" ] || die "not found: $f"; done
if [ "$SKIP_HOST" = 0 ]; then
  [ -n "$HOST" ] || die "--host is required (TELSVirus selects from host-removed reads); or pass --skip-host-removal"
  [ -f "$HOST" ] || die "host genome not found: $HOST"
fi

command -v conda >/dev/null || die "conda not on PATH"
CONDA_BASE="$(conda info --base)" || die "could not locate conda"
if [ "${CONDA_DEFAULT_ENV:-}" != "$ENV_NAME" ]; then
  set +u; . "$CONDA_BASE/etc/profile.d/conda.sh"; conda activate "$ENV_NAME"; rc=$?; set -u
  [ "$rc" -eq 0 ] || die "could not activate conda env '$ENV_NAME'"
fi
for t in minimap2 samtools python3 bgzip; do command -v "$t" >/dev/null || die "$t not on PATH"; done
python3 -c "import pysam" 2>/dev/null || die "pysam missing from '$ENV_NAME'"

mkdir -p "$OUTDIR"
OUTDIR="$(readlink -f "$OUTDIR")"

# ---- align_reads_to_host -> host_sam_to_bam -> remove_host_dna -> non_host_reads ----
# Verbatim TELSVirus commands, piped rather than via intermediate SAM. -f 4 keeps reads UNMAPPED
# to the host; with --secondary=no any host-matching read has a mapped primary and is dropped.
SEL_READS="$READS"
if [ "$SKIP_HOST" = 0 ]; then
  NONHOST="$OUTDIR/non_host.fastq.gz"
  if [ ! -s "$NONHOST" ]; then
    log "removing host reads ($(basename "$HOST"))"
    minimap2 --secondary=no -t "$THREADS" -a "$HOST" "$READS" 2>/dev/null \
      | samtools view -Sb - \
      | samtools sort -@ "$THREADS" -o "$OUTDIR/host_sorted.bam" - || die "host alignment failed"
    samtools index "$OUTDIR/host_sorted.bam"
    samtools view -h -F 2048 -b "$OUTDIR/host_sorted.bam" | samtools idxstats - > "$OUTDIR/host.idxstats"
    samtools view -h -f 4 -b "$OUTDIR/host_sorted.bam" -o "$OUTDIR/host_removed.bam"
    samtools fastq "$OUTDIR/host_removed.bam" 2>/dev/null | bgzip -@ "$THREADS" -c > "$NONHOST.tmp" \
      && mv "$NONHOST.tmp" "$NONHOST" || die "non-host read extraction failed"
    rm -f "$OUTDIR/host_sorted.bam" "$OUTDIR/host_sorted.bam.bai" "$OUTDIR/host_removed.bam"
  else
    log "host removal cached"
  fi
  in_n=$(zcat -f "$READS" | awk 'NR%4==1' | wc -l); out_n=$(zcat "$NONHOST" | awk 'NR%4==1' | wc -l)
  log "non-host reads: $out_n of $in_n ($(awk -v a="$out_n" -v b="$in_n" 'BEGIN{printf "%.1f", 100*a/b}')%)"
  SEL_READS="$NONHOST"
else
  log "WARNING: --skip-host-removal: selecting from reads as given (not TELSVirus-faithful)"
fi

# ---- viral_bed ----
BED="$OUTDIR/all_viral_targets.bed"
if [ ! -s "$BED" ]; then
  log "building BED from panel"
  [ -s "$REF.fai" ] || samtools faidx "$REF" || die "faidx failed"
  awk '{print $1"\t0\t"$2}' "$REF.fai" > "$BED"
fi
log "panel: $(wc -l < "$BED") references"

# ---- align_to_viruses_with_secondary ----
# No --secondary=no here, and -f 0 --q-occ-frac 0 disable minimap2's repetitive-minimiser
# filtering. That is deliberate: selection needs every near-identical reference scored.
BAM="$OUTDIR/viruses_sorted_sftclp.bam"
# Rebuild when the selection reads are newer than the cached BAM: otherwise a BAM made from
# un-host-filtered reads by an earlier run would be silently reused.
if [ ! -s "$BAM" ] || [ "$SEL_READS" -nt "$BAM" ]; then
  rm -f "$BAM" "$BAM.bai" "$OUTDIR/sample.mpileup"
  RAW="$OUTDIR/viruses_sorted.bam"
  if [ ! -s "$RAW" ]; then
    log "aligning non-host reads to the full panel"
    minimap2 --q-occ-frac 0 -f 0 -t "$THREADS" -a "$REF" "$SEL_READS" 2>/dev/null \
      | samtools view -Sb - \
      | samtools sort -@ "$THREADS" -o "$RAW" - || die "panel alignment failed"
    samtools index -@ "$THREADS" "$RAW"
  fi
  log "soft-clip filter (cutoff $CUTOFF)"
  python3 "$TELS/sftclipper.py" --cutoff "$CUTOFF" --bam "$RAW" --outfile "$BAM" || die "sftclipper failed"
  samtools index -@ "$THREADS" "$BAM"
  rm -f "$RAW" "$RAW.bai"
fi

# ---- mpileup ----
PILEUP="$OUTDIR/sample.mpileup"
if [ ! -s "$PILEUP" ] || [ "$BAM" -nt "$PILEUP" ]; then
  log "mpileup"
  samtools mpileup --output-QNAME "$BAM" 2>/dev/null | awk '{print $1"\t"$4}' > "$PILEUP" \
    || die "mpileup failed"
fi

# ---- find_viral_targets ----
log "selecting targets (>80% horizontal coverage, best accession per virus)"
python3 "$TELS/find_viral_targets.py" \
  --mpileup "$PILEUP" --bed "$BED" --strains "$STRAIN_DB" \
  --logfile "$OUTDIR/viral_targets.log" --outfile "$OUTDIR/targets.bed" || die "target selection failed"

cut -f1 "$OUTDIR/targets.bed" | sort -u > "$OUTDIR/targets.txt"
n=$(wc -l < "$OUTDIR/targets.txt")
log "selected $n target(s):"
while read -r a; do
  printf '    %-16s %s\n' "$a" "$(awk -F'\t' -v k="$a" '$1==k{printf "%s  cov=%.1f%%  depth=%.1f",$2,$3,$4}' "$OUTDIR/viral_targets.log")"
done < "$OUTDIR/targets.txt"
log "wrote $OUTDIR/targets.txt"
exit 0
