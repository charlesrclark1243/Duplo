#!/usr/bin/env bash
# =============================================================================
# Choose which viruses are present in a sample, using TELSVirus's own selection logic.
#
# This reproduces the TELSVirus Snakefile chain outside Snakemake, calling the SAME scripts
# (copied byte-identical into experiments/common/telsvirus/), so Duplo and TELSVirus select the
# same targets from the same reads:
#
#   viral_bed                      panel .fai -> BED of every reference and its length
#   align_to_viruses_with_secondary  minimap2 --q-occ-frac 0 -f 0, secondaries KEPT
#   viruses_sam_to_bam               sort, then sftclipper.py --cutoff 0.5
#   mpileup                          samtools mpileup --output-QNAME | awk '{print $1"\t"$4}'
#   find_viral_targets               >80% horizontal coverage, then ONE accession per virus
#
# Two details make this work where a plain panel alignment would not:
#
#   Secondary alignments are kept on purpose. Near-identical references would otherwise split a
#   virus's reads and none of the copies would reach 80% coverage. With secondaries every copy
#   is scored, so redundancy cannot hide a virus that is present.
#
#   find_viral_targets.py groups by the VIRUS NAME in the strain db and returns the single best
#   accession per virus, ranked by coverage then depth. That is why the output is a handful of
#   targets rather than hundreds: on apr03/bc01 the per-reference sweep produced 942 successful
#   references spanning only 3 viruses, 925 of them PRRSV reconstructing one population 925
#   times. Selection collapses that to one reference per virus.
#
# The trade-off is explicit: one accession per virus means co-infecting strains of the SAME virus
# collapse to a single reference, and resolving them becomes RVHaplo's job rather than the
# aligner's. State that in any methods section.
#
# Usage:
#   select_targets.sh --reads S.fastq.gz --ref panel.fasta --strain-db db.tsv --outdir DIR
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
TELS="$REPO/experiments/common/telsvirus"

READS=""; REF=""; STRAIN_DB=""; OUTDIR=""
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

command -v conda >/dev/null || die "conda not on PATH"
CONDA_BASE="$(conda info --base)" || die "could not locate conda"
if [ "${CONDA_DEFAULT_ENV:-}" != "$ENV_NAME" ]; then
  set +u; . "$CONDA_BASE/etc/profile.d/conda.sh"; conda activate "$ENV_NAME"; rc=$?; set -u
  [ "$rc" -eq 0 ] || die "could not activate conda env '$ENV_NAME'"
fi
for t in minimap2 samtools python3; do command -v "$t" >/dev/null || die "$t not on PATH"; done
python3 -c "import pysam" 2>/dev/null || die "pysam missing from '$ENV_NAME'"

mkdir -p "$OUTDIR"
OUTDIR="$(readlink -f "$OUTDIR")"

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
if [ ! -s "$BAM" ]; then
  RAW="$OUTDIR/viruses_sorted.bam"
  if [ ! -s "$RAW" ]; then
    log "aligning to the full panel, secondaries kept"
    minimap2 --q-occ-frac 0 -f 0 -t "$THREADS" -a "$REF" "$READS" 2>/dev/null \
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
if [ ! -s "$PILEUP" ]; then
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
