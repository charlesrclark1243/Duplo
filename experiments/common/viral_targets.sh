#!/usr/bin/env bash
# Per-accession genome fraction and mean depth for a set of reads, using the TELSVirus
# pipeline's own target-selection step.
#
# This is the machinery behind Table 2 of the TELSVirus paper (doi 10.1093/molbev/msaf261):
# reads are aligned to the full viral panel, soft-clip filtered, piled up, and every panel
# accession is scored as
#
#     HorizontalCov = covered positions / genome length * 100
#     MeanDepth     = summed depth / genome length
#
# Accessions above 80% horizontal coverage are the "selected targets"; find_viral_targets.py
# additionally keeps only the best-covered accession per virus (grouping by the strain name in
# the strain database), which is what makes "mean depth on the selected target" a single number
# per virus rather than one per reference genome.
#
# Why this exists: comparing deduplicators on a panel of many near-identical genomes (e.g. 415
# PRRSV references) cannot be done per-reference -- reads scatter across strains, so no single
# reference's coverage is meaningful, and pooling them all onto one reference conflates
# divergent strains. Selecting a target the way the pipeline selects it avoids both.
#
# find_viral_targets.py and add_viral_segments.py are byte-for-byte copies of
# TELSVirus/workflow/scripts/; sftclipper.py is the copy already in experiments/titrations/.
# The alignment, filtering and pileup commands below mirror TELSVirus's viral_alignment.smk
# and find_viral_targets.smk rules exactly, including their default samtools/minimap2 flags.
#
# Usage:
#   viral_targets.sh --reads R.fastq.gz --viral-genomes panel.fasta --strain-db strain_db.tsv \
#                    --outdir DIR --prefix NAME [--host-genome host.fna.gz] [--threads N]
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

READS=""; PANEL=""; STRAIN_DB=""; OUTDIR=""; PREFIX=""
HOST_GENOME=""; THREADS=8; SFTCLP_CUTOFF="0.5"; EMAIL=""; KEEP_BAM=0; DEFAULT_STRAIN=""
# samtools mpileup caps per-file depth at 8000 by DEFAULT. That cap is not a clamp on the
# reported number -- it discards reads once a position is full, and a long read discarded at its
# deep start position loses its coverage of every position downstream. Undeduplicated TELSeq
# libraries reach 41,872x here, so the cap silently removed reads from exactly the arms that had
# not deduplicated, understating their depth 2.5-fold and their genome fraction by ~2.3 points,
# while leaving deduplicated arms untouched. Measured at apr03/bc05: mean depth 2016.9 capped
# vs 4967.0 uncapped; genome fraction 92.84% vs 95.13%, the latter identical to the arm that
# never hit the cap. Default 8000 (samtools' own), so results are comparable with TELSVirus's
# published numbers (Table 2), which carry the cap. Pass --pileup-max-depth 0 for unlimited.
PILEUP_MAX_DEPTH=8000
SFTCLIPPER="$HERE/../titrations/sftclipper.py"

die() { echo "error: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

usage() {
    sed -n '2,30p' "${BASH_SOURCE[0]}" | sed 's/^# \?//'
    cat >&2 <<'EOF'

Options:
  --reads FILE           reads to score (FASTQ or FASTQ.GZ). Required.
  --viral-genomes FILE   viral panel FASTA -- the same panel the strain db keys on. Required.
  --strain-db FILE       accession<TAB>virus-name table. Required.
  --default-strain NAME  virus name for panel sequences missing from --strain-db. Needed for a
                         panel the strain db does not key on -- e.g. the PRRSV-only titration
                         reference, whose 415 MVDL-PRRSv-* sequences appear in no strain db.
                         Because the strain name is the grouping key, passing one pools the
                         panel into a single virus and yields one selected target; omitting it
                         leaves every reference its own group.
  --outdir DIR           where outputs land. Required.
  --prefix NAME          output basename, e.g. "duplo_bc01". Required.
  --host-genome FILE     if given, host reads are removed first, as the pipeline does.
                         Omitting it is safe for coverage (host reads that do not align to the
                         panel contribute nothing) but is a deviation -- it is recorded in the
                         run's .provenance file either way.
  --threads N            default 8
  --sftclp-cutoff F      soft-clip filter cutoff, default 0.5 (the pipeline default)
  --pileup-max-depth N   samtools mpileup per-file depth cap, default 8000 (samtools' own
                         default, as in TELSVirus's published numbers). The cap DISCARDS reads
                         above that depth rather than clamping the reported value, so it
                         penalises undeduplicated libraries -- see the note beside
                         PILEUP_MAX_DEPTH. Pass 0 for unlimited.
  --email ADDR           run add_viral_segments.py to annotate serotype/strain/segment from
                         NCBI. Off by default: it needs network access and does not affect the
                         four Table 2 columns.
  --sftclipper FILE      path to sftclipper.py (default: ../titrations/sftclipper.py)
  --keep-bam             retain the sorted/soft-clipped BAMs and the pileup
  -h, --help             this message
EOF
    exit "${1:-0}"
}

while [ $# -gt 0 ]; do
    case "$1" in
        --reads)          READS="$2"; shift 2 ;;
        --viral-genomes)  PANEL="$2"; shift 2 ;;
        --strain-db)      STRAIN_DB="$2"; shift 2 ;;
        --default-strain) DEFAULT_STRAIN="$2"; shift 2 ;;
        --outdir)         OUTDIR="$2"; shift 2 ;;
        --prefix)         PREFIX="$2"; shift 2 ;;
        --host-genome)    HOST_GENOME="$2"; shift 2 ;;
        --threads)        THREADS="$2"; shift 2 ;;
        --sftclp-cutoff)  SFTCLP_CUTOFF="$2"; shift 2 ;;
        --pileup-max-depth) PILEUP_MAX_DEPTH="$2"; shift 2 ;;
        --email)          EMAIL="$2"; shift 2 ;;
        --sftclipper)     SFTCLIPPER="$2"; shift 2 ;;
        --keep-bam)       KEEP_BAM=1; shift ;;
        -h|--help)        usage 0 ;;
        *)                echo "unknown argument: $1" >&2; usage 1 ;;
    esac
done

[ -n "$READS" ]     || die "--reads is required"
[ -n "$PANEL" ]     || die "--viral-genomes is required"
[ -n "$STRAIN_DB" ] || die "--strain-db is required"
[ -n "$OUTDIR" ]    || die "--outdir is required"
[ -n "$PREFIX" ]    || die "--prefix is required"
[ -f "$READS" ]     || die "reads not found: $READS"
[ -f "$PANEL" ]     || die "viral panel not found: $PANEL"
[ -f "$STRAIN_DB" ] || die "strain db not found: $STRAIN_DB"
[ -f "$SFTCLIPPER" ] || die "sftclipper.py not found: $SFTCLIPPER (pass --sftclipper)"
[ -z "$HOST_GENOME" ] || [ -f "$HOST_GENOME" ] || die "host genome not found: $HOST_GENOME"

for t in minimap2 samtools python3; do
    command -v "$t" >/dev/null 2>&1 || die "$t not on PATH"
done

# A git-lfs pointer is a ~130-byte text file that minimap2 will happily index into an empty
# reference, yielding zero alignments and a silently all-zero table. Catch it here instead.
for f in "$PANEL" "$STRAIN_DB"; do
    if head -c 40 "$f" | grep -q "^version https://git-lfs"; then
        die "$f is an unfetched git-lfs pointer; run 'git lfs pull' first"
    fi
done

# Duplicate sequence names make samtools reject the SAM header outright ("Duplicate entry ... in
# sam header"), and the failure surfaces three pipes downstream as "fail to read the header from
# -", which points at nothing useful. Catch it here and name the offending records.
_dupnames="$(grep '^>' "$PANEL" | sed 's/^>//; s/[ \t].*//' | sort | uniq -d)"
if [ -n "$_dupnames" ]; then
    echo "error: $PANEL has duplicate sequence names; samtools cannot build a header from it:" >&2
    echo "$_dupnames" | head -20 | sed 's/^/  /' >&2
    echo "  ($(echo "$_dupnames" | wc -l) duplicated name(s) total)" >&2
    echo "  Deduplicate by name first, keeping the first record of each name." >&2
    exit 1
fi

mkdir -p "$OUTDIR"
WORK="$OUTDIR/$PREFIX"

# ---------------------------------------------------------------------------------------------
# all_viral_targets.bed: accession<TAB>0<TAB>length, straight from the panel's .fai.
# Mirrors TELSVirus's viral_bed rule. Cached per panel, since it is identical for every sample.
# ---------------------------------------------------------------------------------------------
BED="$OUTDIR/all_viral_targets.bed"
if [ ! -s "$BED" ]; then
    log "building $BED from $(basename "$PANEL")"
    samtools faidx "$PANEL" -o "$WORK.panel.fai"
    awk 'BEGIN{OFS="\t"}{print $1, 0, $2}' "$WORK.panel.fai" > "$BED"
    rm -f "$WORK.panel.fai"
fi

# ---------------------------------------------------------------------------------------------
# Host removal (optional), then viral alignment -- same flags as the pipeline's rules.
# ---------------------------------------------------------------------------------------------
VIRAL_INPUT="$READS"
if [ -n "$HOST_GENOME" ]; then
    log "$PREFIX: host removal"
    minimap2 --secondary=no -t "$THREADS" -a "$HOST_GENOME" "$READS" \
        | samtools view -Sb - | samtools sort -@ "$THREADS" -o "$WORK.host.bam"
    samtools view -h -f 4 -b "$WORK.host.bam" \
        | samtools fastq - 2>/dev/null | gzip -c > "$WORK.non_host.fastq.gz"
    rm -f "$WORK.host.bam"
    VIRAL_INPUT="$WORK.non_host.fastq.gz"
fi

log "$PREFIX: aligning to viral panel"
minimap2 --secondary=no --q-occ-frac 0 -f 0 -t "$THREADS" -a "$PANEL" "$VIRAL_INPUT" \
    | samtools view -h -F 2048 -Sb - \
    | samtools sort -@ "$THREADS" -o "$WORK.viruses_sorted.bam"
samtools index -@ "$THREADS" "$WORK.viruses_sorted.bam"
[ -n "$HOST_GENOME" ] && [ "$KEEP_BAM" = 0 ] && rm -f "$WORK.non_host.fastq.gz"

log "$PREFIX: soft-clip filter (cutoff $SFTCLP_CUTOFF)"
python3 "$SFTCLIPPER" --cutoff "$SFTCLP_CUTOFF" \
    --bam "$WORK.viruses_sorted.bam" --outfile "$WORK.sftclp.bam"
samtools index -@ "$THREADS" "$WORK.sftclp.bam"
rm -f "$WORK.viruses_sorted.bam" "$WORK.viruses_sorted.bam.bai"

# ---------------------------------------------------------------------------------------------
# Pileup and target selection, following TELSVirus's mpileup / find_viral_targets rules.
# samtools mpileup defaults are load-bearing here (min-BQ 13, secondary/dup exclusion) and are
# not overridden -- with ONE deliberate exception, the per-file depth cap, which is not a
# measurement choice but a memory guard that drops reads and biases against high-coverage arms.
# See PILEUP_MAX_DEPTH above (default 8000, samtools' own); pass --pileup-max-depth 0 for unlimited.
# ---------------------------------------------------------------------------------------------
log "$PREFIX: pileup"
# One pileup pass feeds two consumers: the accession/depth pairs find_viral_targets.py expects,
# and a per-position track for coverage profiles (Figure 4 of the TELSVirus paper plots genome position
# against depth). Splitting it here avoids a second alignment just to get positions back.
samtools mpileup -d "$PILEUP_MAX_DEPTH" --output-QNAME "$WORK.sftclp.bam" \
    | awk -v dt="$WORK.depth_all.tsv" 'BEGIN{OFS="\t"}
           {print $1, $2, $4 > dt; print $1"\t"$4}' - > "$WORK.mpileup"

log "$PREFIX: scoring targets"
python3 "$HERE/find_viral_targets.py" \
    --mpileup "$WORK.mpileup" \
    --bed "$BED" \
    --strains "$STRAIN_DB" \
    ${DEFAULT_STRAIN:+--default-strain "$DEFAULT_STRAIN"} \
    --logfile "${WORK}_viral_targets.log" \
    --outfile "${WORK}_viral_targets.bed"

if [ -n "$EMAIL" ]; then
    log "$PREFIX: annotating segments via NCBI"
    python3 "$HERE/add_viral_segments.py" --infile "${WORK}_viral_targets.log" --email "$EMAIL"
fi

awk -F'\t' '{ if($3 > 80.0) print}' "${WORK}_viral_targets.log" \
    > "${WORK}_selected_viral_targets.log"

# Trim the per-position track: the full-panel version is mostly references holding a handful of
# stray reads, and it is written once per tool per titration point.
#
# Kept: every accession over the 80% threshold, PLUS the best-covered accession for each virus
# regardless of coverage. That second clause matters for a dilution series -- once the virus
# falls below 80% it drops out of the selected list, and keeping only the selected accessions
# would erase the coverage profile at exactly the dilutions the experiment is about. One
# accession per virus is a bounded addition.
awk -F'\t' '
  NR==FNR {
      if (FNR==1 || $1 == "Accession") next
      if ($3+0 > 80.0) keep[$1]=1
      if (!($2 in bestcov) || $3+0 > bestcov[$2]) { bestcov[$2]=$3+0; bestacc[$2]=$1 }
      next
  }
  FNR==1 { for (s in bestacc) keep[bestacc[s]]=1 }
  ($1 in keep)
' "${WORK}_viral_targets.log" "$WORK.depth_all.tsv" > "${WORK}_depth.tsv" || true
[ "$KEEP_BAM" = 1 ] || rm -f "$WORK.depth_all.tsv"

if [ "$KEEP_BAM" = 0 ]; then
    rm -f "$WORK.sftclp.bam" "$WORK.sftclp.bam.bai" "$WORK.sftclp_REMOVED.bam" "$WORK.mpileup"
fi

# Record exactly how these numbers were produced, so a table built from them is auditable.
cat > "${WORK}.provenance" <<EOF
reads	$(readlink -f "$READS")
panel	$(readlink -f "$PANEL")
strain_db	$(readlink -f "$STRAIN_DB")
default_strain	${DEFAULT_STRAIN:-NONE}
host_removal	$([ -n "$HOST_GENOME" ] && readlink -f "$HOST_GENOME" || echo "SKIPPED")
sftclp_cutoff	$SFTCLP_CUTOFF
pileup_max_depth	$PILEUP_MAX_DEPTH$([ "$PILEUP_MAX_DEPTH" = 0 ] && echo " (unlimited)")
segments_annotated	$([ -n "$EMAIL" ] && echo yes || echo no)
minimap2	$(minimap2 --version 2>&1 | head -1)
samtools	$(samtools --version 2>&1 | head -1)
date	$(date -Iseconds)
EOF

n_sel=$(awk 'NR>1' "${WORK}_selected_viral_targets.log" | wc -l)
log "$PREFIX: done -- $n_sel selected target(s) above 80% horizontal coverage"
