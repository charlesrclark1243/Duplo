#!/usr/bin/env bash
# =============================================================================
# Reference-degradation ablation for the coordinate-based deduplicators.
#
# The main benchmark aligns reads to the exact sequences they were simulated from, which is the
# best case for Picard, samtools markdup and FastDup. Here the same reads are aligned to viral
# panels from which the source genomes, and then increasingly distant relatives of them, have been
# removed (build_degraded_panel.py), and the three markers are rerun on each. The host genome is
# kept complete in every tier: a host reference is normally available in practice.
#
#   full   nothing removed (reproduces the main benchmark's viral+host condition)
#   exact  source genomes and exact copies removed
#   id99   everything >= 99% identical to a source removed
#   id97   ... >= 97%
#   id95   ... >= 95%
#
# Duplo is not rerun: it uses no reference, so its results are those of the main benchmark on the
# same library, at every tier.
#
#   bash experiments/ablations/run_degraded_reference.sh --dataset LIB --profile-threads 16
#
# Flags:
#   --dataset DIR      library with acc0{90,95,99}/{dedup.fq.gz,truth.tsv} (+ host.fna)   (required)
#   --viral-panel F    full viral panel (default datagen/inputs/allvirusgenomes_...fasta)
#   --host F           host genome FASTA (default <dataset>/host.fna)
#   --outdir DIR       default results/degraded_reference/<dataset basename>
#   --tiers LIST       default full,exact,id99,id97,id95
#   --accs LIST        default acc090,acc095,acc099
#   --threads N        default 16
#   --keep             keep the per-tier reference, index and BAMs (tens of GB per tier)
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
MARKDUP="$REPO/experiments/synthetic/markdup.sh"

DATASET=""; VIRAL_PANEL="$REPO/experiments/synthetic/datagen/inputs/allvirusgenomes_poly-a_removed_hand_edit.fasta"
HOST=""; OUTDIR=""; TIERS="full,exact,id99,id97,id95"; ACCS="acc090,acc095,acc099"
THREADS=16; KEEP=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --dataset)     DATASET="$2"; shift 2 ;;
        --viral-panel) VIRAL_PANEL="$2"; shift 2 ;;
        --host)        HOST="$2"; shift 2 ;;
        --outdir)      OUTDIR="$2"; shift 2 ;;
        --tiers)       TIERS="$2"; shift 2 ;;
        --accs)        ACCS="$2"; shift 2 ;;
        --threads)     THREADS="$2"; shift 2 ;;
        --keep)        KEEP=1; shift ;;
        -h|--help)     sed -n '2,31p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done
log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -n "$DATASET" ] && [ -d "$DATASET" ] || die "--dataset missing or not a directory"
DATASET="$(readlink -f "$DATASET")"
[ -n "$HOST" ] || HOST="$DATASET/host.fna"
[ -s "$HOST" ] || die "host genome not found: $HOST (pass --host)"
[ -s "$VIRAL_PANEL" ] || die "viral panel not found: $VIRAL_PANEL (pass --viral-panel)"
[ -n "$OUTDIR" ] || OUTDIR="$REPO/results/degraded_reference/$(basename "$DATASET")"
IFS=',' read -ra TLIST <<< "$TIERS"
IFS=',' read -ra ALIST <<< "$ACCS"
for a in "${ALIST[@]}"; do
    [ -s "$DATASET/$a/dedup.fq.gz" ] && [ -s "$DATASET/$a/truth.tsv" ] || die "$DATASET/$a incomplete"
done
for t in minimap2 samtools picard python3; do command -v "$t" >/dev/null || die "$t not on PATH"; done
command -v fastdup >/dev/null || log "fastdup not on PATH: FastDup rows will be missing"
mkdir -p "$OUTDIR"

{
    echo "date:        $(date -Iseconds) on $(hostname)"
    echo "commit:      $(git -C "$REPO" rev-parse HEAD)"
    echo "dataset:     $DATASET"
    echo "viral panel: $(readlink -f "$VIRAL_PANEL") md5 $(md5sum < "$VIRAL_PANEL" | cut -d' ' -f1)"
    echo "host:        $(readlink -f "$HOST")"
    echo "tiers:       $TIERS"
    echo "minimap2:    $(minimap2 --version)"
} > "$OUTDIR/PROVENANCE.txt"

# ---- 1. degraded panels (fast: one genome-to-genome alignment) -------------------------
PANELS="$OUTDIR/panels"
if [ ! -s "$PANELS/summary.tsv" ]; then
    log "building degraded panels"
    python3 "$HERE/build_degraded_panel.py" --truth "$DATASET/${ALIST[0]}/truth.tsv" \
        --viral-panel "$VIRAL_PANEL" --outdir "$PANELS" --threads "$THREADS" \
        || die "panel construction failed"
fi

# ---- 2. per tier: reference -> index -> align -> mark -> score --------------------------
for tier in "${TLIST[@]}"; do
    TD="$OUTDIR/$tier"; mkdir -p "$TD"
    [ -s "$PANELS/panel_${tier}.fasta" ] || die "no panel for tier '$tier'"
    if [ -s "$OUTDIR/scores_${tier}.tsv" ]; then log "$tier: scored already, skipping"; continue; fi
    REF="$TD/ref.fasta"
    samtools faidx "$PANELS/panel_${tier}.fasta"
    if [ ! -s "$REF.map-ont.mmi" ]; then
        log "$tier: reference + index"
        cat "$PANELS/panel_${tier}.fasta" "$HOST" > "$REF"
        THREADS="$THREADS" bash "$MARKDUP" - - "$REF" index || die "$tier: index failed"
    fi
    for a in "${ALIST[@]}"; do
        log "$tier $a: align + mark"
        THREADS="$THREADS" MARKDUP_TOOLS="picard,samtools,fastdup" \
            bash "$MARKDUP" "$DATASET/$a/dedup.fq.gz" "$TD/$a" "$REF" all \
            > "$TD/${a}_markdup.log" 2>&1 || log "  $tier $a: markdup FAILED (see $TD/${a}_markdup.log)"
    done
    log "$tier: scoring"
    python3 "$HERE/score_degraded.py" --dataset "$DATASET" --tier-dir "$TD" --tier "$tier" \
        --panel-fai "$PANELS/panel_${tier}.fasta.fai" --accs "$ACCS" \
        --tsv "$OUTDIR/scores_${tier}.tsv" || die "$tier: scoring failed"
    if [ "$KEEP" != 1 ]; then
        # Only the scores and the small dups lists are needed afterwards.
        rm -f "$REF" "$REF.map-ont.mmi" "$TD"/*.bam "$TD"/*.bai
    fi
done

# ---- 3. combined table -------------------------------------------------------------------
{ head -1 "$OUTDIR/scores_${TLIST[0]}.tsv"
  for tier in "${TLIST[@]}"; do tail -n +2 "$OUTDIR/scores_${tier}.tsv"; done
} > "$OUTDIR/DEGRADED.tsv"
cp "$PANELS/summary.tsv" "$OUTDIR/PANELS.tsv"
SCORE_FILES=(); for tier in "${TLIST[@]}"; do SCORE_FILES+=("$OUTDIR/scores_${tier}.tsv"); done
python3 "$HERE/score_degraded.py" --summarize "${SCORE_FILES[@]}" | tee "$OUTDIR/DEGRADED.txt"
echo; column -t "$OUTDIR/PANELS.tsv" | tee -a "$OUTDIR/DEGRADED.txt"
log "done -> $OUTDIR/DEGRADED.tsv"
