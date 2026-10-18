#!/usr/bin/env bash
# =============================================================================
# Coordinate markers (Picard, samtools markdup, FastDup) against viral panel + HOST reference.
#
# The main benchmarks align to the TELSVirus viral panel only, so host-background (BG) reads
# never map and those tools cannot recover a single background duplicate. This reruns them
# against the exact sequence set the reads were simulated from -- refs_combined.fa, which
# datagen/run_pipeline.sh builds as `cat <viral panel> <Sus scrofa Sscrofa11.1>` -- as a
# separate condition. Viral-only outputs are never touched:
#
#   full 1M  : results/full_1m/markdup_hostref/{acc}.*     -> results/full_1m/markdup_hostref/SCORES_hostref.tsv
#   gradient : $CHAIN/<cell>/pos_{acc}.hostref.*          -> "Picard (viral+host)" etc. rows in
#              results/gradient/gradient_scores_moderate.tsv; loose/strict are re-scored too
#              (every TSV backed up first)
#
# Same aligner, preset and markers as the viral-only runs (markdup.sh); only the reference differs.
#
#   bash experiments/synthetic/run_markdup_hostref.sh                 # index + full + gradient + score
#   PARTS=gradient JOBS=6 bash experiments/synthetic/run_markdup_hostref.sh
#
# PARTS: comma list of index,full,gradient,score (default: all four).
# JOBS : gradient cells aligned in parallel. EACH minimap2 loads the whole host index
#        (~7-8 GB), so JOBS x ~9 GB must fit in memory. Building the index needs ~12-16 GB.
# FORCE=1 redoes cells whose outputs already exist (default: skip them, so a preempted job
#        can simply be resubmitted).
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
WORKSPACE="$(dirname "$REPO")"

DATASET="${DATASET:-$WORKSPACE/data/Synth_rampsim_v2}"
CHAIN="${CHAIN:-$WORKSPACE/data/Synth_chain}"
COMBINED_REF="${COMBINED_REF:-$DATASET/refs_combined.fa}"
FULL_OUT="${FULL_OUT:-$REPO/results/full_1m/markdup_hostref}"
GRAD_OUT="${GRAD_OUT:-$REPO/results/gradient}"
PARTS="${PARTS:-index,full,gradient,score}"
JOBS="${JOBS:-4}"
THREADS="${THREADS:-8}"
FORCE="${FORCE:-0}"
# score_gradient.py finds TLS-BLAT's outputs through this; unset, the moderate re-score below
# would silently lose every TLS row.
export TELSVIRUS_REPO="${TELSVIRUS_REPO:-$WORKSPACE/TELSVirus}"
export THREADS

part() { [[ ",$PARTS," == *",$1,"* ]]; }
log() { echo "[$(date +%H:%M:%S)] $*"; }

[ "$(head -c 1 "$COMBINED_REF" 2>/dev/null)" = ">" ] || {
    echo "ERROR: $COMBINED_REF missing or not a FASTA." >&2
    echo "  It is written by datagen/run_pipeline.sh (viral panel + host); set COMBINED_REF=." >&2
    exit 1; }
IDX="${COMBINED_REF}.map-ont.mmi"   # where markdup.sh looks for it

# A leading '>' does not make a complete reference: a copy of refs_combined.fa truncated
# mid-host (viral panel + chr1 + part of chr2) indexes and aligns without complaint, and the
# "viral + host" condition then silently loses most background reads. Require (a) a trailing
# newline and (b) every sequence the reads were simulated from to be present -- the truth
# tables name each read's source seq_id, so a missing one is a hard error.
if [ "${SKIP_REF_CHECK:-0}" != "1" ]; then
    [ "$(tail -c 1 "$COMBINED_REF" | od -An -c | tr -d ' ')" = '\n' ] || {
        echo "ERROR: $COMBINED_REF does not end in a newline -- almost certainly truncated." >&2
        exit 1; }
    truths=()
    part gradient && truths+=("$CHAIN"/*/truth/acc0*.truth.tsv)
    part full && truths+=("$DATASET"/acc0*/truth.tsv)
    if [ "${#truths[@]}" -gt 0 ]; then
        log "checking every simulated source sequence is in $COMBINED_REF ..."
        missing="$(comm -23 \
            <(awk -F'\t' 'FNR>1 {print $6}' "${truths[@]}" 2>/dev/null | sort -u) \
            <(grep '^>' "$COMBINED_REF" | awk '{print substr($1,2)}' | sort -u))"
        if [ -n "$missing" ]; then
            echo "ERROR: $(echo "$missing" | wc -l) source sequence(s) the reads came from are" \
                 "missing from $COMBINED_REF (e.g. $(echo "$missing" | head -3 | tr '\n' ' '))." >&2
            echo "  Rebuild it: cat <viral panel> <host.fna> > refs_combined.fa" >&2
            exit 1
        fi
    fi
fi

# ---- index (once; the parallel aligners below would otherwise race to write it) ----
if part index; then
    if [ -f "$IDX" ]; then
        log "index exists: $IDX"
    else
        log "building $IDX (minimap2 -x map-ont) ..."
        bash "$HERE/markdup.sh" - - "$COMBINED_REF" index
        [ -s "$IDX" ] || { echo "ERROR: index build failed ($IDX)" >&2; exit 1; }
    fi
fi
# Only aligning needs the index; PARTS=score runs where the gradient lives, which may not have it.
if part full || part gradient; then
    [ -s "$IDX" ] || { echo "ERROR: $IDX not built; run with PARTS including 'index'." >&2; exit 1; }
fi

# ---- full 1M dataset, one accuracy at a time (each BAM is multi-GB) ----
if part full; then
    mkdir -p "$FULL_OUT"
    for acc in acc090 acc095 acc099; do
        if [ -s "$FULL_OUT/$acc.fastdup_dups.txt" ] && [ "$FORCE" != "1" ]; then
            log "full $acc: done, skipping"; continue
        fi
        log "full $acc: align + mark"
        bash "$HERE/markdup.sh" "$DATASET/$acc/dedup.fq.gz" "$FULL_OUT/$acc" "$COMBINED_REF" all \
            || log "  full $acc FAILED"
    done
fi

# ---- 130 gradient cells x 3 accuracies ----
if part gradient; then
    [ -f "$CHAIN/grid.tsv" ] || { echo "ERROR: $CHAIN/grid.tsv missing" >&2; exit 1; }
    log "gradient: aligning cells ($JOBS parallel x $THREADS threads)"
    awk -F'\t' 'NR>1{print $1}' "$CHAIN/grid.tsv" | while read -r lbl; do
        for acc in acc090 acc095 acc099; do
            pfx="$CHAIN/$lbl/pos_${acc}.hostref"
            [ -s "$CHAIN/$lbl/reads/$acc/reads.fq.gz" ] || continue
            # markdup.sh writes an empty dups file when nothing is flagged, so test the
            # metrics file (always written) for "done", not the dups list.
            [ -s "${pfx}.fastdup_metrics.txt" ] && [ "$FORCE" != "1" ] && continue
            printf '%s\t%s\n' "$CHAIN/$lbl/reads/$acc/reads.fq.gz" "$pfx"
        done
    done | xargs -P "$JOBS" -L 1 bash -c \
        'bash "$0" "$1" "$2" "'"$COMBINED_REF"'" all > "$2.log" 2>&1 || echo "  FAILED: $2 (see $2.log)"' \
        "$HERE/markdup.sh"
    n=$(ls "$CHAIN"/*/pos_acc0*.hostref.fastdup_metrics.txt 2>/dev/null | wc -l)
    log "gradient: $n / $(( $(awk 'END{print NR-1}' "$CHAIN/grid.tsv") * 3 )) cell x accuracy done"
fi

# ---- score ----
if part score; then
    if ls "$FULL_OUT"/acc0*.sorted.bam >/dev/null 2>&1; then
        # Only the markdup group is scored; everything else is excluded, so the file holds the
        # viral+host condition alone and the viral-only SCORES.tsv files are left as they are.
        log "scoring full 1M -> $FULL_OUT/SCORES_hostref.tsv"
        python3 "$HERE/score_full_1m.py" --dataset "$DATASET" --markdup-dir "$FULL_OUT" \
            --duplo-dir /dev/null \
            --exclude duplo,telsvirus,pbmarkdup,fastx,cdhitdup,seqkit,clumpify,triededup,dupaway \
            --tsv "$FULL_OUT/SCORES_hostref.tsv" | tee "$FULL_OUT/SCORES_hostref.txt"
    fi
    # Coordinate markers have no setting-dependent parameter, so they are scored under moderate
    # and every setting's figure picks them up from the moderate TSV. loose/strict are re-scored
    # too so every table carries the current scorer's fixes (empty TLS-BLAT duplicates.txt
    # counted, Clumpify read-level only), not just the one that gained the new rows.
    MOD="$GRAD_OUT/gradient_scores_moderate.tsv"
    # Re-score only where the gradient was already scored. A machine without the moderate TSV
    # does not hold the other tools' gradient outputs (Duplo, TLS-BLAT, baselines), so scoring
    # there would write tables with the coordinate markers alone. Copy the pos_*.hostref.*
    # outputs back to where the gradient lives and run PARTS=score there instead.
    if [ ! -s "$MOD" ]; then
        log "no $MOD here -- skipping gradient scoring (run PARTS=score where the gradient lives)"
        PLOT_SETTINGS=""
    else
        PLOT_SETTINGS="moderate loose strict"
    fi
    stamp="$(date +%Y%m%d_%H%M%S)"
    for s in $PLOT_SETTINGS; do
        f="$GRAD_OUT/gradient_scores_$s.tsv"
        # a setting that was never run has no TSV; scoring it would invent an empty table
        [ -s "$f" ] || continue
        [ -s "$f" ] && { cp -p "$f" "$f.bak_$stamp"; log "backed up $f -> $f.bak_$stamp"; }
        log "re-scoring gradient ($s) -> $f"
        python3 "$HERE/score_gradient.py" --out-root "$CHAIN" --repo "$REPO" --out "$f" \
            --setting "$s"
    done
    for s in moderate loose strict; do
        f="$GRAD_OUT/gradient_scores_$s.tsv"; [ -s "$f" ] || continue
        in=("$f"); [ "$s" != moderate ] && in=("$MOD" "$f")
        python3 "$HERE/plot_gradient_grids.py" --scores "${in[@]}" --setting "$s" \
            --outdir "$GRAD_OUT" --prefix "gradient_figure_$s" --force
        # Manuscript figures: separate read- and pair-level grids, viral+host coordinate rows.
        python3 "$HERE/plot_gradient_grids.py" --scores "${in[@]}" --setting "$s" \
            --outdir "$GRAD_OUT" --prefix "gradient_grid_$s" --paper --force
    done
fi
log "done"
