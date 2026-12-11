#!/bin/bash
#SBATCH --job-name=dupclass_gradient
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --tmp=200G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Duplicate classification on the DNA-fragment similarity subsets (main-text Figure 3, Results 2.3), at the
# default (moderate) setting. Nothing is rerun: score_gradient.py writes a "dup" row (dup_class_level,
# added 2026-12-01) next to every "pair" and "b3" row. Same inputs and commands as b3_rescore_gradient.sh,
# whose outputs the Figure 3 command reads, so its pair rows must equal those of the b3 files:
#   gradient_scores_moderate_crop0_dup.tsv   Duplo crop 0 (crop0_gradient.sh's kept outputs), TELSVirus,
#                                            the reference-based methods (complete) and the baselines
#   gradient_scores_srcremoved_dup.tsv       the reference-based methods, sources removed
# Output: results/heldout/s2026/dupclass/<gradient|gradient_ext>/
#   ARCHIVE_DIR=<dir> sbatch slurm/synthetic/dupclass_gradient.sh chain chain_ext
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
[ $# -ge 1 ] || die "usage: sbatch slurm/synthetic/dupclass_gradient.sh chain|chain_ext ..."
[ -n "$ARCHIVE_DIR" ] || die "ARCHIVE_DIR is not set: the inputs are read from its archives"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
log "on $(hostname); scorer md5 $(md5sum < "$SYN/score_gradient.py" | cut -c1-12)"
rc=0
for G in "$@"; do
    case "$G" in chain) NAME=gradient ;; chain_ext) NAME=gradient_ext ;; *) die "unknown gradient $G" ;; esac
    W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/dupclass_grad_$G; mkdir -p "$W"
    OUT=$(res 2026)/dupclass/$NAME; C0=$(res 2026)/crop0/$NAME; mkdir -p "$OUT"
    for A in "$ARCHIVE_DIR/data/Synth_heldout_s2026_$G.tar.gz" "$ARCHIVE_DIR/data/Synth_heldout_s2026_${G}_srcremoved.tar.gz"; do
        log "extracting $A"
        tar -C "$W" -xzf "$A" --exclude='*/reads/*' || die "extract failed: $A"
    done
    CH=$W/Synth_heldout_s2026_$G; SR=$W/Synth_heldout_s2026_${G}_srcremoved
    Fk=$W/fakerepo; mkdir -p "$Fk/results"; ln -sfn "$C0" "$Fk/results/rampsim_synth"
    # SETTINGS (added 2026-12-05 for Supplementary Figures S1-S6): loose and strict as well; the tools without a
    # setting are scored identically under every setting, and plot_gradient_grids.py takes them from moderate.
    for ST in ${SETTINGS:-moderate}; do
        python3 "$SYN/score_gradient.py" --out-root "$CH" --repo "$Fk" --blat-results "$TELSVIRUS_REPO/results/rampsim_synth" \
            --setting $ST --out "$OUT/gradient_scores_${ST}_crop0_dup.tsv" > "$OUT/score_${ST}_crop0_dup.log" 2>&1 \
            || { log "scoring $G $ST (crop-0 Duplo) FAILED"; rc=1; }
    done
    mkdir -p "$SR/none"
    [ -s "$OUT/gradient_scores_srcremoved_dup.tsv" ] || python3 "$SYN/score_gradient.py" --out-root "$SR" --repo "$SR/none" --blat-results "$SR/none" \
        --setting moderate --out "$OUT/gradient_scores_srcremoved_dup.tsv" > "$OUT/score_srcremoved_dup.log" 2>&1 \
        || { log "scoring srcremoved $G FAILED"; rc=1; }
    log "$G: $(awk -F'\t' '$9=="dup"' "$OUT/gradient_scores_moderate_crop0_dup.tsv" | wc -l) dup rows, $(awk -F'\t' '$9=="dup"' "$OUT/gradient_scores_srcremoved_dup.tsv" | wc -l) (sources removed)"
    rm -rf "${W:?}"
done
log "exit $rc"
exit $rc
