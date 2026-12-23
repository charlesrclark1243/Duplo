#!/bin/bash
#SBATCH --job-name=crop0_gradient_tls
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128gb
#SBATCH --tmp=200G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Crop ablation on the parent-similarity gradient, TELSVirus arm (Supplementary Figure S2 with crop_len=0 for
# both Duplo and TELSVirus). crop0_gradient.sh reran Duplo alone with crop_len=0; this reruns TLS-BLAT (the
# TELSVirus pipeline, as in the gradient's RUNLIST_<setting>.tsv) on every cell with each cell's own BLAT
# config (configs/<setting>/sweep_blat_<label>.yaml) and crop_len=0 the only change, then rescores each
# setting with score_gradient.py, reading Duplo's crop-0 outputs from crop0_gradient.sh's kept copies and
# TELSVirus's from this run. The published TELSVirus outputs in $TELSVIRUS_REPO/results/rampsim_synth/ are
# not touched. The cells (reads, truth, coordinate BAMs) are read from $DATA_DIR when gradient.sh's and
# gradient_srcremoved.sh's folders are there with their reads and truth; otherwise (the paper's runs) each gradient's archive in
# $ARCHIVE_DIR is extracted to node-local disk. The BLAT configs' read paths are pointed at the cells. Scoring writes pairwise and
# B-cubed rows (score_gradient.py emit_groups). The sources-removed cells are rescored the same way, so the
# coordinate-based curves without the source genomes also get B-cubed rows. Kept:
#   results/heldout/s2026/crop0/<gradient>/blat/sweep_blat_<setting>_<label>/acc0??_{duplicates.txt,clusters.json,trimmed.log}
#   results/heldout/s2026/crop0/<gradient>/gradient_scores_<setting>_crop0_tls.tsv  (Duplo and TELSVirus crop 0)
#   results/heldout/s2026/crop0/<gradient>/gradient_scores_srcremoved_b3.tsv        (coordinate tools, sources removed)
# ARCHIVE_DIR (slurm/env.sh) is needed only when the cells are not in $DATA_DIR.
#   sbatch slurm/synthetic/crop0_gradient_tls.sh chain chain_ext
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
[ $# -ge 1 ] || die "usage: sbatch slurm/synthetic/crop0_gradient_tls.sh chain|chain_ext ..."
T=${SLURM_CPUS_PER_TASK:-32}; PER=8; PAR=$(( T / PER )); [ "$PAR" -ge 1 ] || PAR=1
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
log "on $(hostname); Duplo $(git rev-parse --short HEAD) ($(git branch --show-current)); TELSVirus $(git -C "$TELSVIRUS_REPO" rev-parse --short HEAD); $PAR runs x $PER cores"
git -C "$TELSVIRUS_REPO" apply -R --check "$SYN/telsvirus_crop0.patch" 2>/dev/null \
    || die "apply $SYN/telsvirus_crop0.patch to $TELSVIRUS_REPO first (without it crop 0 writes empty reads)"

run_blat() {   # <BLAT config yaml> : one cell, all three accuracies
    local y=$1 b lbl rid k a tg=() yc
    b=$(basename "$y" .yaml); lbl=${b#sweep_blat_}; rid=sweep_blat_${S}_${lbl}; k=$BO/$rid
    mkdir -p "$k" "$CFGD"
    yc=$CFGD/${S}_$b.yaml   # the cell's config with its reads on node-local disk
    sed "s|^reads:.*|reads: \"$CH/$lbl/reads\"|" "$y" > "$yc"
    y=$yc
    for a in acc090 acc095 acc099; do tg+=("$k/${a}_duplicates.txt" "$k/${a}_clusters.json"); done
    # targets go before --config: --config takes every following word, so targets after it are parsed
    # as (invalid) config entries and every run fails at startup (job 51789061, 2026-11-18)
    if (cd "$TELSVIRUS_REPO" && snakemake "${tg[@]}" --configfile "$y" --use-conda --cores "$PER" --nolock \
            --config crop_len=0 output="$BO/" run_id="$rid") > "$k/telsvirus.log" 2>&1; then
        echo "ok $rid"
    else
        echo "FAILED $rid"
    fi
}
export -f run_blat log

rc=0
for G in "$@"; do
    case "$G" in chain) NAME=gradient ;; chain_ext) NAME=gradient_ext ;; *) die "unknown gradient $G" ;; esac
    OUT=$(res 2026)/crop0/$NAME; BO=$OUT/blat
    [ -d "$OUT" ] || die "no $OUT (run crop0_gradient.sh first)"
    W0=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/crop0_tls_$G; mkdir -p "$W0"; CFGD=$W0/cfg
    CH=$DATA_DIR/Synth_heldout_s2026_$G; SR=$DATA_DIR/Synth_heldout_s2026_${G}_srcremoved
    # complete cells only: a folder emptied to its archive keeps configs/ and the dups files but not reads/ or truth/
    if [ -d "$CH/configs" ] && compgen -G "$CH/*/reads" >/dev/null && compgen -G "$SR/*/reads" >/dev/null \
        && compgen -G "$SR/*/truth" >/dev/null; then
        log "cells from $DATA_DIR"
    else
        [ -n "$ARCHIVE_DIR" ] || die "no $CH or $SR, and ARCHIVE_DIR (slurm/env.sh) is not set"
        for A in "$ARCHIVE_DIR/data/Synth_heldout_s2026_$G.tar.gz" "$ARCHIVE_DIR/data/Synth_heldout_s2026_${G}_srcremoved.tar.gz"; do
            [ -s "$A" ] || die "no archive $A"
            log "extracting $A"
            tar -C "$W0" -I pigz -xf "$A" || tar -C "$W0" -xzf "$A" || die "extract failed: $A"
        done
        CH=$W0/Synth_heldout_s2026_$G; SR=$W0/Synth_heldout_s2026_${G}_srcremoved
    fi
    [ -d "$CH/configs" ] && ls "$CH"/*/reads >/dev/null 2>&1 || die "extracted cells lack configs or reads"
    log "$G: $(ls "$CH"/*/pos_acc090.hostref.picard.bam 2>/dev/null | wc -l) cells with coordinate BAMs"
    export CH CFGD
    mkdir -p "$BO"
    for S in moderate loose strict; do
        export S BO PER TELSVIRUS_REPO
        mapfile -t Y < <(ls "$CH/configs/$S"/sweep_blat_ch_*.yaml)
        log "$G $S: ${#Y[@]} TELSVirus runs"
        printf '%s\n' "${Y[@]}" | xargs -P "$PAR" -I{} bash -c 'run_blat "$@"' _ {} > "$BO/runs_$S.txt"
        log "$G $S: $(grep -c '^ok' "$BO/runs_$S.txt") ok, $(grep -c '^FAILED' "$BO/runs_$S.txt") failed"
        grep -q '^FAILED' "$BO/runs_$S.txt" && rc=1
        # crop actually applied: every trimmed.log of this setting must report a crop of 0
        n37=$(grep -l 'Base crop length is 37' "$BO"/sweep_blat_${S}_*/acc0??_trimmed.log 2>/dev/null | wc -l)
        [ "$n37" -eq 0 ] || { log "$G $S: $n37 trimmed.log files report crop 37"; rc=1; }
        W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/crop0_tls_${G}_$S
        Fk=$W/fakerepo; mkdir -p "$Fk/results"; ln -sfn "$OUT" "$Fk/results/rampsim_synth"
        python3 "$SYN/score_gradient.py" --out-root "$CH" --repo "$Fk" --blat-results "$BO" --setting "$S" \
            --out "$OUT/gradient_scores_${S}_crop0_tls.tsv" > "$OUT/score_${S}_tls.log" 2>&1 \
            || { log "scoring $G $S FAILED"; rc=1; }
        rm -rf "${W:?}"
    done
    # sources-removed coordinate cells (gradient_srcremoved.sh's scoring call), now with B-cubed rows
    mkdir -p "$SR/none"
    python3 "$SYN/score_gradient.py" --out-root "$SR" --repo "$SR/none" --blat-results "$SR/none" \
        --setting moderate --out "$OUT/gradient_scores_srcremoved_b3.tsv" > "$OUT/score_srcremoved_b3.log" 2>&1 \
        || { log "scoring srcremoved $G FAILED"; rc=1; }
    rm -rf "${W0:?}"
done
log "exit $rc"
exit $rc
