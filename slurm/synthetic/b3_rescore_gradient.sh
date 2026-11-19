#!/bin/bash
#SBATCH --job-name=b3_rescore_gradient
#SBATCH --account=boucher
#SBATCH --qos=boucher
#SBATCH --partition=hpg-default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --tmp=200G
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# B-cubed rescoring of the source-read similarity gradient (main-text Figure 3; Supplementary Figures S1-S6).
# Nothing is rerun: score_gradient.py now writes a "b3" row next to every "pair" row. The cells (truth and the
# coordinate BAMs) are on /orange only, so each gradient's archive and its sources-removed archive are
# extracted to node-local disk. For each gradient and setting, two scorings:
#   gradient_scores_<setting>_b3.tsv        the published runs (Duplo results/rampsim_synth, crop 37;
#                                            TELSVirus $TELSVIRUS_REPO/results/rampsim_synth, crop 37)
#   gradient_scores_<setting>_crop0_b3.tsv  Duplo crop 0 (crop0_gradient.sh's kept outputs); TELSVirus crop 37
#                                            until crop0_gradient_tls.sh has run
# and, at the default setting, gradient_scores_srcremoved_b3.tsv (coordinate tools, sources removed).
# Output: results/heldout/s2026/b3/<gradient|gradient_ext>/
#   sbatch slurm/synthetic/b3_rescore_gradient.sh chain chain_ext
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
[ $# -ge 1 ] || die "usage: sbatch slurm/synthetic/b3_rescore_gradient.sh chain|chain_ext ..."
ARCHIVE_DIR=${ARCHIVE_DIR:-/orange/boucher/cclark9/blue_archive}
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
log "on $(hostname); scorer md5 $(md5sum < "$SYN/score_gradient.py" | cut -c1-12)"
rc=0
for G in "$@"; do
    case "$G" in chain) NAME=gradient ;; chain_ext) NAME=gradient_ext ;; *) die "unknown gradient $G" ;; esac
    W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/b3_grad_$G; mkdir -p "$W"
    OUT=$(res 2026)/b3/$NAME; C0=$(res 2026)/crop0/$NAME; mkdir -p "$OUT"
    for A in "$ARCHIVE_DIR/data/Synth_heldout_s2026_$G.tar.gz" "$ARCHIVE_DIR/data/Synth_heldout_s2026_${G}_srcremoved.tar.gz"; do
        log "extracting $A"
        tar -C "$W" -xzf "$A" --exclude='*/reads/*' || die "extract failed: $A"
    done
    CH=$W/Synth_heldout_s2026_$G; SR=$W/Synth_heldout_s2026_${G}_srcremoved
    log "$G: $(ls "$CH"/*/pos_acc090.hostref.picard.bam 2>/dev/null | wc -l) cells with coordinate BAMs"
    Fk=$W/fakerepo; mkdir -p "$Fk/results"; ln -sfn "$C0" "$Fk/results/rampsim_synth"
    for S in moderate loose strict; do
        python3 "$SYN/score_gradient.py" --out-root "$CH" --repo "$DUPLO_REPO" --blat-results "$TELSVIRUS_REPO/results/rampsim_synth" \
            --setting "$S" --out "$OUT/gradient_scores_${S}_b3.tsv" > "$OUT/score_${S}_b3.log" 2>&1 \
            || { log "scoring $G $S (published runs) FAILED"; rc=1; }
        python3 "$SYN/score_gradient.py" --out-root "$CH" --repo "$Fk" --blat-results "$TELSVIRUS_REPO/results/rampsim_synth" \
            --setting "$S" --out "$OUT/gradient_scores_${S}_crop0_b3.tsv" > "$OUT/score_${S}_crop0_b3.log" 2>&1 \
            || { log "scoring $G $S (crop-0 Duplo) FAILED"; rc=1; }
        log "$G $S: $(awk -F'\t' '$9=="b3"' "$OUT/gradient_scores_${S}_b3.tsv" | wc -l) b3 rows (published), $(awk -F'\t' '$9=="b3"' "$OUT/gradient_scores_${S}_crop0_b3.tsv" | wc -l) (crop 0)"
    done
    mkdir -p "$SR/none"
    python3 "$SYN/score_gradient.py" --out-root "$SR" --repo "$SR/none" --blat-results "$SR/none" \
        --setting moderate --out "$OUT/gradient_scores_srcremoved_b3.tsv" > "$OUT/score_srcremoved_b3.log" 2>&1 \
        || { log "scoring srcremoved $G FAILED"; rc=1; }
    rm -rf "${W:?}"
done
log "exit $rc"
exit $rc
