#!/bin/bash
#SBATCH --job-name=synth_gradient_ext
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Extends the gradient of gradient.sh upward to the highest half-sigma floor at which 100-parent
# chains can still be built (mean + 7 sd = 0.936; Supplementary Note S2). The original cells and
# their outputs are not touched: the new floors get their own CHAIN, OUTDIR, hostref and srcremoved
# directories.
#   0. verify: re-walking with the extended grid reproduces every original cell exactly (the new
#      floors are appended above, so each seed's random stream is unchanged at the old floors);
#   1. run_gradient.sh --setting all on the new floors only (GRID_KEEP_ABOVE), FRESH_DUPLO=0 so
#      no existing Duplo output is cleared;
#   2. coordinate markers against the complete reference (viral + host), as hostref_gradient.sh;
#   3. coordinate markers against the sources-removed panel + host, as gradient_srcremoved.sh.
# experiments/synthetic/merge_gradient_ext.py then merges the scores with the original floors.
#   sbatch slurm/synthetic/gradient_ext.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
BASE=$(lib 2026); U8=$(ani 2026)/founder_ani_u8.npy; ANI_IDS=$(ani 2026)/founder_ani_matrix.tsv.ids
CHAIN0=$DATA_DIR/Synth_heldout_s2026_chain                   # original cells (read only)
CHAIN=$DATA_DIR/Synth_heldout_s2026_chain_ext                # new floors only
OUTDIR=$(res 2026)/gradient_ext
export BASE U8 ANI_IDS CHAIN OUTDIR GRID_KMAX=14 GRID_KEEP_ABOVE=0.74    # floors 0.765 ... 0.936
export SNAKE_JOBS=1 MARKDUP_JOBS=1 FRESH_DUPLO=0
for d in "$CHAIN" "$OUTDIR"; do [ -e "$d" ] && die "$d already exists"; done

# ---- 0. the extended grid must reproduce the original cells ------------------------------------
V=$DATA_DIR/Synth_heldout_s2026_chain_ext_verify
rm -rf "${V:?}"
log "0. verifying reproduction of the original cells -> $V"
( cd "$SYN" && CHAIN=$V GRID_KEEP_ABOVE=-1 python3 sample_chain.py --seeds 0-9 --band 0.1 --nback 3 \
      --k 100 --select-only ) || die "verification walk failed"
bad=0; n=0
while read -r lbl; do
    n=$((n+1))
    cmp -s "$CHAIN0/$lbl/selected_founders.txt" "$V/$lbl/selected_founders.txt" \
        || { log "MISMATCH $lbl"; bad=$((bad+1)); }
done < <(awk -F'\t' 'NR>1{print $1}' "$CHAIN0/grid.tsv")
log "0. $n original cells compared, $bad mismatched"
[ "$bad" = 0 ] || die "extended grid does not reproduce the original cells"
awk -F'\t' -v t="$GRID_KEEP_ABOVE" 'NR>1 && $4>t{print $4}' "$V/grid.tsv" | sort | uniq -c \
    | awk '{print "   new floor " $2 ": " $1 " cells"}'

# ---- 1. all tools, all settings, new floors only --------------------------------------------------
log "1. gradient on the new floors"
mkdir -p "$OUTDIR"
cd "$DUPLO_REPO"
bash "$SYN/run_gradient.sh" --setting all 2>&1 | tee "$OUTDIR/run_$(date +%Y%m%d_%H%M).log"
[ "${PIPESTATUS[0]}" = 0 ] || log "WARNING: run_gradient.sh exited non-zero (see the log)"

# ---- 2. coordinate markers, complete reference (viral + host) -----------------------------------
log "2. hostref markers"
DATASET=$(lib 2026) COMBINED_REF=$(lib 2026)/refs_combined.fa FULL_OUT=$(res 2026)/markdup_hostref \
    GRAD_OUT=$OUTDIR PARTS=gradient,score JOBS=2 THREADS=4 \
    bash "$SYN/run_markdup_hostref.sh" || log "WARNING: hostref step exited non-zero"

# ---- 3. coordinate markers, sources removed (as gradient_srcremoved.sh) -------------------------
log "3. sources-removed markers"
M0=$DATA_DIR/Synth_heldout_s2026_chain_srcremoved               # holds the built index
M=$DATA_DIR/Synth_heldout_s2026_chain_ext_srcremoved
mkdir -p "$M"
ln -sfn "$CHAIN/grid.tsv" "$M/grid.tsv"
awk -F'\t' 'NR>1{print $1}' "$CHAIN/grid.tsv" | while read -r lbl; do
    mkdir -p "$M/$lbl"
    ln -sfn "$CHAIN/$lbl/reads" "$M/$lbl/reads"
    ln -sfn "$CHAIN/$lbl/truth" "$M/$lbl/truth"
done
CHAIN=$M COMBINED_REF=$M0/ref_srcremoved_host.fa SKIP_REF_CHECK=1 GRAD_OUT=$M/unused \
    PARTS=gradient JOBS=2 THREADS=4 bash "$SYN/run_markdup_hostref.sh" \
    || log "WARNING: sources-removed alignment exited non-zero"
python3 "$SYN/score_gradient.py" --out-root "$M" --repo "$M/none" --blat-results "$M/none" \
    --setting moderate --out "$M/gradient_scores_srcremoved.tsv" \
    || log "WARNING: sources-removed scoring exited non-zero"
log done
