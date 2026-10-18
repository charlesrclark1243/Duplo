# Sourced by the synthetic-benchmark jobs, after slurm/env.sh.
SYN=$DUPLO_REPO/experiments/synthetic
lib() { echo "$DATA_DIR/Synth_heldout_s$1"; }          # held-out library of a seed
ani() { echo "$DATA_DIR/Synth_heldout_s$1_ani"; }      # its pairwise parent-identity matrix
res() { echo "$DUPLO_REPO/results/heldout/s$1"; }       # its results
# Results that depend on the degraded-reference panels (slurm/synthetic/degraded_reference.sh).
DEGRADED_DIR="${DEGRADED_DIR:-$DUPLO_REPO/results/degraded_reference}"

# run_full_1m.sh and run_gradient.sh write Duplo's and TELSVirus's outputs to fixed directories that
# do not name the library. move_aside DEST PATH... moves (never deletes) each existing PATH into
# DEST, so one library's outputs are never scored as another's, and records the move.
move_aside() {
    local dest="$1" p moved=0; shift
    for p in "$@"; do
        [ -e "$p" ] || continue
        mkdir -p "$dest" && mv "$p" "$dest/" && moved=1
        log "moved $p -> $dest/"
        mkdir -p "$DUPLO_REPO/results/heldout"
        printf '%s\t%s\t%s/\n' "$(date -Iseconds)" "$p" "$dest" >> "$DUPLO_REPO/results/heldout/MOVES.tsv"
    done
    [ "$moved" = 1 ] || log "nothing to move for: $*"
}
