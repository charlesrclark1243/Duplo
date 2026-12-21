#!/bin/bash
#SBATCH --job-name=synth_degraded_reference
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Reference degradation (Supplementary Methods, Reference degradation; main-text Figure 2, Supplementary Tables S1-S3): the coordinate-based tools
# rerun on each held-out library with its source sequences, then increasingly distant relatives,
# removed from the viral panel; the host genome stays complete. See experiments/degraded_reference/.
# Output: results/degraded_reference/Synth_heldout_s<seed>/ (DEGRADED.tsv, PANELS.tsv, panels/).
#   sbatch slurm/synthetic/degraded_reference.sh            # all three libraries, one after another
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
PANEL=$SYN/datagen/inputs/allvirusgenomes_poly-a_removed_hand_edit.fasta   # placed by fetch_inputs.sh
[ -s "$PANEL" ] || die "missing $PANEL (run experiments/synthetic/datagen/fetch_inputs.sh)"
log "Duplo $(git -C "$DUPLO_REPO" rev-parse HEAD)"
rc=0
for s in ${SEEDS:-2026 2027 2028}; do
    log "seed $s"
    bash "$DUPLO_REPO/experiments/degraded_reference/run_degraded_reference.sh" \
        --dataset "$(lib "$s")" --viral-panel "$PANEL" --outdir "$DEGRADED_DIR/Synth_heldout_s$s" \
        --threads "${SLURM_CPUS_PER_TASK:-16}" || { log "seed $s FAILED"; rc=1; }
done
exit $rc
