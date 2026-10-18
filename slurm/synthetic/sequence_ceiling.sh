#!/bin/bash
#SBATCH --job-name=synth_sequence_ceiling
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# How separable each held-out library is by sequence alone (Supplementary Note S6): the best
# partition a sequence-only method could produce, with parents identical over their whole length
# merged. A failed library is recorded and the next one still runs.
# Output: results/sequence_ceiling/Synth_heldout_s<seed>/ceiling.tsv.
#   sbatch slurm/synthetic/sequence_ceiling.sh          # SEEDS="2026" to pick libraries
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
cd "$DUPLO_REPO"
log "Duplo $(git rev-parse HEAD), script blob $(git hash-object experiments/synthetic/sequence_ceiling.py)"
failed=()
for s in ${SEEDS:-2026 2027 2028}; do
    name=Synth_heldout_s$s
    out=results/sequence_ceiling/$name
    mkdir -p "$out"
    log "$name: start -> $out"
    python3 experiments/synthetic/sequence_ceiling.py --library "$(lib "$s")" \
        --threads "${SLURM_CPUS_PER_TASK:-16}" --workdir "$out" --tsv "$out/ceiling.tsv" > "$out/ceiling.log" 2>&1
    rc=$?
    if [ "$rc" -eq 0 ] && [ -s "$out/ceiling.tsv" ]; then
        log "$name: done"
    else
        log "$name: FAILED (exit $rc); last lines of $out/ceiling.log:"
        tail -20 "$out/ceiling.log" | sed 's/^/    /'
        failed+=("$name")
    fi
done
[ ${#failed[@]} -eq 0 ] || die "failed libraries: ${failed[*]}"
log "all libraries done"
