#!/bin/bash
#SBATCH --job-name=synth_diagnosis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16gb
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Origin of Duplo's false pairs at the default setting, before and after the endpoint filter
# (Supplementary Note S6): every library with its own parent-identity matrix and its own
# moderate Duplo output, plus library 1 with a second split at 80% genome identity (--related 0.80).
# A failed run is recorded and the next one still runs. Needs ani.sh and full1m.sh for each seed.
# Output: results/diagnosis/<name>.tsv.
#   sbatch slurm/synthetic/diagnosis.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
cd "$DUPLO_REPO"
log "Duplo $(git rev-parse HEAD), script blob $(git hash-object experiments/synthetic/diagnose_false_pairs.py)"
# Crop-0 rerun (the paper's): DIAG_OUT=results/diagnosis_crop0 and DUPLO_DIR_TMPL pointing at the crop-0
# ablation baselines (the only crop-0 runs that keep <acc>_presplit_clusters.json), in the ablations
# branch's checkout: DUPLO_DIR_TMPL=<ablations checkout>/results/ablations_crop0/s%s/duplo/baseline
DIAG_OUT=${DIAG_OUT:-results/diagnosis}
mkdir -p "$DIAG_OUT"
# seed  tsv-name  extra-args
RUNS=(
    "2026 s2026_moderate"
    "2027 s2027_moderate"
    "2028 s2028_moderate"
    "2026 s2026_moderate_related080 --related 0.80"
)
failed=()
for r in "${RUNS[@]}"; do
    read -r s name extra <<< "$r"
    if [ -n "${DUPLO_DIR_TMPL:-}" ]; then duplo=$(printf "$DUPLO_DIR_TMPL" "$s"); else duplo=$(res "$s")/full_1m_duplo/fullbench_moderate; fi
    a=$(ani "$s")
    out=$DIAG_OUT/$name
    missing=""
    for acc in acc090 acc095 acc099; do
        for f in "${acc}_clusters.json" "${acc}_presplit_clusters.json"; do
            [ -s "$duplo/$f" ] || missing="$missing $f"
        done
    done
    for f in "$a/founder_ani_u8.npy" "$a/founder_ani_matrix.tsv.ids"; do
        [ -s "$f" ] || missing="$missing $f"
    done
    if [ -n "$missing" ]; then
        log "$name: FAILED before start, missing:$missing"; failed+=("$name"); continue
    fi
    log "$name: start"
    # shellcheck disable=SC2086  # $extra is a list of arguments
    python3 experiments/synthetic/diagnose_false_pairs.py --library "$(lib "$s")" --duplo-dir "$duplo" \
        --ani-u8 "$a/founder_ani_u8.npy" --ani-ids "$a/founder_ani_matrix.tsv.ids" \
        $extra --tsv "$out.tsv" > "$out.log" 2>&1
    rc=$?
    if [ "$rc" -eq 0 ] && [ -s "$out.tsv" ]; then
        log "$name: done"
    else
        log "$name: FAILED (exit $rc); last lines of $out.log:"
        tail -20 "$out.log" | sed 's/^/    /'
        failed+=("$name")
    fi
done
[ ${#failed[@]} -eq 0 ] || die "failed runs: ${failed[*]}"
log "all runs done"
