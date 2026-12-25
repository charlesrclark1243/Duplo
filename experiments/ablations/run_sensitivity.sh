#!/usr/bin/env bash
# =============================================================================
# One-at-a-time parameter runs of Duplo on one held-out library (Supplementary Note S8).
#
# Each run is the baseline pipeline (single linkage on the similarity graph, Leiden-CPM on the anchor
# graph, the moderate setting of experiments/synthetic/settings.tsv) with ONE knob changed:
#
#   --run NAME "key=value ..."     repeatable; the keys are Snakemake --config keys, e.g.
#                                  seq_edit_frac=0.25, endpoint_ani_threshold=0.75,
#                                  seq_max_bin_size=20000, k_reps=16
#
# Each run x accuracy writes <outdir>/duplo/<NAME>/<acc>_clusters.json and appends its wall time
# to <outdir>/timing.tsv. Runs are sequential, at the cores of the allocation (--cores), so the
# timings are comparable within one job. A run named "baseline" with no overrides gives the
# reference timing; for scoring only, --baseline-from DIR links an existing baseline instead.
#
#   bash experiments/ablations/run_sensitivity.sh --dataset /path/to/library --outdir DIR \
#       --cores 10 --run d025 "seq_edit_frac=0.25" --run d035 "seq_edit_frac=0.35"
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"

DATASET=""; OUTDIR=""; ACCS="acc090,acc095,acc099"; CORES="${SLURM_CPUS_PER_TASK:-8}"
BASELINE_FROM=""; NAMES=(); CONFIGS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --dataset)       DATASET="$2"; shift 2 ;;
        --outdir)        OUTDIR="$2"; shift 2 ;;
        --accs)          ACCS="$2"; shift 2 ;;
        --cores)         CORES="$2"; shift 2 ;;
        --baseline-from) BASELINE_FROM="$2"; shift 2 ;;
        --run)           NAMES+=("$2"); CONFIGS+=("$3"); shift 3 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done
log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
[ -d "$DATASET" ] || die "--dataset not found: $DATASET"
[ -n "$OUTDIR" ] || die "--outdir is required"
[ "${#NAMES[@]}" -gt 0 ] || die "no --run given"
IFS=',' read -ra ALIST <<< "$ACCS"

source "$REPO/experiments/synthetic/settings.sh"
load_setting moderate || die "cannot load the moderate setting"

mkdir -p "$OUTDIR/reads" "$OUTDIR/duplo"
for a in "${ALIST[@]}"; do
    mkdir -p "$OUTDIR/reads/$a"
    ln -sf "$(readlink -f "$DATASET/$a/dedup.fq.gz")" "$OUTDIR/reads/$a/dedup.fq.gz"
done
if [ -n "$BASELINE_FROM" ] && [ ! -e "$OUTDIR/duplo/baseline" ]; then
    ln -s "$(readlink -f "$BASELINE_FROM")" "$OUTDIR/duplo/baseline"
fi
{
    echo "date:       $(date -Iseconds) on $(hostname), cores=$CORES"
    echo "commit:     $(git -C "$REPO" rev-parse HEAD)"
    echo "workflow:   $(git -C "$REPO" diff --stat HEAD -- workflow cpp | tail -1)"
    echo "            (k_reps made configurable in workflow/rules/deduplicate.smk; default 8 unchanged)"
    echo "binary md5: $(md5sum < "$REPO/cpp/bin/duplo_similarity_cluster" | cut -d' ' -f1)"
    echo "dataset:    $(readlink -f "$DATASET")"
    echo "setting:    moderate (length_tol=$LENGTH_TOL jaccard=$SEQ_JACCARD edit_frac=$SEQ_EDIT_FRAC endpoint_ani=$ENDPOINT_ANI)"
    for i in "${!NAMES[@]}"; do echo "run:        ${NAMES[$i]}: ${CONFIGS[$i]:-(none)}"; done
} > "$OUTDIR/PROVENANCE.txt"
[ -s "$OUTDIR/timing.tsv" ] || echo -e "run\tacc\tcores\twall_s\texit" > "$OUTDIR/timing.tsv"

cd "$REPO"
for i in "${!NAMES[@]}"; do
    v="${NAMES[$i]}"; cfg="${CONFIGS[$i]}"
    for a in "${ALIST[@]}"; do
        target="$OUTDIR/duplo/$v/${a}_clusters.json"
        if [ -s "$target" ]; then log "$v $a: exists, skipping"; continue; fi
        log "$v $a ($cfg)"
        t0=$(date +%s)
        # The moderate setting, minus any key the run overrides, then the run's own keys.
        base=()
        for kv in "length_tol=$LENGTH_TOL" "seq_jaccard_threshold=$SEQ_JACCARD" \
                  "seq_edit_frac=$SEQ_EDIT_FRAC" "endpoint_ani_threshold=$ENDPOINT_ANI"; do
            [[ " $cfg " == *" ${kv%%=*}="* ]] || base+=("$kv")
        done
        # shellcheck disable=SC2086
        snakemake --profile workflow/profiles/hpc --cores "$CORES" --nolock --config \
            reads="$OUTDIR/reads" output="$OUTDIR/duplo/" run_id="$v" crop_len="${CROP_LEN:-37}" \
            "${base[@]}" seq_partition=cc anchor_partition=leiden $cfg \
            -- "$target" > "$OUTDIR/${v}_${a}.snakemake.log" 2>&1
        rc=$?
        echo -e "$v\t$a\t$CORES\t$(( $(date +%s) - t0 ))\t$rc" >> "$OUTDIR/timing.tsv"
        [ "$rc" = 0 ] || log "  $v $a FAILED (see $OUTDIR/${v}_${a}.snakemake.log)"
    done
done

log "scoring"
VARS="baseline"
for v in "${NAMES[@]}"; do [ "$v" = baseline ] || VARS="$VARS,$v"; done
python3 "$HERE/score_ablations.py" --dataset "$DATASET" --duplo-root "$OUTDIR/duplo" \
    --variants "$VARS" --accs "$ACCS" --tsv "$OUTDIR/SCORES.tsv" | tee "$OUTDIR/SCORES.txt"
log "done -> $OUTDIR/SCORES.tsv"
