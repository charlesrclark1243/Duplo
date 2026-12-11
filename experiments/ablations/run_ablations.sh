#!/usr/bin/env bash
# =============================================================================
# Partitioner ablations for Duplo's two clustering stages.
#
# The pipeline partitions the read-similarity graph with single-linkage connected components and
# the endpoint-anchor graph with Leiden-CPM. Each ablation swaps ONE of them and changes nothing
# else -- same edges, same edge floor, same size caps, same merge loop:
#
#   baseline     reads: connected components   anchors: Leiden-CPM          (the pipeline)
#   seq_leiden   reads: Leiden-CPM             anchors: Leiden-CPM
#   anchor_cc    reads: connected components   anchors: connected components
#
# seq_leiden uses CPM resolution 0.05, the endpoint filter's own value, fixed before any run --
# it is not tuned. All other Duplo parameters come from the --setting (default moderate) in
# experiments/synthetic/settings.tsv, exactly as run_full_1m.sh uses them.
#
# Each variant x accuracy is one Snakemake run to {acc}_clusters.json (consensus is not needed
# for scoring). Runs are sequential so they never contend for memory. The baseline is run here
# too, so all three variants come from the same commit and the same library.
#
#   bash experiments/ablations/run_ablations.sh --dataset /path/to/library --profile hpc
#
# Environment / flags:
#   --dataset DIR    library holding acc0{90,95,99}/{dedup.fq.gz,truth.tsv}          (required)
#   --outdir DIR     default results/ablations
#   --variants LIST  default baseline,seq_leiden,anchor_cc
#   --accs LIST      default acc090,acc095,acc099
#   --setting NAME   default moderate
#   --profile NAME   local|hpc, the workflow/profiles/<name> Snakemake profile (default local)
#   --force          delete existing outputs of the selected runs first
#   EXTRA_CONFIG     extra "key=value ..." passed to --config (testing only, e.g. small bin caps)
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"

DATASET=""
OUTDIR="$REPO/results/ablations"
VARIANTS="baseline,seq_leiden,anchor_cc"
ACCS="acc090,acc095,acc099"
SETTING="moderate"
PROFILE="local"
FORCE=0
EXTRA_CONFIG="${EXTRA_CONFIG:-}"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --dataset)  DATASET="$2"; shift 2 ;;
        --outdir)   OUTDIR="$2"; shift 2 ;;
        --variants) VARIANTS="$2"; shift 2 ;;
        --accs)     ACCS="$2"; shift 2 ;;
        --setting)  SETTING="$2"; shift 2 ;;
        --profile)  PROFILE="$2"; shift 2 ;;
        --force)    FORCE=1; shift ;;
        -h|--help)  sed -n '2,34p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -n "$DATASET" ] || die "--dataset is required"
[ -d "$DATASET" ] || die "dataset not found: $DATASET"
[ -d "$REPO/workflow/profiles/$PROFILE" ] || die "no Snakemake profile workflow/profiles/$PROFILE"
IFS=',' read -ra VLIST <<< "$VARIANTS"
IFS=',' read -ra ALIST <<< "$ACCS"

# variant -> the two partition keys
variant_config() {
    case "$1" in
        baseline)   echo "seq_partition=cc anchor_partition=leiden" ;;
        seq_leiden) echo "seq_partition=leiden anchor_partition=leiden seq_leiden_resolution=0.05" ;;
        anchor_cc)  echo "seq_partition=cc anchor_partition=cc" ;;
        both_orient) echo "seq_partition=cc anchor_partition=leiden both_orientations=true" ;;
        *) return 1 ;;
    esac
}
for v in "${VLIST[@]}"; do variant_config "$v" >/dev/null || die "unknown variant '$v'"; done
for a in "${ALIST[@]}"; do
    [ -s "$DATASET/$a/dedup.fq.gz" ] || die "$DATASET/$a/dedup.fq.gz missing"
    [ -s "$DATASET/$a/truth.tsv" ]   || die "$DATASET/$a/truth.tsv missing"
done

# Tool parameters from the shared settings file, so a setting means the same thing here as in
# the main benchmarks.
# shellcheck source=../synthetic/settings.sh
source "$REPO/experiments/synthetic/settings.sh"
load_setting "$SETTING" || die "unknown setting '$SETTING'"

# The binary must contain the --partition switch. An older build rejects the flag mid-run, one
# bin at a time; fail here instead, before hours of runs.
"$REPO/cpp/bin/duplo_similarity_cluster" --help 2>&1 | grep -q -- "--partition" \
    || die "cpp/bin/duplo_similarity_cluster has no --partition option; run: make -C cpp"

mkdir -p "$OUTDIR/reads"
for a in "${ALIST[@]}"; do
    mkdir -p "$OUTDIR/reads/$a"
    ln -sf "$(readlink -f "$DATASET/$a/dedup.fq.gz")" "$OUTDIR/reads/$a/dedup.fq.gz"
done

# Provenance: what produced these numbers.
{
    echo "date:       $(date -Iseconds) on $(hostname)"
    echo "commit:     $(git -C "$REPO" rev-parse HEAD) $(git -C "$REPO" diff --quiet HEAD -- cpp workflow && echo clean || echo '(uncommitted changes in cpp/ or workflow/)')"
    echo "binary md5: $(md5sum < "$REPO/cpp/bin/duplo_similarity_cluster" | cut -d' ' -f1)"
    echo "dataset:    $(readlink -f "$DATASET")"
    echo "setting:    $SETTING (length_tol=$LENGTH_TOL jaccard=$SEQ_JACCARD edit_frac=$SEQ_EDIT_FRAC endpoint_ani=$ENDPOINT_ANI)"
    echo "profile:    $PROFILE"
    echo "variants:   $VARIANTS"
    [ -n "$EXTRA_CONFIG" ] && echo "extra:      $EXTRA_CONFIG"
} > "$OUTDIR/PROVENANCE.txt"

cd "$REPO"
for v in "${VLIST[@]}"; do
    RUN_DIR="$OUTDIR/duplo/$v"
    for a in "${ALIST[@]}"; do
        target="$RUN_DIR/${a}_clusters.json"
        # Snakemake tracks neither the config nor the C++ binaries as inputs, so an existing
        # clusters.json would look up to date after a parameter or binary change. Refuse to reuse
        # it silently.
        if compgen -G "$RUN_DIR/${a}_*" >/dev/null; then
            if [ "$FORCE" = 1 ]; then
                find "$RUN_DIR" -maxdepth 1 -name "${a}_*" -exec rm -rf {} +
            elif [ -s "$target" ]; then
                log "$v $a: exists, skipping (--force to redo)"; continue
            fi
        fi
        log "$v $a"
        # shellcheck disable=SC2046
        # Use exactly the CPUs SLURM allocated (2026-12-11): --cores overrides the profile's fixed count,
        # so a 32-CPU job is not oversubscribed by the hpc profile's 64.
        snakemake --profile "workflow/profiles/$PROFILE" ${SLURM_CPUS_PER_TASK:+--cores "$SLURM_CPUS_PER_TASK"} --nolock --config \
            reads="$OUTDIR/reads" output="$OUTDIR/duplo/" run_id="$v" \
            crop_len="${CROP_LEN:-37}" \
            length_tol="$LENGTH_TOL" seq_jaccard_threshold="$SEQ_JACCARD" \
            seq_edit_frac="$SEQ_EDIT_FRAC" endpoint_ani_threshold="$ENDPOINT_ANI" \
            $(variant_config "$v") $EXTRA_CONFIG \
            -- "$target" > "$OUTDIR/${v}_${a}.snakemake.log" 2>&1 \
            || log "  $v $a FAILED (see $OUTDIR/${v}_${a}.snakemake.log)"
    done
done

log "scoring"
python3 "$HERE/score_ablations.py" --dataset "$DATASET" --duplo-root "$OUTDIR/duplo" \
    --variants "$VARIANTS" --accs "$ACCS" --tsv "$OUTDIR/ABLATIONS.tsv" \
    | tee "$OUTDIR/ABLATIONS.txt"
log "done -> $OUTDIR/ABLATIONS.tsv"
