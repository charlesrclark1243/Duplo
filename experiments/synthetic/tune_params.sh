#!/usr/bin/env bash
# =============================================================================
# Coordinate-descent tuning of Duplo's three continuous parameters:
#
#   length_tol              read-length tolerance for a length bin
#   seq_jaccard_threshold   dashing2 Jaccard edge floor for similarity clustering
#   endpoint_ani_threshold  edlib identity edge floor for the endpoint filter
#
# Each is swept over a user-supplied MIN:MAX:STEP grid, one coordinate at a time, holding the
# others at their current best, repeating until a full pass yields no improvement.
#
# Scoring uses score_full_1m.py's own pair- and read-level definitions, so the tuner's numbers
# are directly comparable to the benchmark's.
#
# COST: length_tol and seq_jaccard_threshold invalidate the whole pipeline (~50 min per point
# on 1M reads); endpoint_ani_threshold invalidates only the endpoint filter, so its points
# reuse the presplit clusters and cost ~6 min. Budget accordingly -- a 5x5x5 grid is NOT a
# 125-point job, but it is still ~20 full runs. Start coarse.
#
#   bash experiments/synthetic/tune_params.sh \
#       --length-tol 0.035:0.055:0.005 \
#       --jaccard 0.05:0.20:0.05 \
#       --endpoint-ani 0.50:0.80:0.05
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
WORKSPACE="$(dirname "$REPO")"

DATASET="${DATASET:-$WORKSPACE/data/Synth_rampsim_v2}"
READS="${READS:-$REPO/results/full_1m/reads}"
BARCODES="${BARCODES:-$REPO/resources/test/RapidBarcode.fasta}"
OUTDIR="${OUTDIR:-$REPO/results/tuning}"
CONDA_ENV="${CONDA_ENV:-duplo-bench}"
ACC="acc090"
SUBSAMPLE="${SUBSAMPLE:-10000}"     # 0 = use the full dataset
SEED="${SEED:-0}"
OBJECTIVE="pair_f1"
SCOPE="overall"
MAX_PASSES=3
CORES="${CORES:-16}"
LENGTH_TOL=""
JACCARD=""
ENDPOINT_ANI=""

usage() {
    sed -n '3,24p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    cat <<'EOF'

Required (each MIN:MAX:STEP, inclusive of MAX):
  --length-tol SPEC        e.g. 0.035:0.055:0.005
  --jaccard SPEC           e.g. 0.05:0.20:0.05
  --endpoint-ani SPEC      e.g. 0.50:0.80:0.05

Optional:
  --acc ACC                accuracy level to tune on (default: acc090)
  --subsample N            tune on a subset of N reads (default: 10000; 0 = full dataset).
                           Sampling is by whole duplicate FAMILY, not by read -- sampling reads
                           independently would collapse nearly every family to a singleton and
                           leave almost no duplicates to find.
  --seed S                 seed for the subset selection (default: 0)
  --objective OBJ          pair_f1 (default) | read_f1 | mean_f1
  --scope SCOPE            overall (default) | viral | background
  --max-passes N           coordinate-descent passes (default: 3)
  --cores N                snakemake cores (default: 16)
  --dataset DIR            RAmpSim dataset with {acc}/truth.tsv
  --reads DIR              reads dir, one subdir per accuracy
  --outdir DIR             work + results (default: results/tuning)
  -h, --help               this message

Sweeping one parameter only: give the others a single-point range, e.g.
  --length-tol 0.045:0.045:0.01 --jaccard 0.1:0.1:0.01 --endpoint-ani 0.50:0.80:0.05
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --length-tol)    LENGTH_TOL="$2"; shift 2 ;;
        --jaccard)       JACCARD="$2"; shift 2 ;;
        --endpoint-ani)  ENDPOINT_ANI="$2"; shift 2 ;;
        --acc)           ACC="$2"; shift 2 ;;
        --subsample)     SUBSAMPLE="$2"; shift 2 ;;
        --seed)          SEED="$2"; shift 2 ;;
        --objective)     OBJECTIVE="$2"; shift 2 ;;
        --scope)         SCOPE="$2"; shift 2 ;;
        --max-passes)    MAX_PASSES="$2"; shift 2 ;;
        --cores)         CORES="$2"; shift 2 ;;
        --dataset)       DATASET="$2"; shift 2 ;;
        --reads)         READS="$2"; shift 2 ;;
        --outdir)        OUTDIR="$2"; shift 2 ;;
        -h|--help)       usage; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; usage >&2; exit 1 ;;
    esac
done

die() { echo "ERROR: $*" >&2; exit 1; }
[ -n "$LENGTH_TOL" ]   || die "--length-tol is required (MIN:MAX:STEP)"
[ -n "$JACCARD" ]      || die "--jaccard is required (MIN:MAX:STEP)"
[ -n "$ENDPOINT_ANI" ] || die "--endpoint-ani is required (MIN:MAX:STEP)"
[ -d "$DATASET" ]      || die "dataset not found: $DATASET"
[ -f "$DATASET/$ACC/truth.tsv" ] || die "no truth.tsv for $ACC in $DATASET"
[ -f "$BARCODES" ]     || die "barcodes not found: $BARCODES"
[ -x "$REPO/cpp/bin/duplo_similarity_cluster" ] || die "Duplo binaries not built (make -C cpp)"

# Activate $CONDA_ENV, wherever conda lives.
#
# The old form hard-coded ~/miniconda3/etc/profile.d/conda.sh, which does not exist on an HPC
# where conda comes from `module load conda` -- the source failed, `conda activate` then died
# with "Run 'conda init' before 'conda activate'", and the run continued into a confusing
# dataset error. Locate conda from the environment instead, and treat an already-active
# environment as success so a job script that activates it beforehand just works.
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    _conda_sh=""
    if [ -n "${CONDA_EXE:-}" ]; then
        _conda_sh="$(dirname "$(dirname "$CONDA_EXE")")/etc/profile.d/conda.sh"
    elif command -v conda >/dev/null 2>&1; then
        _conda_sh="$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh"
    fi
    [ -f "$_conda_sh" ] || _conda_sh="$HOME/miniconda3/etc/profile.d/conda.sh"
    # shellcheck disable=SC1090
    [ -f "$_conda_sh" ] && source "$_conda_sh"
    conda activate "$CONDA_ENV" || {
        echo "ERROR: could not activate conda env '$CONDA_ENV'." >&2
        echo "  Activate it yourself before running this script, or set CONDA_ENV=<name>." >&2
        echo "  On an HPC that usually means: module load conda && conda activate $CONDA_ENV" >&2
        exit 1; }
fi
mkdir -p "$OUTDIR"

# ---- optional subset -------------------------------------------------------
# Tuning on the full 1M costs ~50 min per full-pipeline point. A family-preserving subset makes
# the search affordable; the winner should then be confirmed on the full dataset.
if [ "$SUBSAMPLE" != "0" ]; then
    SUBDIR="$OUTDIR/subset_${ACC}_${SUBSAMPLE}_seed${SEED}"
    python3 "$HERE/make_subset.py" --dataset "$DATASET" --acc "$ACC" \
        --n-reads "$SUBSAMPLE" --seed "$SEED" --outdir "$SUBDIR" || die "subset creation failed"
    READS="$SUBDIR/reads"
    DATASET="$SUBDIR/dataset"
fi
[ -d "$READS/$ACC" ] || die "no reads for $ACC under $READS"

TSV="$OUTDIR/tuning_${ACC}_${OBJECTIVE}_n${SUBSAMPLE}_seed${SEED}.tsv"
echo "Duplo coordinate-descent tuning"
echo "  accuracy : $ACC     scope: $SCOPE     objective: $OBJECTIVE"
echo "  subset   : $([ "$SUBSAMPLE" = 0 ] && echo "full dataset" || echo "${SUBSAMPLE} reads, seed ${SEED}")"
echo "  dataset  : $DATASET"
echo "  outdir   : $OUTDIR"
echo "  log      : $TSV"
echo

python3 "$HERE/coord_descent.py" \
    --repo "$REPO" --reads "$READS" --dataset "$DATASET" --outdir "$OUTDIR" \
    --barcodes "$BARCODES" --acc "$ACC" \
    --length-tol "$LENGTH_TOL" --jaccard "$JACCARD" --endpoint-ani "$ENDPOINT_ANI" \
    --objective "$OBJECTIVE" --scope "$SCOPE" --max-passes "$MAX_PASSES" \
    --cores "$CORES" --tsv "$TSV"
