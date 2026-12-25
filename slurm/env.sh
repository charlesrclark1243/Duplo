# Sourced by every job script under slurm/. Submit jobs from the repository root:
#
#     cd /path/to/Duplo && sbatch slurm/serum/duplo.sh apr03
#
# Every variable below can be overridden by exporting it before sbatch, which passes the
# environment to the job. The defaults assume the layout the paper's runs used, one directory
# holding Duplo/, data/ and TELSVirus/ side by side.
#
# Account, partition, QOS and e-mail are not set in the job scripts. Give them on the command line
# (sbatch -A ... -p ... -q ... --mail-user=...) or export SBATCH_ACCOUNT, SBATCH_PARTITION,
# SBATCH_QOS, SBATCH_MAIL_USER and SBATCH_MAIL_TYPE, which sbatch reads as defaults.

DUPLO_REPO="${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
if [ ! -f "$DUPLO_REPO/workflow/Snakefile" ] || [ ! -f "$DUPLO_REPO/slurm/env.sh" ]; then
    echo "env.sh: $DUPLO_REPO is not the Duplo repository root; submit from there or set DUPLO_REPO" >&2
    exit 1
fi
WORKSPACE="${WORKSPACE:-$(dirname "$DUPLO_REPO")}"
DATA_DIR="${DATA_DIR:-$WORKSPACE/data}"              # synthetic libraries and gradient cells
TELSVIRUS_REPO="${TELSVIRUS_REPO:-$WORKSPACE/TELSVirus}"
DUPLO_ENV="${DUPLO_ENV:-duplo}"                      # conda env: workflow/envs/duplo.yaml
BENCH_ENV="${BENCH_ENV:-duplo-bench}"                # conda env: experiments/synthetic/environment.yaml
NCBI_EMAIL="${NCBI_EMAIL:-}"                         # TELSVirus queries NCBI and requires one
MODULES="${MODULES-conda gcc/14}"                    # loaded when an environment-modules system exists
ARCHIVE_DIR="${ARCHIVE_DIR:-}"                       # optional: <dir>/data/<name>.tar.gz archives of $DATA_DIR folders
                                                     # (the paper's runs used an archive directory of this layout)
# FastDup 1.0.1 (github.com/zzhofict/FastDup tag v1.0.1, 62bb1de), the first release with our BamWrap::length()
# overflow fix (PR zzhofict/FastDup#6; v1.0.0 hangs, crashes or corrupts reads on records over 32 KB, i.e. reads
# longer than ~20 kb). Built by hand into $WORKSPACE/FastDup-1.0.1/bin with the system GCC 11.5 (CMake 4.1 is not
# available here; see its BUILD_INFO.txt). The published results were made with our fork (commit dc7249a =
# v1.0.0 + the fix, $WORKSPACE/FastDup-fork/bin), which marks the same reads (slurm/common/fastdup_101_check.sh).
if [ -z "${FASTDUP_BIN:-}" ]; then
    if [ -x "$WORKSPACE/FastDup-1.0.1/bin/fastdup" ]; then FASTDUP_BIN="$WORKSPACE/FastDup-1.0.1/bin/fastdup"
    elif [ -x "$WORKSPACE/FastDup-fork/bin/fastdup" ]; then FASTDUP_BIN="$WORKSPACE/FastDup-fork/bin/fastdup"
    else FASTDUP_BIN=fastdup; fi
fi
export DUPLO_REPO WORKSPACE DATA_DIR TELSVIRUS_REPO DUPLO_ENV BENCH_ENV NCBI_EMAIL ARCHIVE_DIR FASTDUP_BIN

log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "[$(date '+%F %T')] ERROR: $*" >&2; exit 1; }

# Load the modules (if any) and activate a conda environment. nounset is lifted while conda's
# activation scripts run, since some of them read unset variables.
activate() {
    local m
    if command -v module >/dev/null 2>&1; then
        for m in $MODULES; do module load "$m" >/dev/null 2>&1 || log "module $m not loaded"; done
    fi
    set +u
    eval "$(conda shell.bash hook)" && conda activate "$1"
    local rc=$?
    set -u
    [ $rc -eq 0 ] || die "could not activate conda environment $1"
}

# TELSVirus loads its barcodes with Biopython, which reads a git-LFS pointer file as a FASTA with no
# records: trimming then finds no barcode and the run completes with no error. Refuse that case.
check_telsvirus_barcodes() {
    local f="$TELSVIRUS_REPO/resources/test/RapidBarcode.fasta" n
    [ -s "$f" ] || die "missing $f"
    head -c 40 "$f" | grep -q '^version https://git-lfs' \
        && die "$f is a git-LFS pointer; run 'git lfs pull' in $TELSVIRUS_REPO"
    n=$(grep -c '^>' "$f")
    [ "$n" -gt 0 ] || die "$f has no barcode records"
    log "TELSVirus barcodes: $n records in $f"
}
