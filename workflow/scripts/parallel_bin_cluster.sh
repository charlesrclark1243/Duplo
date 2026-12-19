#!/usr/bin/env bash
# parallel_bin_cluster.sh
# Runs duplo_similarity_cluster + duplo_select_representatives for each bin
# in parallel, with controlled concurrency via GNU parallel.
set -euo pipefail

# --- Parse arguments ---
# Thresholds not supplied by the caller keep the binary's own defaults; each stage passes only
# the ones its edge-scoring mode actually reads.
JACCARD_THRESHOLD=""
ANI_THRESHOLD=""
EDIT_FRAC=""
KMER_SIZES=""
TARGET_KMERS=""
LEIDEN_RESOLUTION=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --split-json)       SPLIT_JSON="$2"; shift 2 ;;
        --bins-dir)         BINS_DIR="$2"; shift 2 ;;
        --clusters-dir)     CLUSTERS_DIR="$2"; shift 2 ;;
        --reps-dir)         REPS_DIR="$2"; shift 2 ;;
        --intermediate-dir) INTERMEDIATE_DIR="$2"; shift 2 ;;
        --log-dir)          LOG_DIR="$2"; shift 2 ;;
        --cpp-bin)          CPP_BIN="$2"; shift 2 ;;
        --max-jobs)         MAX_JOBS="$2"; shift 2 ;;
        --threads-per-job)  THREADS_PER_JOB="$2"; shift 2 ;;
        --jaccard-threshold)  JACCARD_THRESHOLD="$2"; shift 2 ;;
        --ani-threshold)      ANI_THRESHOLD="$2"; shift 2 ;;
        --kmer-sizes)       KMER_SIZES="$2"; shift 2 ;;
        --target-kmers)     TARGET_KMERS="$2"; shift 2 ;;
        --k-reps)           K_REPS="$2"; shift 2 ;;
        --leiden-resolution)  LEIDEN_RESOLUTION="$2"; shift 2 ;;
        --edit-frac)          EDIT_FRAC="$2"; shift 2 ;;
        --partition)          PARTITION="$2"; shift 2 ;;
        --both-orientations)  BOTH_ORIENTATIONS="true"; shift ;;
        --no-sketch-prefilter) NO_PREFILTER="true"; shift ;;
        --cleanup-intermediates) CLEANUP="true"; shift ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

CLEANUP_FLAG=""
if [ "${CLEANUP:-false}" = "true" ]; then
    CLEANUP_FLAG="--cleanup-intermediates"
fi

# Skip the dashing2 sketch prefilter and compare every pair in the bin directly. Only sensible
# when the prefilter would reject nothing anyway (threshold 0), which is the endpoint filter's
# case -- there it is pure overhead: a subprocess and a dense matrix per bin.
PREFILTER_FLAG=""
if [ "${NO_PREFILTER:-false}" = "true" ]; then
    PREFILTER_FLAG="--no-sketch-prefilter"
fi

# Only forward thresholds the caller actually set.
OPT_ARGS=""
if [ -n "${JACCARD_THRESHOLD:-}" ]; then OPT_ARGS="$OPT_ARGS --jaccard-threshold ${JACCARD_THRESHOLD}"; fi
if [ -n "${ANI_THRESHOLD:-}" ]; then OPT_ARGS="$OPT_ARGS --ani-threshold ${ANI_THRESHOLD}"; fi
if [ -n "${EDIT_FRAC:-}" ]; then OPT_ARGS="$OPT_ARGS --edit-frac ${EDIT_FRAC}"; fi
if [ -n "${KMER_SIZES:-}" ]; then OPT_ARGS="$OPT_ARGS --kmer-sizes ${KMER_SIZES}"; fi
if [ -n "${TARGET_KMERS:-}" ]; then OPT_ARGS="$OPT_ARGS --target-kmers ${TARGET_KMERS}"; fi
if [ -n "${LEIDEN_RESOLUTION:-}" ]; then OPT_ARGS="$OPT_ARGS --leiden-resolution ${LEIDEN_RESOLUTION}"; fi
# Ablation only: force a partitioner. Unset keeps the binary's per-path default.
if [ -n "${PARTITION:-}" ]; then OPT_ARGS="$OPT_ARGS --partition ${PARTITION}"; fi
# Ablation only: compare reads in both orientations.
if [ "${BOTH_ORIENTATIONS:-false}" = "true" ]; then OPT_ARGS="$OPT_ARGS --both-orientations"; fi

# Suppress the OpenBLAS thread pool.
#
# duplo_similarity_cluster links igraph, which links libblas -> OpenBLAS (the pthread build).
# OpenBLAS spawns N-1 threads in its LIBRARY INITIALISER, before main() runs, whether or not it
# is ever called -- measured: `--help` alone clones 15 threads at OMP_NUM_THREADS=16, and a
# trivial `int main(){return 0;}` linked against libblas alone reproduces it exactly, while the
# same binary without BLAS clones 0. Snakemake exports OMP_NUM_THREADS equal to the RULE's
# declared threads (the whole stage's budget), so every concurrent job below built a
# stage-sized pool it never uses: 19 threads per process where 4 were intended, ~76 across the
# stage.
#
# Setting these to 1 is safe: the one parallel region in the binary carries an explicit
# num_threads(--threads) clause and therefore ignores both variables. Verified env=1 with
# --threads=4 gives exactly 4 threads. Duplo never calls BLAS; igraph needs it only for
# eigenvector/ARPACK routines, and Leiden-CPM -- the only igraph entry point used here -- does
# not. See openblas_thread_investigation.txt.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

# dashing2 is the copy built into ${CPP_BIN} by `make -C cpp` (the Duplo fork of dashing2 2.1.20 with
# the upstream fixes for silently dropped matrix rows; cpp/Makefile), never a dashing2 found on PATH:
# duplo_similarity_cluster calls `dashing2`, so ${CPP_BIN} goes first on PATH, and the run stops if
# that copy is not the fork.
CPP_BIN_ABS=$(cd "${CPP_BIN}" && pwd) || { echo "ERROR: cannot resolve --cpp-bin ${CPP_BIN}" >&2; exit 1; }
export PATH="${CPP_BIN_ABS}:${PATH}"
# `dashing2 --version` prints its version and usage and exits 1, so its status is ignored here (under
# set -e/pipefail it would end the script silently); the check below decides.
D2_VERSION=$("${CPP_BIN_ABS}/dashing2" --version 2>&1 | grep -o 'version v[^ ]*' | head -1 || true)
case "${D2_VERSION}" in
    "version v2.1.20-duplo."*) ;;
    *) echo "ERROR: ${CPP_BIN_ABS}/dashing2 is not the Duplo fork of dashing2 (got '${D2_VERSION:-nothing}');" \
            "run: git submodule update --init --recursive && make -C cpp" >&2; exit 1 ;;
esac
echo "dashing2: ${CPP_BIN_ABS}/dashing2 ${D2_VERSION}"

# --- Extract bin IDs from split JSON ---
BIN_IDS=$("${CPP_BIN}/duplo_list_json_ids" --json "${SPLIT_JSON}" --field all_bin_ids)

if [ -z "$BIN_IDS" ]; then
    echo "No bin IDs found in ${SPLIT_JSON}"
    exit 0
fi

# --- Create output directories ---
mkdir -p "$CLUSTERS_DIR" "$REPS_DIR" "$LOG_DIR"

# --- Run similarity_cluster + select_representatives per bin ---
echo "$BIN_IDS" | parallel -j "$MAX_JOBS" --halt now,fail=1 \
    'RAYON_NUM_THREADS='"${THREADS_PER_JOB}"' \
     '"${CPP_BIN}"'/duplo_similarity_cluster \
        --single-bin \
        --bin-fastq '"${BINS_DIR}"'/{}.fastq \
        --bin-id {} \
        --clusters-json '"${CLUSTERS_DIR}"'/{}_clusters.json \
        --intermediate-dir '"${INTERMEDIATE_DIR}"'/{} \
        '"${OPT_ARGS}"' \
        --threads '"${THREADS_PER_JOB}"' \
        '"${PREFILTER_FLAG}"' \
        '"${CLEANUP_FLAG}"' \
        > '"${LOG_DIR}"'/{}_similarity_cluster.log 2>&1 \
     && \
     '"${CPP_BIN}"'/duplo_select_representatives \
        --clusters '"${CLUSTERS_DIR}"'/{}_clusters.json \
        --reads '"${BINS_DIR}"'/{}.fastq \
        --out-clusters '"${CLUSTERS_DIR}"'/{}_ordered_clusters.json \
        --out-reps '"${REPS_DIR}"'/{}_reps.fastq \
        --k-reps '"${K_REPS}"' \
        > '"${LOG_DIR}"'/{}_select_reps.log 2>&1'

echo "parallel_bin_cluster.sh: processed $(echo "$BIN_IDS" | wc -l) bins"
