#!/usr/bin/env bash
# merge_loop.sh
# Runs the full merge iteration loop: per-iteration parallel similarity
# clustering + select reps, then convergence check, repeated until converged.
set -euo pipefail

# --- Parse arguments ---
while [[ $# -gt 0 ]]; do
    case "$1" in
        --manifest)           MANIFEST="$2"; shift 2 ;;
        --iter0-split)        ITER0_SPLIT="$2"; shift 2 ;;
        --merge-input-dir)    MERGE_INPUT_DIR="$2"; shift 2 ;;
        --outdir)             OUTDIR="$2"; shift 2 ;;
        --sample)             SAMPLE="$2"; shift 2 ;;
        --cpp-bin)            CPP_BIN="$2"; shift 2 ;;
        --max-jobs)           MAX_JOBS="$2"; shift 2 ;;
        --threads-per-job)    THREADS_PER_JOB="$2"; shift 2 ;;
        --max-iterations)     MAX_ITERATIONS="$2"; shift 2 ;;
        --convergence-tolerance) CONVERGENCE_TOLERANCE="$2"; shift 2 ;;
        --max-bin-size)       MAX_BIN_SIZE="$2"; shift 2 ;;
        --overlap)            OVERLAP="$2"; shift 2 ;;
        --jaccard-threshold)  JACCARD_THRESHOLD="$2"; shift 2 ;;
        --ani-threshold)      ANI_THRESHOLD="$2"; shift 2 ;;
        --edit-frac)          EDIT_FRAC="$2"; shift 2 ;;
        --partition)          PARTITION="$2"; shift 2 ;;
        --both-orientations)  BOTH_ORIENTATIONS="true"; shift ;;
        --leiden-resolution)  LEIDEN_RESOLUTION="$2"; shift 2 ;;
        --kmer-sizes)         KMER_SIZES="$2"; shift 2 ;;
        --target-kmers)       TARGET_KMERS="$2"; shift 2 ;;
        --k-reps)             K_REPS="$2"; shift 2 ;;
        --no-sketch-prefilter) NO_PREFILTER="true"; shift ;;
        --status-out)         STATUS_OUT="$2"; shift 2 ;;
        --log-dir)            LOG_DIR="$2"; shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

PREFILTER_FLAG=""
if [ "${NO_PREFILTER:-false}" = "true" ]; then
    PREFILTER_FLAG="--no-sketch-prefilter"
fi

# Only forward thresholds the caller actually set; the rest keep the binary's defaults.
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

# --- Check if there are any parents to merge ---
N_PARENTS=$("${CPP_BIN}/duplo_list_json_ids" --json "${ITER0_SPLIT}" --count-keys)

if [ "${N_PARENTS:-0}" -eq 0 ]; then
    echo "No split parents to merge. Writing converged status."
    echo "converged" > "$STATUS_OUT"
    exit 0
fi

# --- Merge iteration loop ---
CURRENT_SPLIT="$ITER0_SPLIT"
ITER=0

while [ "$ITER" -lt "$MAX_ITERATIONS" ]; do
    echo "=== Merge iteration $ITER ==="

    # Extract sub-bin IDs from current split JSON
    SUB_BIN_IDS=$("${CPP_BIN}/duplo_list_json_ids" --json "${CURRENT_SPLIT}" --flatten)

    if [ -z "$SUB_BIN_IDS" ]; then
        echo "No sub-bins to process at iteration $ITER"
        echo "converged" > "$STATUS_OUT"
        exit 0
    fi

    # Determine FASTQ directory for this iteration
    if [ "$ITER" -eq 0 ]; then
        FASTQ_DIR="$MERGE_INPUT_DIR"
    else
        FASTQ_DIR="${OUTDIR}/${SAMPLE}_merge_iter${ITER}"
    fi

    ITER_DIR="${OUTDIR}/${SAMPLE}_merge_iter${ITER}"
    mkdir -p "$ITER_DIR" "$LOG_DIR"

    # Sort sub-bins by FASTQ file size (descending) for better load balancing.
    # Longest-job-first scheduling reduces wall-clock time with uneven bin sizes.
    SORTED_SUB_BIN_IDS=$(for sb in $SUB_BIN_IDS; do
        FILE="${FASTQ_DIR}/${sb}.fastq"
        if [ -f "$FILE" ]; then
            echo "$(stat --printf='%s' "$FILE") $sb"
        else
            echo "0 $sb"
        fi
    done | sort -rn | awk '{print $2}')

    # Run similarity_cluster + select_representatives per sub-bin in parallel
    echo "$SORTED_SUB_BIN_IDS" | parallel -j "$MAX_JOBS" --halt now,fail=1 \
        "RAYON_NUM_THREADS=${THREADS_PER_JOB} \
         ${CPP_BIN}/duplo_similarity_cluster \
            --single-bin \
            --bin-fastq ${FASTQ_DIR}/{}.fastq \
            --bin-id {} \
            --clusters-json ${ITER_DIR}/{}_clusters.json \
            --intermediate-dir ${ITER_DIR}/{}_intermediate \
            ${OPT_ARGS} \
            --threads ${THREADS_PER_JOB} \
            ${PREFILTER_FLAG} \
            --cleanup-intermediates \
            > ${LOG_DIR}/{}_merge_cluster_iter${ITER}.log 2>&1 \
         && \
         ${CPP_BIN}/duplo_select_representatives \
            --clusters ${ITER_DIR}/{}_clusters.json \
            --reads ${FASTQ_DIR}/{}.fastq \
            --out-clusters ${ITER_DIR}/{}_ordered_clusters.json \
            --out-reps ${ITER_DIR}/{}_reps.fastq \
            --k-reps ${K_REPS} \
            > ${LOG_DIR}/{}_merge_select_reps_iter${ITER}.log 2>&1"

    # Run convergence check (same command as the old Snakemake rule)
    STATUS_FILE="${OUTDIR}/${SAMPLE}_merge_convergence_iter${ITER}.txt"
    NEXT_SPLIT="${OUTDIR}/${SAMPLE}_merge_convergence_iter${ITER}_next_split.json"

    ${CPP_BIN}/duplo_check_convergence \
        --manifest "$MANIFEST" \
        --status-out "$STATUS_FILE" \
        --next-split-out "$NEXT_SPLIT" \
        --current-split "$CURRENT_SPLIT" \
        --outdir "$OUTDIR" \
        --sample "$SAMPLE" \
        --iteration "$ITER" \
        --max-iterations "$MAX_ITERATIONS" \
        --max-bin-size "$MAX_BIN_SIZE" \
        --convergence-tolerance "$CONVERGENCE_TOLERANCE" \
        --overlap "$OVERLAP" \
        > "${LOG_DIR}/${SAMPLE}_check_convergence_iter${ITER}.log" 2>&1

    # Check convergence status
    STATUS=$(head -1 "$STATUS_FILE")
    echo "Iteration $ITER status: $STATUS"

    if [ "$STATUS" = "converged" ]; then
        cp "$STATUS_FILE" "$STATUS_OUT"
        echo "Merge loop converged at iteration $ITER"
        exit 0
    fi

    # Next iteration
    CURRENT_SPLIT="$NEXT_SPLIT"
    ITER=$((ITER + 1))
done

# Safety: if we hit max iterations, copy last status
echo "Merge loop reached max iterations ($MAX_ITERATIONS)"
cp "$STATUS_FILE" "$STATUS_OUT"
