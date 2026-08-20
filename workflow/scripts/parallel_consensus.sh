#!/usr/bin/env bash
# parallel_consensus.sh
# Runs spoa on each per-cluster FASTA file in parallel.
# --spoa-mode 0: consensus only (fast, no MSA output)
# --spoa-mode 2: consensus + MSA (for visualization)
set -euo pipefail

# --- Parse arguments ---
while [[ $# -gt 0 ]]; do
    case "$1" in
        --fastas-dir) FASTAS_DIR="$2"; shift 2 ;;
        --alns-dir)   ALNS_DIR="$2"; shift 2 ;;
        --max-jobs)   MAX_JOBS="$2"; shift 2 ;;
        --spoa-mode)  SPOA_MODE="$2"; shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

# --- Validate ---
if [ -z "${FASTAS_DIR:-}" ] || [ -z "${ALNS_DIR:-}" ] || [ -z "${MAX_JOBS:-}" ] || [ -z "${SPOA_MODE:-}" ]; then
    echo "Usage: parallel_consensus.sh --fastas-dir DIR --alns-dir DIR --max-jobs N --spoa-mode {0|2}" >&2
    exit 1
fi

mkdir -p "$ALNS_DIR"

# --- Check for input files ---
shopt -s nullglob
fasta_files=(${FASTAS_DIR}/*.fasta)
shopt -u nullglob

if [ ${#fasta_files[@]} -eq 0 ]; then
    echo "No FASTA files found in $FASTAS_DIR - no clusters to align"
    exit 0
fi

echo "parallel_consensus.sh: aligning ${#fasta_files[@]} clusters with $MAX_JOBS parallel jobs (spoa -r $SPOA_MODE)"

# --- Run spoa in parallel ---
# Each spoa runs single-threaded; parallelism comes from multiple clusters at once.
# -r 0: consensus only (fast, no MSA)
# -r 2: consensus + MSA (needed for visualization)
printf '%s\n' "${fasta_files[@]}" | parallel -j "$MAX_JOBS" --halt now,fail=1 \
    'BASENAME=$(basename {} .fasta); \
     spoa -r '"$SPOA_MODE"' {} > '"${ALNS_DIR}"'/${BASENAME}.aln'

echo "parallel_consensus.sh: completed ${#fasta_files[@]} alignments"
