#!/bin/bash
#SBATCH --job-name=dev_hostref_full_1m
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=128gb
#SBATCH --time=4-0:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Viral+host counterpart of full_1m_step1.sh (same resources): Picard / samtools / FastDup on the
# full 1M dataset aligned to refs_combined.fa -> results/full_1m/markdup_hostref/SCORES_hostref.tsv.
# GRAD_OUT points at an empty dir so the score part skips the gradient re-score -- that belongs to
# hostref_gradient.sh, and running it here could race the gradient job writing the same TSVs.
#   sbatch slurm/dev/hostref_full_1m.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
PARTS=index,full,score THREADS=36 GRAD_OUT=/nonexistent/skip_gradient \
    bash experiments/synthetic/run_markdup_hostref.sh
