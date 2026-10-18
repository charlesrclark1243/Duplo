#!/bin/bash
#SBATCH --job-name=dev_gradient
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Parent-similarity gradient, all three settings, from scratch.
# Needs in $DATA_DIR/: Synth_rampsim_v2/, founder_ani_u8.npy,
# founder_ani_matrix.tsv.ids (and Synth_chain/ if the existing cells are to be reused).
#   sbatch slurm/dev/gradient.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
# Stay within 8 cores: 1 snakemake job (Duplo / TLS-BLAT) x --cores 8 at a time, and
# 1 markdup job x 8 threads (minimap2 / samtools / FastDup).
export SNAKE_JOBS=1
export MARKDUP_JOBS=1
export FORCE=1

mkdir -p results/gradient
bash experiments/synthetic/run_gradient.sh --setting all 2>&1 \
    | tee results/gradient/run_$(date +%Y%m%d_%H%M).log
exit ${PIPESTATUS[0]}
