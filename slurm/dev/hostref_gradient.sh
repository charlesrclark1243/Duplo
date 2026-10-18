#!/bin/bash
#SBATCH --job-name=dev_hostref_gradient
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Development library: Picard MarkDuplicates, SAMtools markdup and FastDup on every gradient cell
# aligned to the viral panel plus host, then the gradient rescored. Uses run_markdup_hostref.sh's
# defaults ($DATA_DIR/Synth_rampsim_v2, $DATA_DIR/Synth_chain).
#   sbatch slurm/dev/hostref_gradient.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
PARTS=index,gradient,score JOBS=2 THREADS=4 \
    bash experiments/synthetic/run_markdup_hostref.sh
