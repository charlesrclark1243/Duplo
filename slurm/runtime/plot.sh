#!/bin/bash
#SBATCH --job-name=runtime_plot
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2gb
#SBATCH --time=00:15:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Runtime and memory figure, all five tools (Supplementary Figure S9), once every bench.sh job has
# finished. Output: results/runtime_bench/runtime_bench.{pdf,png}.
#   sbatch slurm/runtime/plot.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
python3 experiments/common/plot_runtime_bench.py --bench results/runtime_bench \
    --tools duplo,telsvirus,picard,samtools,pbmarkdup --out results/runtime_bench/runtime_bench
