#!/bin/bash
#SBATCH --job-name=runtime_plot
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2gb
#SBATCH --time=00:15:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Runtime and memory figure of the nested benchmark (main-text Figure 6): Duplo, TELSVirus, Picard
# MarkDuplicates, SAMtools markdup, FastDup and pbmarkdup, seeds 2026-2028, up to 8,388,608 reads, once
# every bench.sh job of submit_nested.sh and submit_fastdup.sh has finished.
# Output: results/runtime_bench_nested/runtime_bench.{pdf,png}.
#   sbatch slurm/runtime/plot.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
python3 experiments/common/plot_runtime_bench.py --bench results/runtime_bench_nested --nested \
    --tools duplo,telsvirus,picard,samtools,fastdup,pbmarkdup --max-reads 8388608 \
    --out results/runtime_bench_nested/runtime_bench
