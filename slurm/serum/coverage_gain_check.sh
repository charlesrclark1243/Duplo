#!/bin/bash
#SBATCH --job-name=serum_coverage_gain_check
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8gb
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Where Duplo's genome fraction exceeds pre-dedup's (slurm/serum/titrations.sh): re-scores
# those points with --keep-bam and attributes each extra position to base-quality filtering or
# alignment, with the cluster size, MAPQ and soft-clipping of the reads covering it.
#   sbatch slurm/serum/coverage_gain_check.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
./experiments/titrations/check_coverage_gain.sh \
    --titrations-dir results/experiments/titrations \
    --tool duplo \
    --threads "${SLURM_CPUS_PER_TASK:-2}"
