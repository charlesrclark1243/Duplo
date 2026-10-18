#!/bin/bash
#SBATCH --job-name=serum_picard_start_saturation
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16gb
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Follow-up to slurm/serum/picard_singleref.sh: Picard's single-reference output plateaus near 30,000
# reads. Counts Picard's single-end duplicate keys (unclipped 5' coordinate + strand) in the
# input and survivors at every titration point, to test whether the ~2 x genome-length key space
# caps it. Output: results/picard_singleref/start_saturation/start_saturation.tsv
#   sbatch slurm/serum/picard_start_saturation.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
./experiments/titrations/picard_start_saturation.sh --threads "${SLURM_CPUS_PER_TASK:-8}"
