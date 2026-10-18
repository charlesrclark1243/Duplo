#!/bin/bash
#SBATCH --job-name=synth_oracle_coord
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16gb
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Oracle coordinate-based grouping from the truth table (true source and fragment start; and start
# and end), three held-out libraries x accuracies (Supplementary Table S22).
# Output: results/oracle_coord/oracle_scores.tsv.
#   sbatch slurm/synthetic/oracle_coord.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
cd "$DUPLO_REPO"
python3 experiments/synthetic/oracle_coord.py --out results/oracle_coord/oracle_scores.tsv
log done
