#!/bin/bash
#SBATCH --job-name=serum_jackpot_ends
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16gb
#SBATCH --time=0-01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Start/end histograms of the replicate 2 bc09 PCR jackpot (trimming-shift test) and the share of
# split fragments among its copies. See experiments/titrations/jackpot_ends.py.
#   sbatch slurm/serum/jackpot_ends.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
minimap2 -ax map-ont --secondary=no -t "${SLURM_CPUS_PER_TASK:-2}" resources/MN073106.1.fna \
    results/titrations/apr07/bc09_trimmed.fastq.gz 2>/dev/null \
    | python3 experiments/titrations/jackpot_ends.py --out results/jackpot_ends
echo "done $(date)"
