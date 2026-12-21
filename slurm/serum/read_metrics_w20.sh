#!/bin/bash
#SBATCH --job-name=serum_read_metrics_w20
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=32gb
#SBATCH --time=0-12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Distinct fragment ends with a 20-bp window added (0, 5, 10, 20), for the arms the paper compares:
# input, Duplo, Picard, and the three size-matched random subsamples (not in the current manuscript). Checks
# whether Picard's lead in end classes at the most concentrated points shrinks as the window widens
# (end wander in large families). Same commands as slurm/serum/read_metrics.sh, with --windows added.
# Output: results/read_metrics_w20/.
#   sbatch slurm/serum/read_metrics_w20.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
OUT=results/read_metrics_w20 ARMS="pre_dedup duplo picard subsample_s1 subsample_s2 subsample_s3" \
    bash <(sed 's|--reads-in "\$n"|--windows 0,5,10,20 --reads-in "$n"|' slurm/serum/read_metrics.sh)
