#!/bin/bash
#SBATCH --job-name=dev_full_1m_score
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# run full 1M synthetic benchmark scoring with all tools
#   sbatch slurm/dev/full_1m_score.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
set -o pipefail
python experiments/synthetic/score_full_1m.py \
  --dataset $DATA_DIR/Synth_rampsim_v2 \
  --markdup-dir results/full_1m/markdup --duplo-dir results/full_1m_duplo/fullbench \
  --blat-dir $TELSVIRUS_REPO/results/full_1m_blat/fullbench \
  --baselines-dir results/full_1m/baselines --tsv results/full_1m/SCORES.tsv \
  | tee results/full_1m/SCORES.txt
