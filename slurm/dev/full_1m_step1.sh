#!/bin/bash
#SBATCH --job-name=dev_full_1m_step1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=128gb
#SBATCH --time=4-0:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#   sbatch slurm/dev/full_1m_step1.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
export VIRAL_REF=$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta

# run full 1M synthetic benchmark with all step 1 tools
./experiments/synthetic/run_full_1m.sh --profile hpc --setting moderate --step1-only

# score only this job's tools into their own file (run_full_1m.sh's own scoring step above fails
# harmlessly: in selective mode it expects a merged SCORES.tsv that does not exist yet)
python experiments/synthetic/score_full_1m.py \
  --dataset $DATA_DIR/Synth_rampsim_v2 \
  --markdup-dir results/full_1m/moderate/markdup --duplo-dir none \
  --exclude duplo,telsvirus,pbmarkdup,seqkit,cdhitdup,dupaway,fastx,clumpify,triededup \
  --tsv results/full_1m/moderate/SCORES_STEP1.tsv
