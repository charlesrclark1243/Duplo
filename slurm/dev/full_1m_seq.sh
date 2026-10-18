#!/bin/bash
#SBATCH --job-name=dev_full_1m_seq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=512gb
#SBATCH --time=4-0:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#   sbatch slurm/dev/full_1m_seq.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"

# run full 1M synthetic benchmark with just Duplo and TELSVirus (excluding baselines and step 1 tools)
./experiments/synthetic/run_full_1m.sh --profile hpc --setting all --duplo-telsvirus-only

# score only this job's tools, one file per setting (run_full_1m.sh's own scoring step above fails
# harmlessly: in selective mode it expects a merged SCORES.tsv that does not exist yet)
rc=0
for SETTING in moderate loose strict; do
python experiments/synthetic/score_full_1m.py \
  --dataset $DATA_DIR/Synth_rampsim_v2 \
  --markdup-dir none --duplo-dir "results/full_1m_duplo/fullbench_$SETTING" \
  --blat-dir "$TELSVIRUS_REPO/results/full_1m_blat/fullbench_$SETTING" \
  --exclude picard,samtools,fastdup,pbmarkdup,seqkit,cdhitdup,dupaway,fastx,clumpify,triededup \
  --tsv "results/full_1m/$SETTING/SCORES_SEQ.tsv" || rc=1
done
exit $rc
