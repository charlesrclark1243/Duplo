#!/bin/bash
#SBATCH --job-name=dev_full_1m_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=512gb
#SBATCH --time=4-0:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# run full 1M synthetic benchmark with all baselines
#   sbatch slurm/dev/full_1m_base.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
./experiments/synthetic/run_full_1m.sh --profile hpc --setting all --baselines-only

# score only this job's tools, one file per setting (run_full_1m.sh's own scoring step above fails
# harmlessly: in selective mode it expects a merged SCORES.tsv that does not exist yet). loose and
# strict hold only cd-hit-dup and Clumpify; the other baselines are scored under moderate.
rc=0
for SETTING in moderate loose strict; do
python experiments/synthetic/score_full_1m.py \
  --dataset $DATA_DIR/Synth_rampsim_v2 \
  --markdup-dir none --duplo-dir none \
  --baselines-dir "results/full_1m/$SETTING/baselines" \
  --exclude picard,samtools,fastdup,duplo,telsvirus \
  --tsv "results/full_1m/$SETTING/SCORES_BASE.tsv" || rc=1
done
exit $rc
