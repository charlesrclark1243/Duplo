#!/bin/bash
#SBATCH --job-name=dev_full_1m_dupaway
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=32gb
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# fastq-dupaway gained a setting (loose = --compare-seq loose; moderate/strict = tight).
# Re-run only it at loose and strict; moderate already ran with tight.
#   sbatch slurm/dev/full_1m_dupaway.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
./experiments/synthetic/run_full_1m.sh --profile local --setting loose,strict --baselines-only \
    --exclude cdhitdup,clumpify

# Merge fastq-dupaway's rows into each setting's SCORES_BASE.tsv (every other tool is excluded, so
# its existing rows are kept), then rebuild the per-setting SCORES.tsv.
rc=0
for s in loose strict; do
python experiments/synthetic/score_full_1m.py \
  --dataset $DATA_DIR/Synth_rampsim_v2 \
  --markdup-dir none --duplo-dir none \
  --baselines-dir results/full_1m/$s/baselines \
  --exclude picard,samtools,fastdup,duplo,telsvirus,pbmarkdup,seqkit,cdhitdup,fastx,clumpify,triededup \
  --tsv results/full_1m/$s/SCORES_BASE.tsv > /dev/null || rc=1
( cd results/full_1m/$s && { head -1 SCORES_SEQ.tsv; tail -qn +2 SCORES_BASE.tsv SCORES_SEQ.tsv; } > SCORES.tsv )
done
wc -l results/full_1m/{loose,strict}/SCORES_BASE.tsv results/full_1m/{loose,strict}/SCORES.tsv
exit $rc
