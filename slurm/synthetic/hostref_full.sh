#!/bin/bash
#SBATCH --job-name=synth_hostref_full
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=96gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Picard MarkDuplicates, SAMtools markdup and FastDup on one held-out library aligned to the complete
# reference (viral panel + host; Supplementary Methods, Running the methods), the coordinate-based rows of Figure 2 and
# Supplementary Tables S1-S3. Output: results/heldout/s<seed>/markdup_hostref/SCORES_hostref.tsv.
#   sbatch slurm/synthetic/hostref_full.sh 2026      # also 2027, 2028
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: sbatch slurm/synthetic/hostref_full.sh <seed>}"
activate "$BENCH_ENV"
DATASET=$(lib "$SEED"); FULL_OUT=$(res "$SEED")/markdup_hostref
export DATASET FULL_OUT COMBINED_REF=$DATASET/refs_combined.fa
export CHAIN=/nonexistent GRAD_OUT=/nonexistent    # the gradient is scored by its own jobs
cd "$DUPLO_REPO"
PARTS=index,full THREADS=${SLURM_CPUS_PER_TASK:-12} bash "$SYN/run_markdup_hostref.sh" || die "markdup failed"
python3 "$SYN/score_full_1m.py" --dataset "$DATASET" --markdup-dir "$FULL_OUT" \
    --duplo-dir /dev/null \
    --exclude duplo,telsvirus,pbmarkdup,fastx,cdhitdup,seqkit,clumpify,triededup,dupaway \
    --tsv "$FULL_OUT/SCORES_hostref.tsv" | tee "$FULL_OUT/SCORES_hostref.txt"
exit "${PIPESTATUS[0]}"
