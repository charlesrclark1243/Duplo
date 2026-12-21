#!/bin/bash
#SBATCH --job-name=synth_seq_level_survival
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48gb
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Parent survival at the sequence level (not in the current manuscript): parents at least 0.998 and at
# least 0.99 identical joined into classes. Reads results/rare_parent/*_parents.tsv, so run
# rare_parent_survival.sh first. Output: results/rare_parent/seq_level.tsv.
#   sbatch slurm/synthetic/seq_level_survival.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
cd "$DUPLO_REPO"
# Crop-0 rerun (2026-12-11): RP_OUT=results/rare_parent_crop0
RP=${RP_OUT:-results/rare_parent}
python3 experiments/synthetic/seq_level_survival.py --rare "$RP" --out "$RP/seq_level.tsv" \
    || die "seq_level_survival.py failed"
log done
