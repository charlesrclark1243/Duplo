#!/bin/bash
#SBATCH --job-name=synth_split_families
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=48gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# How often a true duplicate family is spread over several output sequences, for Duplo at the
# default setting and for the coordinate-based grouping (Supplementary Table S24).
# Output: results/split_families/split_families.tsv.
#   sbatch slurm/synthetic/split_families.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
cd "$DUPLO_REPO"
# Crop-0 rerun (2026-12-11): DUPLO_SUBDIR=crop0/ SF_OUT=results/split_families_crop0
SF_OUT=${SF_OUT:-results/split_families}; mkdir -p "$SF_OUT"
python3 experiments/synthetic/split_families.py --out "$SF_OUT/split_families.tsv" --duplo-subdir "${DUPLO_SUBDIR:-}" \
    || die "split_families.py failed"
log done
