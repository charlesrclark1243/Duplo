#!/bin/bash
#SBATCH --job-name=synth_full1m
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=160gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Main benchmark on one held-out library (main-text Results on simulated data, Figure 2, Supplementary Tables
# S1-S3): every method at the loose, moderate and strict settings of experiments/synthetic/settings.tsv
# (the paper reports the default), scored at read and pair level. Duplo and TELSVirus write to setting directories that
# do not name the library, so they are moved aside before (anything left over) and after (this
# library's outputs) the run. Output: results/heldout/s<seed>/{full_1m,full_1m_duplo,full_1m_blat}/.
# TELSVirus runs on the synthetic reads, which carry no barcodes; it needs the patched checkout
# described in slurm/README.md.
#   sbatch slurm/synthetic/full1m.sh 2026       # also 2027, 2028
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: sbatch slurm/synthetic/full1m.sh <seed>}"
activate "$BENCH_ENV"
DATASET=$(lib "$SEED"); OUTDIR=$(res "$SEED")/full_1m
[ -e "$OUTDIR" ] && die "$OUTDIR already exists"
move_aside "$(res "$SEED")/found_before/full_1m_duplo" "$DUPLO_REPO"/results/full_1m_duplo/fullbench_*
move_aside "$(res "$SEED")/found_before/full_1m_blat"  "$TELSVIRUS_REPO"/results/full_1m_blat/fullbench_*
cd "$DUPLO_REPO"
log "run_full_1m.sh --profile hpc --setting all  DATASET=$DATASET OUTDIR=$OUTDIR"
DATASET=$DATASET OUTDIR=$OUTDIR bash "$SYN/run_full_1m.sh" --profile hpc --setting all
rc=$?
log "run_full_1m.sh exited $rc"
move_aside "$(res "$SEED")/full_1m_duplo" "$DUPLO_REPO"/results/full_1m_duplo/fullbench_*
move_aside "$(res "$SEED")/full_1m_blat"  "$TELSVIRUS_REPO"/results/full_1m_blat/fullbench_*
exit $rc
