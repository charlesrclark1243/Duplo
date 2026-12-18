#!/bin/bash
#SBATCH --job-name=raw_vs_consensus
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16gb
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Supplementary Note S11: the core_nt search of Duplo's consensus sequences against the search of the raw
# member reads of the same duplicate groups, in the 25 oral fluid datasets of slurm/common/raw_member_nt_blast.sh
# (species agreement per group, genome fraction per species, best-hit identity). Run after every raw-read
# chunk of raw_member_nt_blast.sh is done. This is the command that wrote the paper's
# results/duplo_only/oral/raw_blast/compare_final/ (2026-11-24); written down as a script 2026-12-18.
#   sbatch slurm/oral/raw_vs_consensus_compare.sh
#   OUT=<dir> sbatch slurm/oral/raw_vs_consensus_compare.sh   # elsewhere, e.g. to check reproducibility
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
O=${OUT:-results/duplo_only/oral/raw_blast/compare_final}
python experiments/common/raw_vs_consensus_compare.py --out "$O" || die "raw_vs_consensus_compare.py failed"
log "done -> $O"
