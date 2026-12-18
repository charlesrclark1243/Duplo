#!/bin/bash
#SBATCH --job-name=identical_reads
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16gb
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Supplementary Note S10, exact sequence duplicates: per held-out dataset, the reads with an identical twin
# and the share of duplicates that collapsing identical reads could deduplicate
# (experiments/synthetic/identical_reads.py). Written 2026-12-18; the numbers were first computed by hand.
# Output: ${OUT:-results/review_checks/identical_reads.tsv}
#   sbatch slurm/synthetic/identical_reads.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
O=${OUT:-results/review_checks/identical_reads.tsv}
mkdir -p "$(dirname "$O")"
python experiments/synthetic/identical_reads.py "$DATA_DIR"/Synth_heldout_s2026 "$DATA_DIR"/Synth_heldout_s2027 \
    "$DATA_DIR"/Synth_heldout_s2028 > "$O" || die "identical_reads.py failed"
column -t "$O"
