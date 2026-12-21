#!/bin/bash
#SBATCH --job-name=serum_compare_preprocessing
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Do Duplo's and TELSVirus's preprocessing return the same serum reads (Methods, Serum dilution series)? Every
# other serum arm starts from Duplo's trimmed reads (results/titrations/<rep>/<bc>_trimmed.fastq.gz),
# TELSVirus from its own (results/titrations/tls/<rep>/<bc>_trimmed.fastq.gz, copied there by
# telsvirus.sh); experiments/titrations/compare_preprocessing.py compares them point by point.
# Output: results/review_checks/preprocessing_comparison.tsv.
#   sbatch slurm/serum/compare_preprocessing.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
mkdir -p results/review_checks
python experiments/titrations/compare_preprocessing.py --out results/review_checks/preprocessing_comparison.tsv
log "done -> results/review_checks/preprocessing_comparison.tsv"
