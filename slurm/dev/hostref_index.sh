#!/bin/bash
#SBATCH --job-name=dev_hostref_index
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Builds the viral+host minimap2 index (refs_combined.fa.map-ont.mmi) ONCE, before
# hostref_full_1m.sh and hostref_gradient.sh start. Both run the 'index' part too, but markdup.sh
# writes the .mmi in place with no lock, so two jobs building it at once can corrupt it; with this
# job as a dependency of both, they only ever find it already built.
#   sbatch slurm/dev/hostref_index.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
PARTS=index bash experiments/synthetic/run_markdup_hostref.sh
