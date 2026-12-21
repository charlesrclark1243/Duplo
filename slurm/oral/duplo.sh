#!/bin/bash
#SBATCH --job-name=oral_duplo
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=256gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Duplo on the 144 oral fluid samples (main-text Results on real data; Methods, Virus detection and viral composition), with the settings of
# config/oral.yaml (seq_edit_frac 0.175, as for the serum series).
# Output: results/oral_samples/<sample>_{dedup,trimmed}.fastq.gz, <sample>_clusters.json.
#   sbatch slurm/oral/duplo.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$DUPLO_ENV"
log "Duplo $(git rev-parse --short HEAD) on the oral samples"
snakemake --profile workflow/profiles/hpc/ --configfile config/oral.yaml \
    --cores "${SLURM_CPUS_PER_TASK:-64}" \
    --set-threads similarity_cluster_all=10 merge_loop=10 anchor_similarity_cluster_all=8 anchor_merge_loop=8
