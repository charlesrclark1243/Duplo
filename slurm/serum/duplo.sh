#!/bin/bash
#SBATCH --job-name=serum_duplo
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=48gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Duplo on one replicate of the PRRSV serum dilution series (Methods, Serum dilution series), with the settings of
# config/titrations/<rep>.yaml (seq_edit_frac 0.175, set by the tuning of Additional file 1: Figure S1).
# Output: results/titrations/<rep>/<bc>_{dedup,trimmed}.fastq.gz, <bc>_clusters.json.
#   sbatch slurm/serum/duplo.sh apr03      # replicate 1 (also apr07 = 2, apr15 = 3)
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
REP="${1:?usage: sbatch slurm/serum/duplo.sh <apr03|apr07|apr15>}"
cd "$DUPLO_REPO"
activate "$DUPLO_ENV"
log "Duplo $(git rev-parse --short HEAD) on serum $REP"
snakemake --profile workflow/profiles/hpc/ --configfile "config/titrations/$REP.yaml" \
    --cores "${SLURM_CPUS_PER_TASK:-32}" \
    --set-threads similarity_cluster_all=10 merge_loop=10 anchor_similarity_cluster_all=8 anchor_merge_loop=8
