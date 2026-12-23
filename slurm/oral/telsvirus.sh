#!/bin/bash
#SBATCH --job-name=oral_telsvirus
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=256gb
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# TELSVirus (commit e7a93dd with experiments/synthetic/blat_clusters_json.patch applied) on the 144
# oral fluid samples, at its defaults, through its deduplication step (Methods, Virus detection and viral composition). The oral
# analysis reads its deduplicated reads from $TELSVIRUS_REPO/results/oral_samples/. Snakemake keeps
# finished steps, so a job that runs out of time continues where it stopped when submitted again.
# Needs NCBI_EMAIL, TELSVirus's resources/oral_samples (the oral reads) and
# resources/hosts/Sus_Scrofa_ref_genome.fna.gz (the host genome, as in resources/README.md).
#   NCBI_EMAIL=you@example.org sbatch slurm/oral/telsvirus.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
[ -n "$NCBI_EMAIL" ] || die "set NCBI_EMAIL"
check_telsvirus_barcodes
cd "$TELSVIRUS_REPO"
git apply --check -R "$DUPLO_REPO/experiments/synthetic/blat_clusters_json.patch" 2>/dev/null \
    || die "apply $DUPLO_REPO/experiments/synthetic/blat_clusters_json.patch to $TELSVIRUS_REPO first"
log "TELSVirus $(git rev-parse --short HEAD) on the oral samples"
activate "$DUPLO_ENV"
snakemake --profile workflow/profiles/hpc/ --configfile "$DUPLO_REPO/config/telsvirus/oral.yaml" \
    --config email="$NCBI_EMAIL" --cores "${SLURM_CPUS_PER_TASK:-64}" --until deduplicate \
    --resources blat_slots=1 --set-resources blat_clustered_reads:blat_slots=1
