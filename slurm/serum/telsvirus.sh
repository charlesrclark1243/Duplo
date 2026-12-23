#!/bin/bash
#SBATCH --job-name=serum_telsvirus
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=128gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# TELSVirus (commit e7a93dd with experiments/synthetic/blat_clusters_json.patch applied) on one serum
# replicate, at its defaults, through its deduplication step only (Methods, Serum dilution series). Its
# deduplicated and trimmed reads and cluster JSONs are then copied into Duplo's results tree, where
# every downstream serum step reads them: results/titrations/tls/<rep1|rep2|rep3>/.
# Needs NCBI_EMAIL (TELSVirus requires one), TELSVirus's resources/apr03 etc. (the serum reads) and
# resources/hosts/Sus_Scrofa_ref_genome.fna.gz (the host genome, as in resources/README.md).
#   NCBI_EMAIL=you@example.org sbatch slurm/serum/telsvirus.sh apr03
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
REP="${1:?usage: sbatch slurm/serum/telsvirus.sh <apr03|apr07|apr15>}"
case "$REP" in apr03) RUN=rep1 ;; apr07) RUN=rep2 ;; apr15) RUN=rep3 ;; *) die "unknown replicate $REP" ;; esac
[ -n "$NCBI_EMAIL" ] || die "set NCBI_EMAIL"
check_telsvirus_barcodes
cd "$TELSVIRUS_REPO"
git apply --check -R "$DUPLO_REPO/experiments/synthetic/blat_clusters_json.patch" 2>/dev/null \
    || die "apply $DUPLO_REPO/experiments/synthetic/blat_clusters_json.patch to $TELSVIRUS_REPO first"
log "TELSVirus $(git rev-parse --short HEAD) on serum $REP ($RUN)"
activate "$DUPLO_ENV"
snakemake --profile workflow/profiles/hpc/ --configfile "$DUPLO_REPO/config/telsvirus/titrations/$REP.yaml" \
    --config email="$NCBI_EMAIL" --cores "${SLURM_CPUS_PER_TASK:-64}" --until deduplicate \
    --resources blat_slots=1 --set-resources blat_clustered_reads:blat_slots=1 \
    || die "TELSVirus failed"
SRC="$TELSVIRUS_REPO/results/serum_titrations/$RUN"; DST="$DUPLO_REPO/results/titrations/tls/$RUN"
mkdir -p "$DST"
cp "$SRC"/*_dedup.fastq.gz "$SRC"/*_trimmed.fastq.gz "$SRC"/*_clusters.json "$DST"/
log "copied $(ls "$DST"/*_dedup.fastq.gz | wc -l) samples to $DST"
