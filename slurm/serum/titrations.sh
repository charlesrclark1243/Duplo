#!/bin/bash
#SBATCH --job-name=serum_titrations
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32gb
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Every serum arm through the same downstream chain (Methods, Serum dilution series): Picard MarkDuplicates,
# SAMtools markdup and pbmarkdup on Duplo's preprocessed reads, then host removal, alignment to the
# PRRSV panel, and genome fraction and mean depth of MN073106.1 with TELSVirus's target scoring
# (soft-clip cutoff 1.0, samtools mpileup's default depth cap of 8,000). Results are cached per
# dilution point, so a rerun only recomputes what is missing.
# Run after slurm/serum/duplo.sh and slurm/serum/telsvirus.sh for all three replicates.
# Output: results/experiments/titrations/ (metrics_long.tsv, targets/, coverage profiles).
#   sbatch slurm/serum/titrations.sh
# FastDup (not in the default TOOLS; cached arms are not recomputed):
#   TOOLS=duplo,blat,picard,samtools,pbmarkdup,fastdup sbatch slurm/serum/titrations.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
grep -q '^PILEUP_MAX_DEPTH=8000$' experiments/common/viral_targets.sh \
    || die "experiments/common/viral_targets.sh is not capped at 8000"
./experiments/titrations/run_titrations.sh \
    --duplo-dir results/titrations/apr03 \
    --duplo-dir results/titrations/apr07 \
    --duplo-dir results/titrations/apr15 \
    --blat-reads apr03=results/titrations/tls/rep1 \
    --blat-reads apr07=results/titrations/tls/rep2 \
    --blat-reads apr15=results/titrations/tls/rep3 \
    --host-genome resources/hosts/Sus_Scrofa_ref_genome.fna.gz \
    --viral-genomes resources/all_prrsv.genomes.fna \
    --strain-db resources/strain_db.tsv \
    --target-stats \
    --targets-panel resources/MN073106.1.fna \
    --sftclp-cutoff 1.00 \
    --outdir results/experiments/titrations \
    --threads "${SLURM_CPUS_PER_TASK:-16}" \
    --tools "${TOOLS:-duplo,blat,picard,samtools,pbmarkdup}"
