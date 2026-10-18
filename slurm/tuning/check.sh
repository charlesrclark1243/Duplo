#!/bin/bash
#SBATCH --job-name=tuning_check
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Threshold-tuning distributions (paper Section 5.2.5, Supplementary Figure S8) on four serum libraries
# other than the one used to set delta (replicate 1 bc01) and five oral samples, picked with
# random.Random(2026) from Duplo's trimmed reads, with the settings of the delta = 0.175 tuning:
# 5 rounds x 5,000 reads, seed 0, Jaccard 0.10, edit fraction 0.175, length tolerance 0.05, edit cap
# 0.50. Run after slurm/serum/duplo.sh and slurm/oral/duplo.sh.
# Output: results/tuning/<serum_<rep>_<bc> | oral_<SRR>>/similarity_distribution.{png,pdf}.
#   sbatch slurm/tuning/check.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
for f in results/titrations/apr03/bc05_trimmed.fastq.gz results/titrations/apr07/bc04_trimmed.fastq.gz \
         results/titrations/apr15/bc01_trimmed.fastq.gz results/titrations/apr15/bc05_trimmed.fastq.gz \
         results/oral_samples/SRR28475801_trimmed.fastq.gz results/oral_samples/SRR28475838_trimmed.fastq.gz \
         results/oral_samples/SRR28475958_trimmed.fastq.gz results/oral_samples/SRR28475894_trimmed.fastq.gz \
         results/oral_samples/SRR28475956_trimmed.fastq.gz; do
    case $f in results/titrations/*) name=serum_$(basename "$(dirname $f)")_$(basename $f _trimmed.fastq.gz) ;;
               *) name=oral_$(basename $f _trimmed.fastq.gz) ;; esac
    log "=== $name"
    python3 tuning/similarity_distribution.py $f --rounds 5 --size 5000 --seed 0 \
        --jaccard 0.10 --edit-frac 0.175 --length-tol 0.05 --edit-cap 0.50 \
        --threads "${SLURM_CPUS_PER_TASK:-8}" --outdir results/tuning/$name || log "FAILED $name"
done
log done
