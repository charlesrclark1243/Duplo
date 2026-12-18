#!/bin/bash
#SBATCH --job-name=tuning_pairs_s12
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Supplementary Table S12: edit fraction between pairs of reads in nine real datasets (four serum dilution
# points, five oral fluid datasets), with the delta = 0.175 tuning settings of check.sh (5 rounds x 5,000
# reads, seed 0, Jaccard 0.10, edit fraction 0.175, length tolerance 0.05, edit cap 0.50).
# make_supplement_tables.py (table_edit_frac) reads <OUT>/<name>/pairs.tsv. This is the command of job
# 55288985 (2026-12-11), which regenerated the pairs.tsv files deleted from results/tuning/; written down
# as a script 2026-12-18. OUT defaults to that job's output folder.
#   sbatch slurm/tuning/edit_frac_table.sh            # OUT=results/tuning_rerun_2026-12-11
#   OUT=<dir> sbatch slurm/tuning/edit_frac_table.sh   # elsewhere, e.g. to check reproducibility
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
O=${OUT:-results/tuning_rerun_2026-12-11}
mkdir -p "$O"
rc=0
for f in results/titrations/apr03/bc05_trimmed.fastq.gz results/titrations/apr07/bc04_trimmed.fastq.gz \
         results/titrations/apr15/bc01_trimmed.fastq.gz results/titrations/apr15/bc05_trimmed.fastq.gz \
         results/oral_samples/SRR28475801_trimmed.fastq.gz results/oral_samples/SRR28475838_trimmed.fastq.gz \
         results/oral_samples/SRR28475958_trimmed.fastq.gz results/oral_samples/SRR28475894_trimmed.fastq.gz \
         results/oral_samples/SRR28475956_trimmed.fastq.gz; do
    case $f in
        results/titrations/*) name=serum_$(basename "$(dirname "$f")")_$(basename "$f" _trimmed.fastq.gz) ;;
        *) name=oral_$(basename "$f" _trimmed.fastq.gz) ;;
    esac
    log "=== $name"
    python3 tuning/similarity_distribution.py "$f" --rounds 5 --size 5000 --seed 0 --jaccard 0.10 \
        --edit-frac 0.175 --length-tol 0.05 --edit-cap 0.50 --threads "${SLURM_CPUS_PER_TASK:-8}" \
        --outdir "$O/$name" || { log "FAILED $name"; rc=1; }
done
log "Duplo $(git rev-parse --short HEAD)"
exit $rc
