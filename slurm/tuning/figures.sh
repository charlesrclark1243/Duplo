#!/bin/bash
#SBATCH --job-name=tuning_figures
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Supplementary tuning figures (Additional file 1: Figure S1):
# (1) Figure S1: the library that set delta = 0.175 (dilutions-1-1: serum replicate 1, bc01), with the settings of
#     check.sh: 5 rounds x 5,000 reads, seed 0, Jaccard 0.10, edit-distance fraction 0.175, length tolerance
#     0.05, edit cap 0.50;
# (2) not in the paper (Table S12 gives its numbers): a 3 x 3 grid of the pooled edit-fraction histograms of the nine libraries of
#     check.sh, from their saved pairs.tsv. Run check.sh first.
# (3) Figure S1 as drawn in the paper: (1) re-drawn from its pairs.tsv with descriptive axis labels.
# Output: results/tuning/serum_apr03_bc01/, results/tuning/edit_frac_panels.{png,pdf},
# results/tuning/tuning_serum_rep1_bc01.{png,pdf}.
#   sbatch slurm/tuning/figures.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
python3 tuning/similarity_distribution.py results/titrations/apr03/bc01_trimmed.fastq.gz \
    --rounds 5 --size 5000 --seed 0 --jaccard 0.10 --edit-frac 0.175 --length-tol 0.05 \
    --edit-cap 0.50 --threads "${SLURM_CPUS_PER_TASK:-8}" \
    --outdir results/tuning/serum_apr03_bc01 || log "FAILED serum_apr03_bc01"
python3 tuning/plot_edit_frac_panels.py --mark 0.175 --cap 0.50 \
    --out results/tuning/edit_frac_panels \
    results/tuning/serum_apr03_bc05 results/tuning/serum_apr07_bc04 \
    results/tuning/serum_apr15_bc01 results/tuning/serum_apr15_bc05 \
    results/tuning/oral_SRR28475801 results/tuning/oral_SRR28475838 \
    results/tuning/oral_SRR28475958 results/tuning/oral_SRR28475894 \
    results/tuning/oral_SRR28475956 || log "FAILED panels"
python3 tuning/replot_similarity_paper.py results/tuning/serum_apr03_bc01/pairs.tsv \
    --jaccard 0.10 --edit-frac 0.175 --cap 0.50 --out results/tuning/tuning_serum_rep1_bc01 || log "FAILED replot"
log done
