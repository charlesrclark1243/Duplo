#!/bin/bash
#SBATCH --job-name=synth_minor_haplotypes
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Minor haplotypes (paper Section 5.4.6, Supplementary Note S11): two-haplotype libraries built from
# the RVHaplo simulation haplotypes (Cai & Sun 2022), at RVHaplo's divergence levels (array index 0-6
# = 0.3, 0.5, 1, 2, 3, 4, 5%) and its two-haplotype abundance splits (75/25, 96/4, 98/2, 99/1),
# through RAmpSim, PCR and PBSIM3 at 90/95/99%, then Duplo (moderate) and the coordinate-based
# grouping. Needs the RVHaplo simulation data in $DATA_DIR/Simuation_haplotyping (the name of the
# published archive). See experiments/synthetic/minor_haplotypes/.
# Output: results/minor_haplotypes/{data,runs}/div<d>_minor<pct>/.
#   sbatch --array=0-6 slurm/synthetic/minor_haplotypes.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
GT="$DATA_DIR/Simuation_haplotyping/Simulation_data/ground_truth/ground_truth/2:3_haplotype"
DIVS=(0.3 0.5 1 2 3 4 5)
FILES=(div03_sequence.fasta div05_ground_truth.fasta div1_ground_truth.fasta div2_ground_truth.fasta
       div3_ground_truth.fasta div4_ground_truth.fasta div5_ground_truth.fasta)
i=${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-6}
ROOT=$DUPLO_REPO/results/minor_haplotypes
log "divergence ${DIVS[$i]}% from ${FILES[$i]} (Duplo $(git -C "$DUPLO_REPO" rev-parse --short HEAD))"
rc=0
for frac in 0.25 0.04 0.02 0.01; do
    bash "$SYN/minor_haplotypes/run_condition.sh" "$GT/${FILES[$i]}" "${DIVS[$i]}" "$frac" "$ROOT" 2026 \
        "${SLURM_CPUS_PER_TASK:-8}" || { log "FAILED: div ${DIVS[$i]} minor $frac"; rc=1; }
done
exit $rc
