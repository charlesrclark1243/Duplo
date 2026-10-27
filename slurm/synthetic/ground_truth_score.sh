#!/bin/bash
#SBATCH --job-name=synth_ground_truth_score
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Scores the known-answer haplotype tests (main-text Section 2.2.6; Supplementary Tables S32-S33;
# Figure ground_truth_haplotypes) once their RVHaplo runs have finished: minor_rvhaplo.sh,
# crop0_ablation.sh, depth_control.sh, devider_hiv_rvhaplo.sh. Seven-strain HIV validation, step 3 of 3.
#   two-haplotype   score_rvhaplo.py (all assignments; and haplotypes covering >= 50% / 80% of the
#                   substitution sites) -> results/minor_haplotypes/rvhaplo_truth{,_minsites50,_minsites80}.tsv
#                   false_sites.py -> results/minor_haplotypes/rvhaplo_false_sites.tsv
#   seven-strain    benchmark.py score -> results/devider_hiv7/rvhaplo_{summary,matches}.tsv; its depth-control
#                   arms -> rvhaplo_depth_{summary,matches}.tsv; molecules_kept.py, compare_results.py
#                   (paired_comparisons), threshold_robustness.py (threshold_robustness, strain_separation)
#   both            read_lengths_by_arm.py -> results/{minor_haplotypes,devider_hiv7}/read_lengths.tsv
# Draw the figure afterwards with experiments/synthetic/plot_ground_truth_haplotypes.py (usage in its header).
#   sbatch slurm/synthetic/ground_truth_score.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
MH=results/minor_haplotypes
HIV=results/devider_hiv7
log "two-haplotype libraries"
python "$SYN/minor_haplotypes/score_rvhaplo.py" --root $MH --out $MH/rvhaplo_truth.tsv
python "$SYN/minor_haplotypes/score_rvhaplo.py" --root $MH --min-sites 0.5 --out $MH/rvhaplo_truth_minsites50.tsv
python "$SYN/minor_haplotypes/score_rvhaplo.py" --root $MH --min-sites 0.8 --out $MH/rvhaplo_truth_minsites80.tsv
python "$SYN/minor_haplotypes/false_sites.py" --root $MH --out $MH/rvhaplo_false_sites.tsv
log "seven-strain libraries"
python "$SYN/devider_hiv/benchmark.py" score
# The depth-control arms, in depth_control.sh's task order (accuracy, then seed, then arm).
DT=$HIV/depth_tasks.tsv
for acc in 090 095 099; do for seed in 2026 2027 2028; do for arm in raw_at_duplo duplo_at_picard; do
    echo "pcr_acc${acc}_s$seed $arm"
done; done; done > "$DT"
python "$SYN/devider_hiv/benchmark.py" score --tasks "$DT" --prefix rvhaplo_depth
python "$SYN/devider_hiv/molecules_kept.py" --root $HIV
python "$SYN/devider_hiv/compare_results.py"
python "$SYN/devider_hiv/threshold_robustness.py"
log "read lengths"
python "$SYN/read_lengths_by_arm.py" --root results
log "done"
