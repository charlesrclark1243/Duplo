#!/bin/bash
#SBATCH --job-name=serum_jackpot_bin_cap
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Does a larger bin cap M collapse the replicate 2 bc09 PCR jackpot further, and at what cost
# (Supplementary Note S9)? At the default M = 40,000 the 370,312-copy family was left as
# 10,035 reads (2,371 consensus sequences, 7,664 unclustered). Duplo runs on that one library with the
# serum settings (config/titrations/apr07.yaml, the threads of duplo.sh) and seq_max_bin_size = M;
# everything else unchanged. Wall time and peak memory come from the scheduler (one job per M), the
# family count from experiments/titrations/jackpot_family_count.py, which reproduces 10,035 / 2,371 /
# 7,664 on the published output. Output: results/jackpot_cap/M<M>/ (run.tsv, family.tsv).
#   sbatch slurm/serum/jackpot_bin_cap.sh 40000     # also 80000, 160000
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
M="${1:?usage: sbatch slurm/serum/jackpot_bin_cap.sh <bin cap M>}"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
OUT=results/jackpot_cap/M$M
mkdir -p "$OUT/reads/bc09"
ln -sf "$DUPLO_REPO/resources/apr07/bc09/"* "$OUT/reads/bc09/"
T=${SLURM_CPUS_PER_TASK:-16}
activate "$DUPLO_ENV"
log "Duplo $(git rev-parse --short HEAD) on replicate 2 bc09, seq_max_bin_size=$M"
t0=$(date +%s)
snakemake --profile workflow/profiles/hpc/ --configfile config/titrations/apr07.yaml --nolock \
    --config reads="$OUT/reads" output="$OUT/" run_id=run seq_edit_frac=0.175 seq_max_bin_size="$M" \
    --cores "$T" \
    --set-threads similarity_cluster_all=10 merge_loop=10 anchor_similarity_cluster_all=8 anchor_merge_loop=8 \
    -- "$OUT/run/bc09_dedup.fastq.gz" > "$OUT/snakemake.log" 2>&1
rc=$?
echo -e "M\t$M\twall_s\t$(( $(date +%s) - t0 ))\texit\t$rc" | tee "$OUT/run.tsv"
[ $rc -eq 0 ] || die "Duplo failed (see $OUT/snakemake.log)"
activate "$BENCH_ENV"
minimap2 -ax map-ont --secondary=no -t "$T" resources/MN073106.1.fna "$OUT/run/bc09_dedup.fastq.gz" 2>/dev/null \
    | python3 experiments/titrations/jackpot_family_count.py --label "M$M" | tee "$OUT/family.tsv" || die "jackpot_family_count.py failed"
zcat "$OUT/run/bc09_dedup.fastq.gz" | awk 'END{print "output reads", NR/4}' | tee -a "$OUT/family.tsv" || die "output read count failed"
log "done"
