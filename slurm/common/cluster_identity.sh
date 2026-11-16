#!/bin/bash
#SBATCH --job-name=cluster_identity
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Within-cluster identity of Duplo's clusters and of Picard MarkDuplicates' coordinate groups on the oral
# samples (advisor, 2026-11-03: "if you calculate the average ANI over the clusters, do we win at all?";
# experiments/common/cluster_identity.py). Every sample with both a Duplo clusters.json and a Picard BAM,
# split into four chunks run side by side, then pooled.
# Output: results/cluster_identity/oral/part{0..3}/groups.tsv and summary.txt
#   sbatch -A boucher --qos=boucher slurm/common/cluster_identity.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
O=results/cluster_identity/oral
mkdir -p "$O"
mapfile -t S < <(for b in results/experiments/oral/oral_samples/picard/*.sorted.bam; do
    s=$(basename "$b" .sorted.bam); [ -s "results/oral_samples/${s}_clusters.json" ] && echo "$s"; done)
log "${#S[@]} samples"
for k in 0 1 2 3; do
    list=$(for ((i=k; i<${#S[@]}; i+=4)); do echo "${S[$i]}"; done | paste -sd,)
    python experiments/common/cluster_identity.py --samples "$list" --out "$O/part$k" > "$O/part$k.log" 2>&1 &
done
wait
python experiments/common/cluster_identity.py --summarize "$O"/part*/groups.tsv | tee "$O/summary.txt"
log done
