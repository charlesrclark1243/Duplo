#!/bin/bash
#SBATCH --job-name=hap_oral_lar_cluster
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=14
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# One oral run of oral_haplotypes.sh again with another RVHaplo minimum cluster size (-l/--lar_cluster;
# default 50, RVHaplo's README suggests 20-50 by input size). User, 2026-10-31: after Duplo, torovirus
# SRR28475943 had no haplotype at 9,908-11,382, where its read clusters fell below 50 reads.
# Input: the reads the original run aligned to the accession (primary alignments of its RVHaplo BAM),
# extracted from the arm's reads file, so no host removal; then run_rvhaplo_perref.sh --lar-cluster N.
# Optional fifth argument: RVHaplo -or/--overlap_read, the minimum number of shared variable sites for an
# edge between two reads (default 5). User, 2026-10-31: at 9,908-11,382 Duplo's run called 6 sites, and only
# 1.5% of its reads there covered 5 of them, so the reads could not be linked.
# Output: results/haplotypes_oral/<arm>_lc<N>[_or<M>]_<sample>[_<accession>]/ (the task's dir, settings after the arm).
#   sbatch slurm/haplotypes/oral_lar_cluster.sh SRR28475943 KM403390.1 duplo 20
#   sbatch slurm/haplotypes/oral_lar_cluster.sh SRR28475943 KM403390.1 duplo 50 3
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
SAMPLE="${1:?usage: oral_lar_cluster.sh <sample> <accession> <arm> <lar_cluster> [overlap_read]}"; ACC="${2:?}"; ARM="${3:?}"; LC="${4:?}"; OR="${5:-}"
read -r FQ DIR < <(awk -F'\t' -v s="$SAMPLE" -v a="$ACC" -v arm="$ARM" '$3==s && $5==a && $2==arm{print $7, $8}' results/haplotypes_oral/tasks.tsv)
[ -n "${DIR:-}" ] || die "$ARM $SAMPLE $ACC not in results/haplotypes_oral/tasks.tsv"
SRC=""
for b in results/haplotypes_oral results/haplotypes_pastv4; do [ -s "$b/$DIR/runs/$ACC.status" ] && SRC=$b/$DIR; done
[ -n "$SRC" ] || die "run oral_haplotypes.sh for $ARM $SAMPLE first"
T=${SLURM_CPUS_PER_TASK:-14}
PT=results/haplotypes_oral/${DIR/${ARM}_/${ARM}_lc${LC}${OR:+_or$OR}_}
TARGETS=results/haplotypes_oral/targets_$ACC.txt
mkdir -p "$PT"; [ -s $TARGETS ] || echo "$ACC" > $TARGETS
activate "$BENCH_ENV"
samtools view -F 0x904 "$SRC/runs/$ACC/alignment/rvhaplo_sorted.bam" | cut -f1 | sort -u > "$PT/input_names.txt"
log "$ARM $SAMPLE $ACC: $(wc -l < "$PT/input_names.txt") reads, lar_cluster $LC, overlap_read ${OR:-5 (default)}"
seqkit grep -j "$T" -f "$PT/input_names.txt" "$FQ" -o "$TMPDIR/in.fastq.gz" || die "seqkit grep failed"
activate "$DUPLO_ENV"
./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$TMPDIR/in.fastq.gz" --ref resources/$ACC.fna \
    --targets $TARGETS --outdir "$PT" --phase all --jobs 1 --threads "$T" --lar-cluster "$LC" ${OR:+--ovlap-read "$OR"} < /dev/null
rc=$?
cat "$PT"/runs/*.status 2>/dev/null
exit $rc
