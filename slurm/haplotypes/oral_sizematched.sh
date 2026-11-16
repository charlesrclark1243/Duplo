#!/bin/bash
#SBATCH --job-name=hap_oral_sizematched
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=14
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Size-matched control for the oral haplotype comparison (user, 2026-10-31): is the difference between
# Duplo's and TELSVirus's haplotypes due to depth or to which reads Duplo keeps? TELSVirus's reads aligned
# to the sample's accession (primary alignments of its RVHaplo BAM, oral_haplotypes.sh) are subsampled at
# random (shuf, seed 1) to exactly the number Duplo's output gave RVHaplo there (Duplo's status file),
# extracted from TELSVirus's deduplicated FASTQ, and run through RVHaplo as oral_haplotypes.sh. Host
# removal is unnecessary: only reads that aligned to the accession are kept.
# Output: results/haplotypes_oral/telsvirus_sub_<sample>/ (subsample_names.txt: the reads used).
#   sbatch slurm/haplotypes/oral_sizematched.sh SRR28475808 [accession]   (after both oral_haplotypes.sh runs)
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
SAMPLE="${1:?usage: sbatch slurm/haplotypes/oral_sizematched.sh <sample>}"
ACC=$(awk -F'\t' -v s="$SAMPLE" '$3==s{print $5; exit}' results/haplotypes_oral/tasks.tsv)
[ -n "$ACC" ] || die "$SAMPLE not in results/haplotypes_oral/tasks.tsv"
ACC=${2:-$ACC}   # a sample with several of the viruses: give the accession
run_dir() {  # the arm's run (tasks.tsv dir), in results/haplotypes_oral or, first sample, results/haplotypes_pastv4
    local d; d=$(awk -F'\t' -v s="$SAMPLE" -v a="$ACC" -v arm="$1" '$3==s && $5==a && $2==arm{print $8}' results/haplotypes_oral/tasks.tsv)
    for b in results/haplotypes_oral results/haplotypes_pastv4; do
        [ -s "$b/$d/runs/$ACC.status" ] && { echo "$b/$d"; return; }
    done
}
DD=$(run_dir duplo); TD=$(run_dir telsvirus)
[ -n "$DD" ] && [ -n "$TD" ] || die "run oral_haplotypes.sh for $SAMPLE first"
N=$(cut -f2 "$DD/runs/$ACC.status")
T=${SLURM_CPUS_PER_TASK:-14}
FQ=$(awk -F'\t' -v s="$SAMPLE" -v a="$ACC" '$3==s && $5==a && $2=="telsvirus"{print $7}' results/haplotypes_oral/tasks.tsv)
PT=results/haplotypes_oral/$(basename "$TD" | sed 's/^telsvirus_/telsvirus_sub_/')
TARGETS=results/haplotypes_oral/targets_$ACC.txt
mkdir -p "$PT"; [ -s $TARGETS ] || echo "$ACC" > $TARGETS
log "$SAMPLE $ACC: $N reads, as Duplo's output gave RVHaplo"
activate "$BENCH_ENV"
samtools view -F 0x904 "$TD/runs/$ACC/alignment/rvhaplo_sorted.bam" | cut -f1 | sort -u > "$TMPDIR/all.txt"
log "TELSVirus reads on $ACC: $(wc -l < "$TMPDIR/all.txt")"
shuf -n "$N" --random-source=<(yes 1) "$TMPDIR/all.txt" > "$PT/subsample_names.txt"
seqkit grep -j "$T" -f "$PT/subsample_names.txt" "$FQ" -o "$TMPDIR/sub.fastq.gz" || die "seqkit grep failed"
activate "$DUPLO_ENV"
./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$TMPDIR/sub.fastq.gz" --ref resources/$ACC.fna \
    --targets $TARGETS --outdir "$PT" --phase all --jobs 1 --threads "$T" < /dev/null
rc=$?
cat "$PT"/runs/*.status 2>/dev/null
exit $rc
