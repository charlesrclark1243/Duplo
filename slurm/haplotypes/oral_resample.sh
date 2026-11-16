#!/bin/bash
#SBATCH --job-name=hap_oral_resample
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Why do two deduplicators' outputs give different RVHaplo haplotypes (user, 2026-11-02: root cause)?
# Steps 1-2 of the investigation, one array task per line of results/haplotypes_oral/resample/tasks.tsv
# (experiments/haplotypes/oral_resample_tasks.py):
#   step 1, reproducibility  the reads one arm's run gave RVHaplo, all of them, run again (three times,
#                            and once with another thread count)
#   step 2, sampling noise   a random subset (shuf, given seed) of the reads TELSVirus's run gave RVHaplo,
#                            of a given size (Duplo's read count, or halfway to TELSVirus's)
# Input: the primary alignments of the source run's RVHaplo BAM, extracted by name from that arm's reads,
# so no host removal; then run_rvhaplo_perref.sh on the accession alone, as oral_haplotypes.sh.
# Output: results/haplotypes_oral/resample/<sample>_<label>/ (input_names.txt: the reads used).
#   sbatch --qos=<investment> --array=1-40%1 slurm/haplotypes/oral_resample.sh      (4 cores each, one at a time)
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
R=results/haplotypes_oral/resample
read -r SAMPLE ACC SRC N SEED THREADS LABEL < <(awk -F'\t' -v t="${SLURM_ARRAY_TASK_ID:?}" '$1==t{print $2, $3, $4, $5, $6, $7, $8}' $R/tasks.tsv)
[ -n "${LABEL:-}" ] || die "no task ${SLURM_ARRAY_TASK_ID} in $R/tasks.tsv"
read -r FQ DIR < <(awk -F'\t' -v s="$SAMPLE" -v a="$ACC" -v arm="$SRC" '$3==s && $5==a && $2==arm{print $7, $8}' results/haplotypes_oral/tasks.tsv)
SD=""
for b in results/haplotypes_oral results/haplotypes_pastv4; do [ -s "$b/$DIR/runs/$ACC.status" ] && SD=$b/$DIR; done
[ -n "$SD" ] || die "no $SRC run for $SAMPLE $ACC"
PT=$R/${SAMPLE}_$LABEL
TARGETS=results/haplotypes_oral/targets_$ACC.txt
mkdir -p "$PT"
activate "$BENCH_ENV"
samtools view -F 0x904 "$SD/runs/$ACC/alignment/rvhaplo_sorted.bam" | cut -f1 | sort -u > "$TMPDIR/all.txt"
if [ "$N" = all ]; then cp "$TMPDIR/all.txt" "$PT/input_names.txt"
else shuf -n "$N" --random-source=<(yes "$SEED") "$TMPDIR/all.txt" | sort > "$PT/input_names.txt"; fi
log "$SAMPLE $ACC $LABEL: $(wc -l < "$PT/input_names.txt") of $(wc -l < "$TMPDIR/all.txt") $SRC reads, seed $SEED, $THREADS threads"
seqkit grep -j "$THREADS" -f "$PT/input_names.txt" "$FQ" -o "$TMPDIR/in.fastq.gz" || die "seqkit grep failed"
activate "$DUPLO_ENV"
./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$TMPDIR/in.fastq.gz" --ref resources/$ACC.fna \
    --targets $TARGETS --outdir "$PT" --phase all --jobs 1 --threads "$THREADS" < /dev/null
rc=$?
cat "$PT"/runs/*.status 2>/dev/null
exit $rc
