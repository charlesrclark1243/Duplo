#!/bin/bash
#SBATCH --job-name=hap_oral_haplotypes
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=14
#SBATCH --mem=64gb
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Oral fluid haplotypes after Duplo and after TELSVirus (user, 2026-10-31: is the PAstV4 effect, fewer
# fragment haplotypes after Duplo, common?). One array task per run of results/haplotypes_oral/tasks.tsv
# (experiments/haplotypes/oral_haplotype_pairs.py): host removal as select_targets.sh, then RVHaplo on the
# sample's best-covered accession alone (run_rvhaplo_perref.sh), as the serum fixed-reference runs.
# The accession is cut from the TELSVirus viral panel into resources/<accession>.fna if missing.
# Output: results/haplotypes_oral/<dir of the task>/ (<arm>_<sample>, or <arm>_<sample>_<accession> for the
# pairs after the first 12). Extract every accession first (see below) so tasks do not write one at once.
# Summarize with summarize_oral_haplotypes.py.
# The first sample (SRR28475878, tasks 1-2) first ran as Jobs/pastv4_haplotypes.sh into
# results/haplotypes_pastv4/, with the same commands.
#   python experiments/haplotypes/oral_haplotype_pairs.py
#   python experiments/haplotypes/oral_haplotype_pairs.py --all          (all 172 pairs, 344 runs)
#   for a in $(cut -f5 results/haplotypes_oral/tasks.tsv | tail -n +2 | sort -u); do [ -s resources/$a.fna ] || \
#       { samtools faidx <TELSVirus panel> $a > resources/$a.fna && samtools faidx resources/$a.fna; }; done
#   sbatch --array=1-24%4 slurm/haplotypes/oral_haplotypes.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
TASKS=results/haplotypes_oral/tasks.tsv
read -r ARM SAMPLE ACC IN DIR < <(awk -F'\t' -v t="${SLURM_ARRAY_TASK_ID:?}" '$1==t{print $2, $3, $5, $7, $8}' $TASKS)
[ -n "${ARM:-}" ] || die "no task ${SLURM_ARRAY_TASK_ID} in $TASKS"
[ -s "$IN" ] || die "missing reads: $IN"
T="${SLURM_CPUS_PER_TASK:-14}"
OUT=results/haplotypes_oral
PT=$OUT/$DIR
TARGETS=$OUT/targets_${ACC}.txt
mkdir -p "$PT"
[ -s $TARGETS ] || echo "$ACC" > $TARGETS
log "task ${SLURM_ARRAY_TASK_ID}: $ARM $SAMPLE $ACC ($(stat -c%s "$IN") bytes)"

D=${TMPDIR:?}/host_${ARM}_${SAMPLE}; mkdir -p "$D"
NONHOST=$D/non_host.fastq.gz
(
    activate rvhaplo
    if [ ! -s resources/$ACC.fna ]; then
        samtools faidx "$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta" "$ACC" \
            > resources/$ACC.fna && samtools faidx resources/$ACC.fna || exit 1
    fi
    HOST=resources/hosts/Sus_Scrofa_ref_genome.fna.gz
    minimap2 --secondary=no -t "$T" -a "$HOST" "$IN" 2>/dev/null \
        | samtools view -Sb - | samtools sort -@ "$T" -o "$D/host_sorted.bam" - || exit 1
    samtools index "$D/host_sorted.bam"
    samtools view -h -F 2048 -b "$D/host_sorted.bam" | samtools idxstats - > "$PT/host.idxstats"
    samtools view -h -f 4 -b "$D/host_sorted.bam" -o "$D/host_removed.bam"
    samtools fastq "$D/host_removed.bam" 2>/dev/null | bgzip -@ "$T" -c > "$NONHOST" || exit 1
    rm -f "$D/host_sorted.bam" "$D/host_sorted.bam.bai" "$D/host_removed.bam"
) || die "host removal failed"

activate "$DUPLO_ENV"
./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$NONHOST" --ref resources/$ACC.fna \
    --targets $TARGETS --outdir "$PT" --phase all --jobs 1 --threads "$T" < /dev/null
rc=$?
cat "$PT"/runs/*.status 2>/dev/null
log "haplotypes: $(grep -c '>' "$PT"/runs/$ACC/rvhaplo_haplotypes.fasta 2>/dev/null || echo 0); exit $rc"
exit $rc
