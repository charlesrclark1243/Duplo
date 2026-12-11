#!/bin/bash
#SBATCH --job-name=oral_fastdup_w
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24gb
#SBATCH --time=1-00:00:00
#SBATCH --array=0-35
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# FastDup on the oral samples, split over an array of 4-core jobs (added 2026-12-03). Task i takes every
# 36th sample of results/oral_samples (sorted), from the i-th, and runs run_titrations.sh in worker mode
# (WORKER_SAMPLES) with the arguments of slurm/oral/rel_abundances.sh and --tools fastdup: FastDup on
# Picard's sorted BAM (linked by slurm/oral/fastdup.sh), host removal, viral alignment and target statistics,
# per sample only. Samples already finished are skipped. Shared tables are left to slurm/oral/fastdup.sh,
# submitted afterwards with a dependency on this array.
#   sbatch slurm/oral/fastdup_worker.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
N=${SLURM_ARRAY_TASK_COUNT:-36}; I=${SLURM_ARRAY_TASK_ID:?array task id}
ORAL=results/experiments/oral; F=$ORAL/oral_samples/fastdup
mapfile -t ALL < <(find results/oral_samples -maxdepth 1 -name '*_trimmed.fastq.gz' -printf '%f\n' | sed 's/_trimmed\.fastq\.gz$//' | sort)
MINE=()
for k in "${!ALL[@]}"; do
    s=${ALL[$k]}
    [ $((k % N)) -eq "$I" ] || continue
    [ -s "$F/${s}_all_viruses_samtools.idxstats" ] && [ -s "$ORAL/targets/oral_samples/fastdup_${s}_selected_viral_targets.log" ] && continue
    [ -e "$F/$s.sorted.bam" ] || die "no linked Picard BAM for $s (run the link step of slurm/oral/fastdup.sh)"
    MINE+=("$s")
done
[ ${#MINE[@]} -gt 0 ] || { log "task $I: nothing to do"; exit 0; }
log "task $I of $N on $(hostname): ${MINE[*]}"
WORKER_SAMPLES=$(IFS=,; echo "${MINE[*]}") FASTDUP_TIMEOUT=${FASTDUP_TIMEOUT:-1200} \
./experiments/titrations/run_titrations.sh \
    --duplo-dir results/oral_samples \
    --blat-reads oral_samples="$TELSVIRUS_REPO/results/oral_samples" \
    --host-genome resources/hosts/Sus_Scrofa_ref_genome.fna.gz \
    --viral-genomes "$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta" \
    --strain-db "$TELSVIRUS_REPO/resources/test/strain_db.tsv" \
    --target-stats \
    --outdir $ORAL \
    --threads "${SLURM_CPUS_PER_TASK:-4}" \
    --tools fastdup || die "run_titrations.sh (worker) failed"
for s in "${MINE[@]}"; do
    [ -s "$F/${s}_all_viruses_samtools.idxstats" ] && echo "ok $s" || echo "FAILED $s"
done
