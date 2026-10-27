#!/bin/bash
#SBATCH --job-name=synth_hiv7_rvhaplo
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Seven-strain HIV validation, step 2 of 3: RVHaplo on each arm's full output of each PCR library,
# against OR483991.1 (run_rvhaplo_perref.sh, RVHaplo's defaults). One array task per (library, arm),
# 3 seeds x 3 accuracies x 3 arms = 27, in benchmark.py's rvhaplo_tasks() order:
#   pre_dedup  the reads before deduplication;  duplo  Duplo's output;  picard  the reads Picard kept.
# A run that completes with no haplotype is kept and scored as such, not treated as a failure.
# Run devider_hiv_prepare.sh first. Output: results/devider_hiv7/<condition>/rvhaplo/<arm>/.
#   sbatch --array=0-26 slurm/synthetic/devider_hiv_rvhaplo.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
i=${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-26}
ACCS=(090 095 099); ARMS=(pre_dedup duplo picard)
C=pcr_acc${ACCS[$(((i / 3) % 3))]}_s$((2026 + i / 9)); ARM=${ARMS[$((i % 3))]}
cd "$DUPLO_REPO"
R=$DUPLO_REPO/results/devider_hiv7/$C
[ -f "$R/preparation.complete" ] || die "inputs of $C not prepared: run devider_hiv_prepare.sh"
case "$ARM" in
    pre_dedup) READS=$R/reads.fq.gz ;;
    duplo)     READS=$R/duplo/$C/sample_dedup.fastq.gz ;;
    picard)    READS=$R/picard_kept.fq.gz ;;
esac
OUT=$R/rvhaplo/$ARM
mkdir -p "$OUT"
activate "$DUPLO_ENV"
log "task $i: $C $ARM"
./experiments/haplotypes/run_rvhaplo_perref.sh --reads "$READS" \
    --ref "$DATA_DIR/devider_hiv7/reference.fasta" --outdir "$OUT" \
    --phase all --jobs 1 --threads "${SLURM_CPUS_PER_TASK:-8}"
[ -f "$OUT/runs/OR483991.1.done" ] || die "RVHaplo did not finish $C $ARM"
cat "$OUT/runs/OR483991.1.status"
log "finished $C $ARM"
