#!/bin/bash
#SBATCH --job-name=hap_make_subsamples
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Random subsamples of the input serum reads, each the size of Duplo's output at that dilution point
# (seeds 1-3), the "just subsample it" control of paper Section 2.3 (read metrics, Table S18).
# Output mirrors Duplo's layout: results/titrations_subsample/seed<s>/<rep>/<bc>_dedup.fastq.gz and
# counts.tsv. Barcodes run in parallel, one per core; a finished output is skipped on resubmission.
# Run after slurm/serum/duplo.sh.
#   sbatch slurm/haplotypes/make_subsamples.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
OUT=results/titrations_subsample
mkdir -p $OUT
work() {  # <rep> <bc>
    local apr=$1 bc=$2 trim=results/titrations/$1/$2_trimmed.fastq.gz dedup=results/titrations/$1/$2_dedup.fastq.gz
    [ -s "$trim" ] && [ -s "$dedup" ] || return 0      # replicate 1 (apr03) has no bc07
    local n; n=$(zcat "$dedup" | awk 'END{print NR/4}')
    for s in 1 2 3; do
        local o=$OUT/seed$s/$apr/${bc}_dedup.fastq.gz
        mkdir -p "$(dirname "$o")"
        [ -s "$o" ] && { echo "cached $o"; continue; }
        python3 experiments/haplotypes/subsample_reads.py --in "$trim" --n "$n" --seed "$s" --out "$o.tmp" \
            > "$o.count" && mv "$o.tmp" "$o" || { echo "FAILED $apr $bc seed$s"; rm -f "${o:?}.tmp"; }
    done
}
export -f work; export OUT
for apr in apr03 apr07 apr15; do for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do echo "$apr $bc"; done; done \
    | xargs -P "${SLURM_CPUS_PER_TASK:-4}" -n 2 bash -c 'work "$0" "$1"'
printf 'input\tinput_reads\tsubsample_reads\tseed\toutput\n' > $OUT/counts.tsv
cat $OUT/seed*/*/*.count >> $OUT/counts.tsv
log "done: $(tail -n +2 $OUT/counts.tsv | wc -l) subsamples (expect 78)"
