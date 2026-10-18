#!/bin/bash
#SBATCH --job-name=runtime_prep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Runtime and memory benchmark, step 1 (paper Sections 2.6 and 5.7): the two largest serum libraries
# by raw size (replicate 3 bc01 SRR28475787 and bc02 SRR28475872) concatenated into one raw file,
# then seeded subsamples of exactly 2^7 to 2^21 reads (seed 1), one subdirectory per sample as Duplo
# and TELSVirus expect. Output: results/runtime_bench/reads/k{07..21}/bench/bench.fastq.gz.
#   sbatch slurm/runtime/prep.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
B=results/runtime_bench
mkdir -p $B/reads
ALL=$B/reads/combined.fastq.gz
[ -s $ALL ] || cat resources/apr15/bc01/SRR28475787.fastq.gz resources/apr15/bc02/SRR28475872.fastq.gz > $ALL
N=$(zcat $ALL | awk 'END{print NR/4}')
log "combined reads: $N"
one() {  # <k>
    local k=$1 n=$((2**10#$1)) o=$B/reads/k$1/bench/bench.fastq.gz
    mkdir -p "$(dirname "$o")"
    [ -s "$o" ] && { echo "cached k$k"; return 0; }
    [ "$n" -le "$N" ] || { echo "k$k: $n > $N reads available, skipped"; return 0; }
    python3 experiments/haplotypes/subsample_reads.py --in $ALL --n $n --seed 1 --out $o.tmp \
        > $o.count && mv $o.tmp $o || { echo "FAILED k$k"; rm -f "${o:?}.tmp"; }
}
export -f one; export B ALL N
printf '%s\n' 07 08 09 10 11 12 13 14 15 16 17 18 19 20 21 | xargs -P "${SLURM_CPUS_PER_TASK:-4}" -n 1 bash -c 'one "$0"'
cat $B/reads/k*/bench/*.count > $B/reads/counts.tsv
log "done: $(wc -l < $B/reads/counts.tsv) subsamples"
