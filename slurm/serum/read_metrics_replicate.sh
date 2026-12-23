#!/bin/bash
#SBATCH --job-name=serum_read_metrics
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=0-06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# 2026-10-11 rerun of read_metrics.sh into results/read_metrics_split/, adding --split-consensus for
# the duplo arm (consensus reads vs pass-through singletons, by read name) for the paper's serum section.
#
# Read-level metrics of the serum dilution series (Additional file 2: Table S6; Supplementary Note S9),
# independent of Duplo's clusters: reads aligned to MN073106.1, per-read identity and distinct fragment
# ends, for every arm x barcode (experiments/haplotypes/read_metrics.py). The subsample_s* arms are the
# size-matched random subsamples of slurm/haplotypes/make_subsamples.sh; the *_sub arms (ARMS=...) read
# tool subsamples whose job was removed on 2026-12-18 and are not in the default arm list.
# Run after slurm/haplotypes/make_subsamples.sh and slurm/serum/titrations.sh.
# Per-replicate variant of read_metrics.sh (one replicate, stops at the first failure). Called by
# titrations_replicate.sh, which sets TITRATION, OUT and ARMS:
#   TITRATION=apr03 OUT=<dir> ARMS=telsvirus bash slurm/serum/read_metrics_replicate.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
REF=resources/MN073106.1.fna
OUT="${OUT:-results/read_metrics_split}"   # override for an extra run so the default run's files are not removed
mkdir -p $OUT
SUMMARY=$OUT/read_metrics.tsv; HIST=$OUT/identity_hist.tsv
rm -f "${SUMMARY:?}" "${HIST:?}"
T="${SLURM_CPUS_PER_TASK:-8}"

reads_for() {  # <arm> <apr> <bc>
    local rep; case "$2" in apr03) rep=rep1 ;; apr07) rep=rep2 ;; apr15) rep=rep3 ;; esac
    case "$1" in
        pre_dedup)  echo "results/titrations/$2/$3_trimmed.fastq.gz" ;;
        duplo)      echo "results/titrations/$2/$3_dedup.fastq.gz" ;;
        subsample_s1|subsample_s2|subsample_s3) echo "results/titrations_subsample/seed${1#subsample_s}/$2/$3_dedup.fastq.gz" ;;
        telsvirus)  echo "results/titrations/tls/$rep/$3_dedup.fastq.gz" ;;
        picard|samtools|pbmarkdup) echo "results/experiments/titrations/$2/$1/$3_dedup.fastq.gz" ;;
        picard_sub|samtools_sub|telsvirus_sub|pbmarkdup_sub) echo "results/titrations_toolsub/${1%_sub}/$2/$3_dedup.fastq.gz" ;;
    esac
}

echo "minimap2 $(minimap2 --version)  ref $REF  $(date '+%F %T')"
for arm in ${ARMS:-duplo subsample_s1 subsample_s2 subsample_s3 pre_dedup telsvirus picard samtools pbmarkdup}; do
for apr in "${TITRATION:?}"; do for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
    r=$(reads_for $arm $apr $bc)
    if [ ! -s "$r" ]; then [ "$apr$bc" = apr03bc07 ] || echo "MISSING: $arm $apr $bc ($r)"; continue; fi
    n=$(zcat "$r" | awk 'END{print NR/4}')
    echo "=== $arm $apr $bc  reads=$n  $(date '+%T')"
    split=()
    if [ "$arm" = duplo ]; then
        nc=$(zcat "$r" | awk 'NR%4==1{split($1,a," "); if (a[1] ~ /_cons[0-9]+$/) c++} END{print c+0}')
        split=(--split-consensus --reads-in-cons "$nc" --reads-in-single "$((n - nc))")
    fi
    minimap2 -ax map-ont --secondary=no -t "$T" "$REF" "$r" 2>/dev/null \
        | python3 experiments/haplotypes/read_metrics.py --arm $arm --titration $apr --barcode $bc \
            --reads-in "$n" "${split[@]}" --summary $SUMMARY --hist $HIST \
        || { echo "FAILED: $arm $apr $bc"; exit 1; }
done; done; done
echo "done $(date '+%F %T') -> $SUMMARY ($(($(wc -l < $SUMMARY) - 1)) rows)"
