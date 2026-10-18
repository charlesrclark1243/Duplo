#!/bin/bash
#SBATCH --job-name=hap_make_tool_subsamples
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Size-matched arms of the RVHaplo comparison (paper Section 5.8): each other tool's deduplicated
# serum reads subsampled to exactly Duplo's number of reads with a primary alignment to MN073106.1
# and exactly Duplo's number of other reads at the same dilution point (seed 1). A stratum the tool
# cannot fill is kept whole and recorded as a shortfall in counts.tsv. Then the read metrics of the
# new arms. Duplo's counts come from slurm/serum/read_metrics.sh, so run that first.
# Output: results/titrations_toolsub/<tool>/<rep>/<bc>_dedup.fastq.gz, counts.tsv;
# results/read_metrics_toolsub/.
#   sbatch slurm/haplotypes/make_tool_subsamples.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
REF=resources/MN073106.1.fna
OUT=results/titrations_toolsub
T=${SLURM_CPUS_PER_TASK:-4}
mkdir -p "$OUT"
duplo_counts() {  # <rep> <bc> -> "reads_in reads_aligned" of Duplo's output
    awk -F'\t' -v a="$1" -v b="$2" 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next}
        $c["arm"]=="duplo" && $c["titration"]==a && $c["barcode"]==b {print $c["reads_in"], $c["reads_aligned"]}' \
        results/read_metrics_split/read_metrics.tsv
}
for tool in picard samtools telsvirus pbmarkdup; do
for apr in apr03 apr07 apr15; do
    case "$apr" in apr03) rep=rep1 ;; apr07) rep=rep2 ;; apr15) rep=rep3 ;; esac
    for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
        case "$tool" in
            telsvirus) in=results/titrations/tls/$rep/${bc}_dedup.fastq.gz ;;
            *)         in=results/experiments/titrations/$apr/$tool/${bc}_dedup.fastq.gz ;;
        esac
        [ -s "$in" ] || { [ "$apr$bc" = apr03bc07 ] || echo "MISSING $in"; continue; }
        read -r n_in n_al <<< "$(duplo_counts $apr $bc)"
        [ -n "${n_al:-}" ] || { echo "NO DUPLO COUNT $apr $bc"; continue; }
        o=$OUT/$tool/$apr/${bc}_dedup.fastq.gz
        mkdir -p "$(dirname "$o")"
        [ -s "$o" ] && { echo "cached $o"; continue; }
        ids=$OUT/$tool/$apr/${bc}.aligned_ids.txt
        minimap2 -ax map-ont --secondary=no -t "$T" "$REF" "$in" 2>/dev/null \
            | samtools view -F 0x904 - | cut -f1 | sort -u > "$ids.tmp" && mv "$ids.tmp" "$ids"
        python3 experiments/haplotypes/subsample_stratified.py --in "$in" --aligned-ids "$ids" \
            --n-aligned "$n_al" --n-other $(( n_in - n_al )) --seed 1 --out "$o.tmp" > "$o.count" \
            && mv "$o.tmp" "$o" || { echo "FAILED $tool $apr $bc"; rm -f "${o:?}.tmp"; }
        echo "$tool $apr $bc: $(cut -f2-5,8 "$o.count")"
    done
done; done
printf 'input\taligned_available\tother_available\taligned_drawn\tother_drawn\tseed\toutput\tnote\n' > $OUT/counts.tsv
cat $OUT/*/*/*.count >> $OUT/counts.tsv
log "subsamples: $(tail -n +2 $OUT/counts.tsv | wc -l) (expect 104); shortfalls: $(grep -c shortfall $OUT/counts.tsv)"
# Read metrics of the new arms.
OUT=results/read_metrics_toolsub ARMS="picard_sub samtools_sub telsvirus_sub pbmarkdup_sub" \
    SLURM_CPUS_PER_TASK=$T bash slurm/serum/read_metrics.sh
log done
