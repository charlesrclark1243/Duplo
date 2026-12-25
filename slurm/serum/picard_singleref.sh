#!/bin/bash
#SBATCH --job-name=serum_picard_singleref
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Multi-mapping check: Picard MarkDuplicates on the serum reads aligned to MN073106.1 ALONE, instead
# of the PRRSV reference set used in the main comparison (Supplementary Note S9). If PCR copies were being split across
# near-identical panel accessions, Picard removes more reads here than on the panel.
# Input: the same trimmed reads Picard got (results/titrations/<apr>/<bc>_trimmed.fastq.gz).
# Same minimap2 call as slurm/serum/read_metrics.sh (map-ont, --secondary=no), so the counts compare with
# results/read_metrics_split/read_metrics.tsv (reads_aligned of pre_dedup / duplo / picard).
# Output: results/picard_singleref/summary.tsv: primary reads on MN073106.1 before and after.
#   sbatch slurm/serum/picard_singleref.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
OUT=results/picard_singleref; mkdir -p $OUT
T=${SLURM_CPUS_PER_TASK:-8}
printf 'titration\tbarcode\tprimary_mapped_before\tprimary_mapped_after\tpct_removed\n' > $OUT/summary.tsv
for apr in apr03 apr07 apr15; do for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
    fq=results/titrations/$apr/${bc}_trimmed.fastq.gz; [ -s $fq ] || continue
    w=$OUT/${apr}_${bc}
    minimap2 -ax map-ont --secondary=no -R "@RG\tID:$bc\tSM:$bc\tPL:ONT" -t $T resources/MN073106.1.fna $fq 2>/dev/null \
        | samtools sort -@ $T -o $w.sorted.bam - && samtools index $w.sorted.bam || { echo "FAILED align $apr $bc"; continue; }
    picard MarkDuplicates I=$w.sorted.bam O=$w.marked.bam M=$w.metrics.txt >/dev/null 2>&1 || { echo "FAILED picard $apr $bc"; continue; }
    b=$(samtools view -c -F 0x904 $w.sorted.bam); a=$(samtools view -c -F 0xD04 $w.marked.bam)
    printf '%s\t%s\t%s\t%s\t%s\n' $apr $bc $b $a $(awk -v b=$b -v a=$a 'BEGIN{printf "%.2f", b?100*(1-a/b):0}') >> $OUT/summary.tsv
    echo "$apr $bc before=$b after=$a"
    rm -f "${w:?}.sorted.bam" "${w:?}.sorted.bam.bai" "${w:?}.marked.bam"
done; done
echo "done $(date '+%F %T')"
