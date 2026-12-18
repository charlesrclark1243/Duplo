#!/bin/bash
#SBATCH --job-name=strain_consensus_acc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Supplementary Note S9, sequencing accuracy of the serum reads: for each replicate, the trimmed reads of its
# most concentrated dilution (bc01) are aligned to MN073106.1 (minimap2 -ax map-ont, primary alignments);
# a consensus of its strain is built with samtools consensus (defaults) from 200,000 of them, and 20,000
# others are scored against it (experiments/titrations/strain_consensus_accuracy.py, seed 2026): identity
# over the whole read (Equation 2) and sequencing accuracy over the aligned part (minimap2 realignment).
# Written 2026-12-18; the numbers were first computed by hand.
# Output: ${OUT:-results/review_checks/strain_consensus}/{summary.tsv,<rep>.consensus.fa}
#   sbatch slurm/serum/strain_consensus_accuracy.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
O=${OUT:-results/review_checks/strain_consensus}
REF=resources/MN073106.1.fna
T=${SLURM_CPUS_PER_TASK:-8}
W=${TMPDIR:-/tmp}/strain_cons_$$; mkdir -p "$O" "$W"
specs=()
for rep in apr03 apr07 apr15; do
    minimap2 -ax map-ont -t "$T" "$REF" "results/titrations/$rep/bc01_trimmed.fastq.gz" 2>/dev/null \
        | samtools view -b -F 0x904 - | samtools sort -@ "$T" -o "$W/$rep.bam" - && samtools index "$W/$rep.bam" \
        || die "alignment failed for $rep"
    python experiments/titrations/strain_consensus_accuracy.py pick "$W/$rep.bam" 200000 20000 2026 "$W/$rep" \
        || die "pick failed for $rep"
    samtools view -b -N "$W/$rep.cons.txt" -o "$W/$rep.cons.bam" "$W/$rep.bam" \
        && samtools consensus -f fasta -o "$O/$rep.consensus.fa" "$W/$rep.cons.bam" || die "consensus failed for $rep"
    samtools view -b -N "$W/$rep.reads.txt" "$W/$rep.bam" | samtools fastq - 2>/dev/null > "$W/$rep.reads.fq" \
        && minimap2 -ax map-ont -t "$T" "$O/$rep.consensus.fa" "$W/$rep.reads.fq" 2>/dev/null \
        | samtools view -b -F 0x904 -o "$W/$rep.realn.bam" - || die "realignment failed for $rep"
    specs+=("$rep=$O/$rep.consensus.fa:$W/$rep.bam:$W/$rep.reads.txt:$W/$rep.realn.bam")
done
python experiments/titrations/strain_consensus_accuracy.py score "$REF" "$O/summary.tsv" "${specs[@]}" \
    || die "scoring failed"
rm -rf "$W"
cat "$O/summary.tsv"
