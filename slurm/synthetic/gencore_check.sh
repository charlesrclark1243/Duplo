#!/bin/bash
#SBATCH --job-name=gencore_check
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8gb
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Supplementary Note S3, why Gencore is excluded: Gencore (conda env "gencore", 0.17.2) groups reads by the
# positions of both mates and writes reads without a mapped mate unchanged. Run at its defaults on the
# primary alignments of enrich-viral-1-0.95 (s2026 acc095, markdup_hostref alignment) to two viral
# accessions, JX857409.1 (14,754 reads) and KU587855.1 (6,625 reads), one accession at a time, with the
# accession's sequence as the reference. Reports reads in and out and Gencore's own warnings.
# Written 2026-12-18; the test was first run by hand.
# Output: ${OUT:-results/review_checks/gencore_check}/{gencore_check.tsv,<acc>.log}
#   sbatch slurm/synthetic/gencore_check.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
O=${OUT:-results/review_checks/gencore_check}
BAM=results/heldout/s2026/markdup_hostref/acc095.sorted.bam
REF=$DATA_DIR/Synth_heldout_s2026/refs_combined.fa
W=${TMPDIR:-/tmp}/gencore_$$; mkdir -p "$O" "$W"
activate "$BENCH_ENV"
for a in JX857409.1 KU587855.1; do
    samtools view -b -F 0x904 -o "$W/$a.bam" "$BAM" "$a" && samtools index "$W/$a.bam" \
        && samtools faidx "$REF" "$a" > "$W/$a.fa" || die "could not extract $a"
done
activate gencore
GV=$(gencore --version 2>&1 | head -1)
printf 'accession\treads_in\treads_out\tgencore_version\n' > "$O/gencore_check.tsv"
for a in JX857409.1 KU587855.1; do
    gencore -i "$W/$a.bam" -o "$W/$a.gencore.bam" -r "$W/$a.fa" -j "$W/$a.json" -h "$W/$a.html" > "$O/$a.log" 2>&1 \
        || log "gencore exited $? on $a"
    activate "$BENCH_ENV"
    printf '%s\t%s\t%s\t%s\n' "$a" "$(samtools view -c "$W/$a.bam")" "$(samtools view -c "$W/$a.gencore.bam" 2>/dev/null)" \
        "$GV" >> "$O/gencore_check.tsv"
    activate gencore
done
rm -rf "$W"
column -t "$O/gencore_check.tsv"
grep -ih 'single\|warn\|pair' "$O"/*.log | sort -u | head
