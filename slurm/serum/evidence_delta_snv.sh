#!/bin/bash
#SBATCH --job-name=serum_evidence_delta
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Edit fraction between copies of one DNA fragment (Supplementary Notes S8 and S9), against the delta
# values used (0.30 default, 0.175 serum): true duplicate pairs of the development library
# (Synth_rampsim_v2, seed 42; not held out) at each sequencing accuracy, and probable duplicate pairs
# (shared fragment ends) of the most concentrated dilution of each serum replicate, the latter also
# requiring the whole read extent to match (duplicate_pair_distance_extent.tsv).
# Output: results/review_evidence/duplicate_pair_distance{,_extent}.tsv. (Until 2026-12-18 this job
# also piled up reads at RVHaplo's variable sites; that analysis is no longer in the paper.)
#   sbatch slurm/serum/evidence_delta_snv.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
T=${SLURM_CPUS_PER_TASK:-4}
OUT=results/review_evidence
mkdir -p "$OUT/bam"
[ -s "$OUT/duplicate_pair_distance.tsv" ] && mv "$OUT/duplicate_pair_distance.tsv" "$OUT/duplicate_pair_distance.prev.tsv"
[ -s "$OUT/duplicate_pair_distance_extent.tsv" ] && mv "$OUT/duplicate_pair_distance_extent.tsv" "$OUT/duplicate_pair_distance_extent.prev.tsv"
python3 experiments/synthetic/duplicate_pair_distance.py simulated --dataset "$DATA_DIR/Synth_rampsim_v2" \
    --out "$OUT/duplicate_pair_distance.tsv"
MN=resources/MN073106.1.fna
for rep in apr03 apr07 apr15; do
    R=results/titrations/$rep/bc01_trimmed.fastq.gz; B=$OUT/bam/${rep}_bc01.MN073106.bam
    [ -s "$B.bai" ] || { minimap2 -ax map-ont --secondary=no -t "$T" "$MN" "$R" 2>/dev/null | samtools sort -@ "$T" -o "$B" - && samtools index "$B"; }
    python3 experiments/synthetic/duplicate_pair_distance.py serum --bam "$B" --reads "$R" --label "$rep bc01" \
        --out "$OUT/duplicate_pair_distance.tsv"
    python3 experiments/synthetic/duplicate_pair_distance.py serum --bam "$B" --reads "$R" \
        --label "$rep bc01 whole-extent" --pairs 5000 --match-clips \
        --out "$OUT/duplicate_pair_distance_extent.tsv"
done
log "done"
