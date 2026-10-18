#!/bin/bash
#SBATCH --job-name=serum_evidence_delta_snv
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Two parts:
# (1) delta: edit fraction between copies of one molecule, against the delta values used (0.30
#     default, 0.175 serum): true duplicate pairs of the development library (Synth_rampsim_v2, seed
#     42; not held out) at each tier, and probable duplicate pairs (shared fragment ends) of the most
#     concentrated dilution of each serum replicate, the latter also requiring the whole read extent
#     to match (duplicate_pair_distance_extent.tsv).
# (2) RVHaplo SNV sites: raw-read pileup at the sites found only after Duplo, at shared sites, at sites
#     found only after size-matched Picard, and at random positions, on MN073102.1 (the selected target)
#     at every dilution point where both arms reconstructed it.
#   sbatch slurm/serum/evidence_delta_snv.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
T=${SLURM_CPUS_PER_TASK:-4}
OUT=results/review_evidence
mkdir -p "$OUT/bam"
# ---- (1) delta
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
log "delta done"
# ---- (2) SNV sites
HF=results/haplotypes_final
REF=$HF/duplo_apr03_bc01/refs/MN073102.1.fasta
[ -s "$OUT/snv_site_pileup.tsv" ] && mv "$OUT/snv_site_pileup.tsv" "$OUT/snv_site_pileup.prev.tsv"
for rep in apr03 apr07 apr15; do for bc in bc01 bc02 bc03 bc04; do
    D=$HF/duplo_${rep}_${bc}/runs/MN073102.1/rvhaplo_snv.txt; P=$HF/picard_sub_${rep}_${bc}/runs/MN073102.1/rvhaplo_snv.txt
    [ -s "$D" ] && [ -s "$P" ] || continue
    R=results/titrations/$rep/${bc}_trimmed.fastq.gz; B=$OUT/bam/${rep}_${bc}.MN073102.bam
    log "$rep $bc"
    [ -s "$B.bai" ] || { minimap2 -ax map-ont --secondary=no -t "$T" "$REF" "$R" 2>/dev/null | samtools sort -@ "$T" -o "$B" - && samtools index "$B"; }
    python3 experiments/haplotypes/snv_site_pileup.py --bam "$B" --ref "$REF" --duplo-snv "$D" --other-snv "$P" \
        --label "$rep $bc raw" --out "$OUT/snv_site_pileup.tsv"
    # Duplo's own output at the same sites, consensus and unclustered reads separately
    DR=results/titrations/$rep/${bc}_dedup.fastq.gz; DB=$OUT/bam/${rep}_${bc}.duplo.MN073102.bam
    [ -s "$DB.bai" ] || { minimap2 -ax map-ont --secondary=no -t "$T" "$REF" "$DR" 2>/dev/null | samtools sort -@ "$T" -o "$DB" - && samtools index "$DB"; }
    python3 experiments/haplotypes/snv_site_pileup.py --bam "$DB" --ref "$REF" --duplo-snv "$D" --other-snv "$P" \
        --label "$rep $bc duplo" --split-reads --out "$OUT/snv_site_pileup.tsv"
done; done
log "done"
