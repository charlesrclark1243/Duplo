#!/bin/bash
#SBATCH --job-name=serum_quality_filter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8gb
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# samtools mpileup drops bases below Phred 13 by default, which removes
# about 30% of the bases of raw R9 reads, while a Duplo consensus carries its cluster's mean quality.
# Does the filter make the depth and genome-fraction comparison of main-text Figure 3 and Supplementary
# Table S4 uneven? For every arm and dilution point, the reads named in its scoring provenance file
# (results/experiments/titrations/targets/<rep>/<arm>_<bc>.provenance) are aligned to MN073106.1,
# soft-clip filtered at 1.0, and piled up exactly as viral_targets.sh does, with the depth cap on
# (-d 8000, Figure 3) and off (-d 0, Table S4) and the base-quality filter at its default (Q13,
# which must reproduce the published values) and off (Q0). One core; nothing existing is touched.
# Per-replicate variant for the TELSVirus arm (blat_* provenance files only), rerun after the fix to its
# barcode file; quality_filter.sh is the full run. Called by titrations_replicate.sh, which sets TITRATION and OUT:
#   TITRATION=apr03 OUT=<dir> bash slurm/serum/quality_filter_replicate.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
TG=results/experiments/titrations/targets
OUT=${OUT:?}
REF=resources/MN073106.1.fna
LEN=$(awk '!/^>/{n+=length($0)} END{print n}' "$REF")
TSV=$OUT/quality_filter.tsv
mkdir -p "$OUT/tmp"
[ -s "$TSV" ] || echo -e "replicate\tdilution\tarm\tcap\tmin_bq\tmean_depth\tgenome_frac" > "$TSV"
for rep in "${TITRATION:?}"; do
    for prov in $(ls $TG/$rep/*.provenance | sort); do
        [[ $(basename "$prov") == blat_* ]] || continue
        b=$(basename "$prov" .provenance); arm=${b%_bc*}; bc=bc${b##*_bc}
        grep -qP "^$rep\t$bc\t$arm\t" "$TSV" && continue
        reads=$(grep -P '^reads\t' "$prov" | cut -f2)
        cut=$(grep -P '^sftclp_cutoff\t' "$prov" | cut -f2)
        [ -s "$reads" ] || { log "MISSING reads for $rep $bc $arm: $reads"; continue; }
        log "$rep $bc $arm"
        w=$OUT/tmp/${rep}_${b}
        minimap2 --secondary=no --q-occ-frac 0 -f 0 -t 1 -a "$REF" "$reads" 2>/dev/null \
            | samtools view -h -F 2048 -Sb - | samtools sort -o "$w.bam" - 2>/dev/null
        samtools index "$w.bam"
        python3 experiments/titrations/sftclipper.py --cutoff "$cut" --bam "$w.bam" --outfile "$w.sft.bam" > /dev/null
        samtools index "$w.sft.bam"
        for cap in 8000 0; do for q in 13 0; do
            samtools mpileup -d "$cap" -Q "$q" "$w.sft.bam" 2>/dev/null \
                | awk -v r=$rep -v d=$bc -v a=$arm -v c=$cap -v q=$q -v L=$LEN \
                    '{s+=$4; if ($4>0) n++} END{printf "%s\t%s\t%s\t%s\t%s\t%.4f\t%.4f\n", r, d, a, c, q, s/L, 100*n/L}' >> "$TSV"
        done; done
        rm -f "${w:?}.bam" "${w:?}.bam.bai" "${w:?}.sft.bam" "${w:?}.sft.bam.bai" "${w:?}.sft_REMOVED.bam"
    done
done
log "done -> $TSV ($(($(wc -l < "$TSV") - 1)) rows; expect $((26 * 6 * 4)))"
