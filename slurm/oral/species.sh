#!/bin/bash
#SBATCH --job-name=oral_species
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Oral results with viruses counted as NCBI species (main-text Results on real data; Methods, Virus detection and viral composition; Table 2, Supplementary
# Table S11). The TELSVirus accession-to-virus table names one species several ways (influenza A under
# 24 names), so the paper counts NCBI species instead:
#   1. experiments/common/ncbi_species_map.py maps each accession of the table to its NCBI species
#      (E-utilities; every response is cached in $MAP/cache, so a rerun with that cache is offline and
#      identical). SPECIES_DB=<accession<TAB>species table> skips this step and uses that table.
#   2. abundance_profiles.py regroups the oral alignments of rel_abundances.sh by species (no alignment
#      is rerun), and plot_detection_vs_removal.py writes the rows of Table 2.
#   3. detection_support.sh on the same table: detections under stricter criteria (Table S11).
# Run after slurm/oral/rel_abundances.sh. Needs network access for step 1 unless the cache is complete.
# Output: results/experiments/oral/species_map/ and results/experiments/oral/species/
#   (oral_detection_vs_removal_table.tsv = Table 2, detection_support/detection_support.tsv = Table S11).
#   sbatch slurm/oral/species.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
ORAL=results/experiments/oral                 # rel_abundances.sh output (alignments, per-target stats)
MAP=${MAP:-$ORAL/species_map}
OUT=${OUT:-$ORAL/species}
mkdir -p "$OUT"

if [[ -z "${SPECIES_DB:-}" ]]; then
    python3 experiments/common/ncbi_species_map.py \
        --strain-db "$TELSVIRUS_REPO/resources/test/strain_db.tsv" --out "$MAP" || die "ncbi_species_map.py failed"
    SPECIES_DB=$MAP/strain_db.species.tsv
fi
[[ -s "$SPECIES_DB" ]] || die "no species table: $SPECIES_DB"
log "species table: $SPECIES_DB"

python3 experiments/common/abundance_profiles.py \
    --results-dir "$ORAL" --strain-db "$SPECIES_DB" --out-prefix "$OUT/oral_abundance" \
    --tools pre_dedup,duplo,blat,picard,samtools,fastdup,pbmarkdup | tee "$OUT/abundance_profiles.log"
python3 experiments/common/plot_detection_vs_removal.py \
    --prefix "$OUT/oral_abundance" --out "$OUT/oral_detection_vs_removal" \
    --tools duplo,picard,samtools,fastdup,blat,pbmarkdup | tee "$OUT/plot.log"

TOOLS=pre_dedup,duplo,picard,samtools,fastdup STRAIN_DB=$SPECIES_DB OUT=$OUT/detection_support bash slurm/oral/detection_support.sh
log "done: $OUT"
