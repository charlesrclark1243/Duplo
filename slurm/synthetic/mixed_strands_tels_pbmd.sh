#!/bin/bash
#SBATCH --job-name=synth_mixed_strands_tels_pbmd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96gb
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Reads from both strands, TELSVirus and pbmarkdup (Supplementary Note S4, Table S10): the strand-mixed
# reads of mixed_strands.sh at the moderate setting, with the commands and settings of run_full_1m.sh
# Steps 3 and 4. TELSVirus writes to its own run ID under TELSVirus/results/strand_mixed_blat/, never
# the shared full_1m_blat directories. TELSVirus concatenates every file in a sample's folder, so it
# reads from reads_tels/<acc>/, which holds the FASTQ alone (reads/<acc>/ also holds mix_strands.py's
# list of flipped read IDs). Run mixed_strands.sh first.
# Output: results/mixed_strands/s2026/SCORES_tels_pbmd_v2.tsv.
#   sbatch slurm/synthetic/mixed_strands_tels_pbmd.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
OUT=$DUPLO_REPO/results/mixed_strands/s2026
T=${SLURM_CPUS_PER_TASK:-8}
RUN_ID=mixed_strands_s2026_v2
BLAT_OUT=results/strand_mixed_blat
mkdir -p "$OUT/baselines/work"
# pbmarkdup (run_full_1m.sh bl_pbmarkdup)
for acc in acc090 acc095 acc099; do
    FQ=$OUT/reads/$acc/dedup.fq.gz; W=$OUT/baselines/work/$acc; mkdir -p "$W"
    [ -s "$OUT/baselines/${acc}_pbmarkdup_dups.txt" ] && continue
    log "pbmarkdup $acc"
    rm -f "${W:?}/pbmarkdup_out.fq.gz"
    if pbmarkdup "$FQ" "$W/pbmarkdup_out.fq.gz" --clobber -j "$T" > "$W/pbmarkdup.log" 2>&1 && [ -s "$W/pbmarkdup_out.fq.gz" ]; then
        python3 "$SYN/baselines/adapters.py" --tool pbmarkdup --reads "$FQ" --marked "$W/pbmarkdup_out.fq.gz" \
            --out-prefix "$OUT/baselines/${acc}_pbmarkdup" || log "pbmarkdup adapter FAILED $acc"
    else
        log "pbmarkdup FAILED $acc (see $W/pbmarkdup.log)"
    fi
done
# TELSVirus (run_full_1m.sh Step 3, moderate: similarity 0.90)
for acc in acc090 acc095 acc099; do
    mkdir -p "$OUT/reads_tels/$acc"; ln -sf "$OUT/reads/$acc/dedup.fq.gz" "$OUT/reads_tels/$acc/dedup.fq.gz"
done
CFG=$OUT/blat_config.yaml
cat > "$CFG" <<EOF
email: ""
run_id: "$RUN_ID"
output: "$BLAT_OUT/"
host_organism: "Sus Scrofa"
host_genome: ""
viral_genomes: "$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta"
strain_db: "$TELSVIRUS_REPO/resources/test/strain_db.tsv"
barcodes: "$DUPLO_REPO/resources/test/RapidBarcode.fasta"
reads: "$OUT/reads_tels"
crop_len: 37
sftclp_cutoff: 0.5
similarity_threshold: 0.90
blat_fast_map: true
EOF
git -C "$TELSVIRUS_REPO" apply --reverse --check "$SYN/blat_clusters_json.patch" \
    || die "TELSVirus instrumentation patch not applied"
for acc in acc090 acc095 acc099; do
    log "TELSVirus $acc"
    ( cd "$TELSVIRUS_REPO" && snakemake --profile workflow/profiles/local --cores "$T" --configfile "$CFG" --nolock \
        "$BLAT_OUT/$RUN_ID/${acc}_clusters.json" ) > "$OUT/blat_${acc}.log" 2>&1 || log "TELSVirus $acc FAILED"
done
log "scoring"
python3 "$SYN/score_full_1m.py" --dataset "$OUT/dataset" --markdup-dir "$OUT/markdup" \
    --duplo-dir "$OUT/duplo/mixed" --blat-dir "$TELSVIRUS_REPO/$BLAT_OUT/$RUN_ID" --baselines-dir "$OUT/baselines" \
    --tsv "$OUT/SCORES_tels_pbmd_v2.tsv" | tee "$OUT/SCORES_tels_pbmd_v2.txt" || die "score_full_1m.py failed"
log done
