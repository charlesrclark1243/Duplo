#!/bin/bash
#SBATCH --job-name=mixed_strands_seed
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Reads from both strands (Supplementary Table S10) on held-out datasets 2 and 3 (seeds 2027, 2028), added
# 2026-12-01 so that the strand test covers all three datasets. Dataset 1 (seed 2026) was done by
# mixed_strands.sh, mixed_strands_tels_pbmd.sh and crop0_mixed_strands.sh; this repeats their steps for one
# other seed, with the settings of their final (crop 0) versions:
#   reads       mix_strands.py: a random half of the dataset's reads reverse-complemented, seeded with the
#               dataset's own seed; truth tables unchanged
#   reference-based  markdup.sh (Picard MarkDuplicates, SAMtools markdup, FastDup) on the complete reference,
#               refs_combined.fa (viral database + host; the same file for every dataset, so dataset 1's
#               copy and its minimap2 index are used); both_ends_coord.py on the same alignments
#   pbmarkdup   as run_full_1m.sh, with its adapter
#   Duplo       moderate setting, crop_len 0 (the command of crop0_mixed_strands.sh)
#   TELSVirus   similarity 0.90, crop_len 0 (the config of crop0_mixed_strands.sh), own run ID
# Scored with score_full_1m.py (published metrics) and score_dup_class.py (duplicate classification).
# Output: results/mixed_strands/s<seed>/{reads,dataset,markdup,baselines,both_ends_dupclass.tsv}
#         results/mixed_strands/s<seed>/crop0/{duplo,SCORES.tsv,SCORES_dupclass.tsv}
#         $TELSVIRUS_REPO/results/strand_mixed_blat/mixed_strands_s<seed>_crop0/
#   sbatch slurm/synthetic/mixed_strands_seed.sh 2027
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: mixed_strands_seed.sh <seed>}"
[ "$SEED" = 2026 ] && die "dataset 1 (seed 2026) is done by mixed_strands.sh and crop0_mixed_strands.sh"
activate "$BENCH_ENV"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
T=${SLURM_CPUS_PER_TASK:-32}
DS=$(lib "$SEED")
M=$DUPLO_REPO/results/mixed_strands/s$SEED
OUT=$M/crop0
REF=$(lib 2026)/refs_combined.fa
RUN_ID=mixed_strands_s${SEED}_crop0
BLAT_OUT=results/strand_mixed_blat
[ -s "$REF" ] && [ -s "$REF.map-ont.mmi" ] || die "no $REF or its index"
git -C "$TELSVIRUS_REPO" apply -R --check "$SYN/telsvirus_crop0.patch" 2>/dev/null || die "apply telsvirus_crop0.patch first"
git -C "$TELSVIRUS_REPO" apply -R --check "$SYN/blat_clusters_json.patch" 2>/dev/null || die "apply blat_clusters_json.patch first"
check_telsvirus_barcodes
mkdir -p "$M/markdup" "$M/baselines/work" "$OUT"
log "seed $SEED on $(hostname); Duplo $(git rev-parse --short HEAD); TELSVirus $(git -C "$TELSVIRUS_REPO" rev-parse --short HEAD)"

# 1. strand-mixed reads and a dataset directory the scorers read
for acc in acc090 acc095 acc099; do
    mkdir -p "$M/reads/$acc" "$M/dataset/$acc" "$M/reads_tels/$acc"
    [ -s "$M/reads/$acc/dedup.fq.gz" ] || python3 "$SYN/mix_strands.py" --in "$DS/$acc/dedup.fq.gz" \
        --out "$M/reads/$acc/dedup.fq.gz" --seed "$SEED" || die "mix_strands $acc failed"
    ln -sf "$DS/$acc/truth.tsv" "$M/dataset/$acc/truth.tsv"
    ln -sf "$M/reads/$acc/dedup.fq.gz" "$M/dataset/$acc/dedup.fq.gz"
    ln -sf "$M/reads/$acc/dedup.fq.gz" "$M/reads_tels/$acc/dedup.fq.gz"
done

# 2. reference-based methods (complete reference) and both-ends groupings
rm -f "$M/both_ends_dupclass.tsv"
for acc in acc090 acc095 acc099; do
    if [ ! -s "$M/markdup/$acc.picard_dups.txt" ]; then
        log "align + mark $acc"
        THREADS=$T MARKDUP_TOOLS=picard,samtools,fastdup bash "$SYN/markdup.sh" \
            "$M/reads/$acc/dedup.fq.gz" "$M/markdup/$acc" "$REF" all > "$M/markdup/${acc}_markdup.log" 2>&1 \
            || die "markdup $acc failed"
        rm -f "${M:?}/markdup/${acc:?}".{picard,smdup,fastdup}.bam
    fi
    python3 "$SYN/both_ends_coord.py" --truth "$DS/$acc/truth.tsv" --bam "$M/markdup/$acc.sorted.bam" \
        --label "s$SEED $acc complete_mixed" --tsv "$M/both_ends_dupclass.tsv" || die "both ends $acc failed"
done

# 3. pbmarkdup (run_full_1m.sh bl_pbmarkdup)
for acc in acc090 acc095 acc099; do
    FQ=$M/reads/$acc/dedup.fq.gz; W=$M/baselines/work/$acc; mkdir -p "$W"
    [ -s "$M/baselines/${acc}_pbmarkdup_dups.txt" ] && continue
    log "pbmarkdup $acc"
    rm -f "${W:?}/pbmarkdup_out.fq.gz"
    pbmarkdup "$FQ" "$W/pbmarkdup_out.fq.gz" --clobber -j "$T" > "$W/pbmarkdup.log" 2>&1 && [ -s "$W/pbmarkdup_out.fq.gz" ] \
        || die "pbmarkdup $acc failed (see $W/pbmarkdup.log)"
    python3 "$SYN/baselines/adapters.py" --tool pbmarkdup --reads "$FQ" --marked "$W/pbmarkdup_out.fq.gz" \
        --out-prefix "$M/baselines/${acc}_pbmarkdup" || die "pbmarkdup adapter $acc failed"
done

# 4. Duplo, crop 0 (crop0_mixed_strands.sh)
for acc in acc090 acc095 acc099; do
    CL="$OUT/duplo/mixed/${acc}_clusters.json"
    [ -s "$CL" ] && continue
    log "Duplo crop 0 $acc"; t0=$(date +%s)
    snakemake --profile workflow/profiles/local --cores "$T" --config \
        reads="$M/reads" output="$OUT/duplo/" run_id=mixed \
        barcodes="$DUPLO_REPO/resources/test/RapidBarcode.fasta" crop_len=0 \
        length_tol=0.05 seq_jaccard_threshold=0.10 seq_edit_frac=0.30 endpoint_ani_threshold=0.70 \
        --nolock "$CL" > "$OUT/duplo_${acc}.log" 2>&1 || die "Duplo $acc failed"
    echo -e "$acc\t$(( $(date +%s) - t0 ))" >> "$OUT/duplo_seconds.tsv"
done

# 5. TELSVirus, crop 0 (crop0_mixed_strands.sh's config with this seed's reads and run ID)
CFG=$OUT/blat_config.yaml
sed -e "s|^run_id:.*|run_id: \"$RUN_ID\"|" -e "s|^reads:.*|reads: \"$M/reads_tels\"|" \
    "$DUPLO_REPO/results/mixed_strands/s2026/crop0/blat_config.yaml" > "$CFG"
grep -q '^crop_len: 0$' "$CFG" && grep -q '^similarity_threshold: 0.90$' "$CFG" || die "bad $CFG"
for acc in acc090 acc095 acc099; do
    [ -s "$TELSVIRUS_REPO/$BLAT_OUT/$RUN_ID/${acc}_clusters.json" ] && continue
    log "TELSVirus crop 0 $acc"; t0=$(date +%s)
    ( cd "$TELSVIRUS_REPO" && snakemake "$BLAT_OUT/$RUN_ID/${acc}_clusters.json" --profile workflow/profiles/local \
        --cores "$T" --configfile "$CFG" --nolock ) > "$OUT/blat_${acc}.log" 2>&1 || die "TELSVirus $acc failed"
    echo -e "$acc\t$(( $(date +%s) - t0 ))" >> "$OUT/telsvirus_seconds.tsv"
done
n37=$(grep -l 'Base crop length is 37' "$TELSVIRUS_REPO/$BLAT_OUT/$RUN_ID"/*_trimmed.log "$OUT"/duplo/mixed/*_trimmed.log 2>/dev/null | wc -l)
[ "$n37" -eq 0 ] || die "$n37 trimmed.log files report crop 37"

# 6. scoring
log "scoring"
python3 "$SYN/score_full_1m.py" --dataset "$M/dataset" --markdup-dir "$M/markdup" \
    --duplo-dir "$OUT/duplo/mixed" --blat-dir "$TELSVIRUS_REPO/$BLAT_OUT/$RUN_ID" --baselines-dir "$M/baselines" \
    --exclude fastx,cdhitdup,seqkit,clumpify,triededup,dupaway \
    --tsv "$OUT/SCORES.tsv" | tee "$OUT/SCORES.txt" || die "score_full_1m.py failed"
python3 "$SYN/score_dup_class.py" --dataset "$M/dataset" --duplo-dir "$OUT/duplo/mixed" \
    --blat-dir "$TELSVIRUS_REPO/$BLAT_OUT/$RUN_ID" --baselines-dir "$M/baselines" --bam-dir "$M/markdup" \
    --tsv "$OUT/SCORES_dupclass.tsv" || die "duplicate classification scoring failed"
log "done"
