#!/bin/bash
#SBATCH --job-name=crop0_mixed_strands
#SBATCH --partition=hpg-default
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Strand test (reads from both strands) with crop_len=0, like every other simulated analysis: reruns
# Duplo (moderate) and TELSVirus (similarity 0.90) on the strand-mixed reads of mixed_strands.sh with
# crop_len=0 the only change, and scores them with the existing reference-based (markdup/) and pbmarkdup
# (baselines/) results, which do not crop. Needs mixed_strands.sh and mixed_strands_tels_pbmd.sh first and
# telsvirus_crop0.patch applied to TELSVirus (without it crop 0 writes empty reads).
# Output: results/mixed_strands/s2026/crop0/SCORES.{tsv,txt}
#   sbatch -A <account> --qos <qos> --mail-user=<you> slurm/synthetic/crop0_mixed_strands.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
M=$DUPLO_REPO/results/mixed_strands/s2026
OUT=$M/crop0
T=${SLURM_CPUS_PER_TASK:-16}
RUN_ID=mixed_strands_s2026_crop0
BLAT_OUT=results/strand_mixed_blat
[ -d "$M/reads_tels" ] && [ -d "$M/markdup" ] && [ -d "$M/baselines" ] || die "run mixed_strands.sh and mixed_strands_tels_pbmd.sh first"
git -C "$TELSVIRUS_REPO" apply -R --check "$SYN/telsvirus_crop0.patch" 2>/dev/null || die "apply telsvirus_crop0.patch first"
git -C "$TELSVIRUS_REPO" apply -R --check "$SYN/blat_clusters_json.patch" 2>/dev/null || die "apply blat_clusters_json.patch first"
check_telsvirus_barcodes
mkdir -p "$OUT"
cd "$DUPLO_REPO"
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
CFG=$OUT/blat_config.yaml
sed -e "s|^run_id:.*|run_id: \"$RUN_ID\"|" -e "s|^crop_len:.*|crop_len: 0|" "$M/blat_config.yaml" > "$CFG"
grep -q '^crop_len: 0$' "$CFG" || die "crop_len not set in $CFG"
for acc in acc090 acc095 acc099; do
    log "TELSVirus crop 0 $acc"
    # targets before --configfile/--config so they are not read as config entries
    ( cd "$TELSVIRUS_REPO" && snakemake "$BLAT_OUT/$RUN_ID/${acc}_clusters.json" --profile workflow/profiles/local \
        --cores "$T" --configfile "$CFG" --nolock ) > "$OUT/blat_${acc}.log" 2>&1 || die "TELSVirus $acc failed"
done
n37=$(grep -l 'Base crop length is 37' "$TELSVIRUS_REPO/$BLAT_OUT/$RUN_ID"/*_trimmed.log "$OUT"/duplo/mixed/*_trimmed.log 2>/dev/null | wc -l)
[ "$n37" -eq 0 ] || die "$n37 trimmed.log files report crop 37"
log "scoring"
python3 "$SYN/score_full_1m.py" --dataset "$M/dataset" --markdup-dir "$M/markdup" \
    --duplo-dir "$OUT/duplo/mixed" --blat-dir "$TELSVIRUS_REPO/$BLAT_OUT/$RUN_ID" --baselines-dir "$M/baselines" \
    --tsv "$OUT/SCORES.tsv" | tee "$OUT/SCORES.txt"
log done
