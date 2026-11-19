#!/bin/bash
#SBATCH --job-name=crop0_full1m_tls
#SBATCH --account=boucher
#SBATCH --qos=boucher-b
#SBATCH --partition=hpg-default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128gb
#SBATCH --tmp=100G
#SBATCH --time=4-00:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Crop ablation on the main comparison, TELSVirus arm (main-text Figure 2 with crop_len=0 for both Duplo
# and TELSVirus). crop0_full1m.sh reran Duplo alone with crop_len=0; this reruns TLS-BLAT (the TELSVirus
# main-branch pipeline, Step 3 of experiments/synthetic/run_full_1m.sh) on one held-out dataset at the
# default (moderate) setting, with the config of that run (results/heldout/s<seed>/full_1m/moderate/
# blat_config.yaml) and crop_len=0 the only change, then evaluates Duplo (crop 0, kept clusters of
# crop0_full1m.sh) and TELSVirus (crop 0) with score_full_1m.py. The published TELSVirus outputs are not
# touched. Datasets not in $DATA_DIR are extracted from $ARCHIVE_DIR to node-local disk. Kept:
#   results/heldout/s<seed>/crop0/full_1m_blat/fullbench_moderate/<acc>_{clusters.json,duplicates.txt,trimmed.log}
#   results/heldout/s<seed>/crop0/full_1m/moderate/SCORES_tls.{tsv,txt}   (Duplo and TLS-BLAT rows, crop 0)
#   sbatch slurm/synthetic/crop0_full1m_tls.sh 2026      # also 2027, 2028
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
source "$SYN/settings.sh"
SEED="${1:?usage: sbatch slurm/synthetic/crop0_full1m_tls.sh <seed>}"
T=${SLURM_CPUS_PER_TASK:-32}
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/crop0_full1m_tls_s$SEED
OUT=$(res "$SEED")/crop0
ACCS=(acc090 acc095 acc099)
RUN_ID=fullbench_moderate
DUPLO_KEPT=$OUT/full_1m_duplo/$RUN_ID
BLAT_OUT=$OUT/full_1m_blat
NOT_DT=picard,samtools,fastdup,pbmarkdup,seqkit,cdhitdup,dupaway,fastx,clumpify,triededup
for acc in "${ACCS[@]}"; do [ -s "$DUPLO_KEPT/${acc}_clusters.json" ] || die "no crop-0 Duplo clusters $DUPLO_KEPT/${acc}_clusters.json (run crop0_full1m.sh first)"; done
mkdir -p "$W" "$BLAT_OUT" "$OUT/full_1m/moderate"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
log "seed $SEED on $(hostname); TELSVirus $(git -C "$TELSVIRUS_REPO" rev-parse --short HEAD) ($(git -C "$TELSVIRUS_REPO" branch --show-current)); work $W"
[ "$(git -C "$TELSVIRUS_REPO" branch --show-current)" = "main" ] || die "$TELSVIRUS_REPO is not on main"
git -C "$TELSVIRUS_REPO" apply -R --check "$SYN/telsvirus_crop0.patch" 2>/dev/null \
    || die "apply $SYN/telsvirus_crop0.patch to $TELSVIRUS_REPO first (without it crop 0 writes empty reads)"
LIB=$(lib "$SEED")
if [ ! -s "$LIB/acc090/dedup.fq.gz" ]; then
    A=${ARCHIVE_DIR:+$ARCHIVE_DIR/data/Synth_heldout_s$SEED.tar.gz}
    [ -n "$A" ] && [ -s "$A" ] || die "no dataset at $LIB (or set ARCHIVE_DIR to extract <ARCHIVE_DIR>/data/Synth_heldout_s$SEED.tar.gz)"
    log "extracting $A"
    tar -C "$W" -I pigz -xf "$A" || tar -C "$W" -xzf "$A" || die "extract failed"
    LIB=$W/Synth_heldout_s$SEED
fi
for acc in "${ACCS[@]}"; do
    [ -s "$LIB/$acc/dedup.fq.gz" ] && [ -s "$LIB/$acc/truth.tsv" ] || die "missing $LIB/$acc"
    mkdir -p "$W/reads/$acc"; ln -sf "$LIB/$acc/dedup.fq.gz" "$W/reads/$acc/dedup.fq.gz"
done
load_setting moderate || die "no moderate setting"
SRC_CFG=$(res "$SEED")/full_1m/moderate/blat_config.yaml
[ -s "$SRC_CFG" ] || die "no $SRC_CFG"
CFG=$W/blat_config_crop0.yaml
# the original run's config, with crop_len=0, this run's reads, and an output outside the published one
sed -e 's|^crop_len:.*|crop_len: 0|' -e "s|^reads:.*|reads: \"$W/reads\"|" -e "s|^output:.*|output: \"$BLAT_OUT/\"|" \
    "$SRC_CFG" > "$CFG"
grep -q '^crop_len: 0$' "$CFG" || die "crop_len not set in $CFG"
grep -q "^similarity_threshold: $BLAT_SIMILARITY\$" "$CFG" || log "WARNING: similarity_threshold in $CFG differs from settings.tsv ($BLAT_SIMILARITY)"
cp "$CFG" "$BLAT_OUT/blat_config_crop0_$RUN_ID.yaml"
activate "$BENCH_ENV"
rc=0
for acc in "${ACCS[@]}"; do
    log "TLS-BLAT $acc (crop_len=0)"
    t0=$(date +%s)
    ( cd "$TELSVIRUS_REPO" && snakemake --profile workflow/profiles/hpc --cores "$T" --configfile "$CFG" --nolock \
        "$BLAT_OUT/$RUN_ID/${acc}_clusters.json" ) > "$BLAT_OUT/${acc}_telsvirus.log" 2>&1 \
        || { log "TLS-BLAT $acc FAILED (see $BLAT_OUT/${acc}_telsvirus.log)"; rc=1; continue; }
    echo -e "moderate\t$acc\t$(( $(date +%s) - t0 ))" >> "$BLAT_OUT/telsvirus_seconds.tsv"
    grep -q 'Base crop length is 0 ' "$BLAT_OUT/$RUN_ID/${acc}_trimmed.log" \
        || { log "TLS-BLAT $acc: trimmed.log does not report crop 0"; rc=1; }
done
log "evaluating Duplo and TLS-BLAT (crop 0)"
mkdir -p "$W/none"
python3 "$SYN/score_full_1m.py" --dataset "$LIB" --markdup-dir "$W/none" --duplo-dir "$DUPLO_KEPT" \
    --blat-dir "$BLAT_OUT/$RUN_ID" --exclude "$NOT_DT" \
    --tsv "$OUT/full_1m/moderate/SCORES_tls.tsv" > "$OUT/full_1m/moderate/SCORES_tls.txt" 2>&1 \
    || { log "evaluation FAILED"; rc=1; }
cat "$OUT/full_1m/moderate/SCORES_tls.txt"
rm -rf "${W:?}"
log "exit $rc"
exit $rc
