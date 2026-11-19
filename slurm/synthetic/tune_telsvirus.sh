#!/bin/bash
#SBATCH --job-name=tune_telsvirus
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
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Per-accuracy tuning of TELSVirus (TLS-BLAT) on development data (experiments/synthetic/TUNING_PLAN.md): one
# array task per (accuracy, similarity_threshold), 3 x 4 = 12 tasks. The TELSVirus main-branch pipeline runs
# with the config of the paper's full-dataset runs (held-out dataset 1's blat_config.yaml) with reads,
# crop_len = 0 and similarity_threshold the only changes; evaluated on the viral reads with tune_score.py.
# Output: results/tuning/s<seed>/telsvirus/<acc>_s<sim>.{tsv,clusters.json,log}
#   sbatch --array=0-11 slurm/synthetic/tune_telsvirus.sh 4242
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: sbatch --array=0-11 slurm/synthetic/tune_telsvirus.sh <seed>}"
ACCS=(acc090 acc095 acc099); SIMS=(0.80 0.85 0.90 0.95)
i=${SLURM_ARRAY_TASK_ID:?array task id}
acc=${ACCS[$(( i / 4 ))]}; sim=${SIMS[$(( i % 4 ))]}
T=${SLURM_CPUS_PER_TASK:-32}
LIB=${DEV_LIB:-$DATA_DIR/Synth_dev_s$SEED};  # DEV_LIB overrides, e.g. the seed-42 library $DATA_DIR/Synth_rampsim_v2
OUT=$DUPLO_REPO/results/tuning/s$SEED/telsvirus; mkdir -p "$OUT"
tag=${acc}_s${sim}
[ -s "$OUT/$tag.tsv" ] && { log "$tag done already"; exit 0; }
[ "$(git -C "$TELSVIRUS_REPO" branch --show-current)" = "main" ] || die "$TELSVIRUS_REPO is not on main"
git -C "$TELSVIRUS_REPO" apply -R --check "$SYN/telsvirus_crop0.patch" 2>/dev/null \
    || die "apply $SYN/telsvirus_crop0.patch to $TELSVIRUS_REPO first (without it crop 0 writes empty reads)"
SRC_CFG=$(res 2026)/full_1m/moderate/blat_config.yaml; [ -s "$SRC_CFG" ] || die "no $SRC_CFG"
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/tune_tls_${SEED}_$tag; mkdir -p "$W/reads/$acc"
ln -sf "$LIB/$acc/dedup.fq.gz" "$W/reads/$acc/dedup.fq.gz"
CFG=$W/config.yaml
sed -e 's|^crop_len:.*|crop_len: 0|' -e "s|^reads:.*|reads: \"$W/reads\"|" -e "s|^output:.*|output: \"$W/out/\"|" \
    -e 's|^run_id:.*|run_id: "tune"|' -e "s|^similarity_threshold:.*|similarity_threshold: $sim|" "$SRC_CFG" > "$CFG"
cp "$CFG" "$OUT/$tag.config.yaml"
activate "$BENCH_ENV"
log "$tag on $(hostname); TELSVirus $(git -C "$TELSVIRUS_REPO" rev-parse --short HEAD); plan md5 $(md5sum < "$SYN/TUNING_PLAN.md" | cut -c1-12)"
t0=$(date +%s)
( cd "$TELSVIRUS_REPO" && snakemake --profile workflow/profiles/hpc --cores "$T" --configfile "$CFG" --nolock \
    "$W/out/tune/${acc}_clusters.json" ) > "$OUT/$tag.log" 2>&1 || die "TELSVirus failed (see $OUT/$tag.log)"
log "TELSVirus $(( $(date +%s) - t0 )) s"
grep -q 'Base crop length is 0 ' "$W/out/tune/${acc}_trimmed.log" || die "trimmed.log does not report crop 0"
cp "$W/out/tune/${acc}_clusters.json" "$OUT/$tag.clusters.json"
python3 "$SYN/tune_score.py" --truth "$LIB/$acc/truth.tsv" --kind telsvirus --clusters "$OUT/$tag.clusters.json" \
    --dataset "s$SEED" --accuracy "$acc" --tool TELSVirus --params "similarity=$sim" --out "$OUT/$tag.tsv" \
    || die "scoring failed"
rm -rf "${W:?}"
