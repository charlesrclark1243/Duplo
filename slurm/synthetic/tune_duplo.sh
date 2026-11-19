#!/bin/bash
#SBATCH --job-name=tune_duplo
#SBATCH --account=boucher
#SBATCH --qos=boucher-b
#SBATCH --partition=hpg-default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=160gb
#SBATCH --tmp=100G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Per-accuracy tuning of Duplo on development data (experiments/synthetic/TUNING_PLAN.md): one array task per
# (accuracy, delta, phi_end) of the plan's joint grid, 3 x 5 x 5 = 75 tasks. Duplo runs as in
# crop0_full1m.sh (moderate length_tol and Jaccard, crop_len = 0), on one accuracy tier at a time, and the
# run is evaluated on the viral reads with tune_score.py.
# Output: results/tuning/s<seed>/duplo/<acc>_d<delta>_e<phi>.{tsv,clusters.json,log}
#   sbatch --array=0-74 slurm/synthetic/tune_duplo.sh 4242
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: sbatch --array=0-74 slurm/synthetic/tune_duplo.sh <seed>}"
ACCS=(acc090 acc095 acc099); DELTAS=(0.15 0.175 0.20 0.25 0.30); PHIS=(0.65 0.70 0.75 0.80 0.85)
i=${SLURM_ARRAY_TASK_ID:?array task id}
acc=${ACCS[$(( i / 25 ))]}; delta=${DELTAS[$(( (i % 25) / 5 ))]}; phi=${PHIS[$(( i % 5 ))]}
T=${SLURM_CPUS_PER_TASK:-32}
LIB=${DEV_LIB:-$DATA_DIR/Synth_dev_s$SEED};  # DEV_LIB overrides, e.g. the seed-42 library $DATA_DIR/Synth_rampsim_v2
OUT=$DUPLO_REPO/results/tuning/s$SEED/duplo; mkdir -p "$OUT"
tag=${acc}_d${delta}_e${phi}
[ -s "$OUT/$tag.tsv" ] && { log "$tag done already"; exit 0; }
[ -s "$LIB/$acc/dedup.fq.gz" ] && [ -s "$LIB/$acc/truth.tsv" ] || die "missing $LIB/$acc"
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/tune_duplo_${SEED}_$tag; mkdir -p "$W/reads/$acc"
ln -sf "$LIB/$acc/dedup.fq.gz" "$W/reads/$acc/dedup.fq.gz"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
log "$tag on $(hostname); Duplo $(git rev-parse --short HEAD) ($(git branch --show-current)); plan md5 $(md5sum < "$SYN/TUNING_PLAN.md" | cut -c1-12)"
t0=$(date +%s)
snakemake --profile workflow/profiles/hpc --cores "$T" --config \
    reads="$W/reads" output="$W/duplo/" run_id="tune" \
    barcodes="$DUPLO_REPO/resources/test/RapidBarcode.fasta" crop_len=0 \
    length_tol=0.05 seq_jaccard_threshold=0.10 seq_edit_frac="$delta" endpoint_ani_threshold="$phi" \
    --nolock "$W/duplo/tune/${acc}_clusters.json" > "$OUT/$tag.log" 2>&1 || die "Duplo failed (see $OUT/$tag.log)"
log "Duplo $(( $(date +%s) - t0 )) s"
cp "$W/duplo/tune/${acc}_clusters.json" "$OUT/$tag.clusters.json"
python3 "$SYN/tune_score.py" --truth "$LIB/$acc/truth.tsv" --kind duplo --clusters "$OUT/$tag.clusters.json" \
    --dataset "s$SEED" --accuracy "$acc" --tool Duplo --params "delta=$delta;phi_end=$phi" --out "$OUT/$tag.tsv" \
    || die "scoring failed"
rm -rf "${W:?}"
