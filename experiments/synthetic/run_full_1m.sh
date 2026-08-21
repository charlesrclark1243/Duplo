#!/usr/bin/env bash
# =============================================================================
# Full 1M-read deduplication benchmark: Duplo vs Picard vs samtools vs TLS-BLAT.
#
# Runs all four tools on the RAmpSim synthetic dataset (1M reads x 3 read-accuracy
# levels), scores pair-level AND read-level precision/recall/F1 for each, writes the
# numbers to a TSV, and prints the whole table to the console.
#
# Runtime: hours (Duplo ~90 min/accuracy; TLS-BLAT can run overnight+ on 1M reads).
# The tools run sequentially so they never contend for memory at once.
#
#   bash experiments/synthetic/run_full_1m.sh
#   DATASET=/path/to/Synth_rampsim_v2 CORES=16 bash experiments/synthetic/run_full_1m.sh
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
WORKSPACE="$(dirname "$REPO")"

# ---- inputs ----------------------------------------------------------------
DATASET="${DATASET:-$WORKSPACE/data/Synth_rampsim_v2}"   # acc0{90,95,99}/dedup.fq.gz + truth.tsv
CONDA_ENV="${CONDA_ENV:-duplo-bench}"
CORES="${CORES:-12}"
OUTDIR="${OUTDIR:-$REPO/results/full_1m}"
ACCS=(acc090 acc095 acc099)

# TLS-BLAT is the TELSVirus main-branch pipeline; it is cloned into the workspace root.
TELSVIRUS_REPO="${TELSVIRUS_REPO:-$WORKSPACE/TELSVirus}"
TELSVIRUS_URL="${TELSVIRUS_URL:-https://github.com/jonathan-bravo/TELSVirus.git}"
export TELSVIRUS_REPO

# Picard/samtools are coordinate-based, so they need an alignment target; the benchmark uses
# the viral panel that ships with TELSVirus.
VIRAL_REF="${VIRAL_REF:-$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta}"
BARCODES="${BARCODES:-$REPO/resources/test/RapidBarcode.fasta}"

# Duplo clustering params per accuracy (DFS coordinate-descent optima). Everything else --
# the endpoint filter, k_reps, overlap, Leiden resolution -- is hard-coded in the workflow at
# the values these sweeps selected.
declare -A LT=([acc090]=0.045 [acc095]=0.04 [acc099]=0.04)
declare -A JAC=([acc090]=0.1  [acc095]=0.15 [acc099]=0.15)

source ~/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"
cd "$REPO"

log() { echo "[$(date +%H:%M:%S)] $*"; }

# ---- prerequisites ---------------------------------------------------------
[ -d "$DATASET" ] || { echo "ERROR: dataset $DATASET missing." >&2
                       echo "  Generate it with experiments/synthetic/datagen/run_pipeline.sh" >&2; exit 1; }

if [ ! -d "$TELSVIRUS_REPO" ]; then
  log "cloning TELSVirus (TLS-BLAT baseline) -> $TELSVIRUS_REPO"
  git clone --branch main "$TELSVIRUS_URL" "$TELSVIRUS_REPO" || log "  clone FAILED - BLAT will be skipped"
fi

RUN_BLAT=1
[ -d "$TELSVIRUS_REPO" ] || RUN_BLAT=0
if [ ! -f "$VIRAL_REF" ]; then
  echo "WARNING: viral reference $VIRAL_REF missing (needs git-lfs in the TELSVirus clone)." >&2
  echo "         Picard and samtools will be skipped." >&2
  RUN_MARKDUP=0
else
  RUN_MARKDUP=1
fi

READS="$OUTDIR/reads"
MARKDUP_DIR="$OUTDIR/markdup"
DUPLO_DIR="$REPO/results/full_1m_duplo/fullbench"
BLAT_DIR="$TELSVIRUS_REPO/results/full_1m_blat/fullbench"
mkdir -p "$READS" "$MARKDUP_DIR"

# ----------------------------------------------------------------------------
# Step 0: one sample dir per accuracy, as the pipeline expects.
# ----------------------------------------------------------------------------
log "Step 0: reads dir -> $READS"
for acc in "${ACCS[@]}"; do
  mkdir -p "$READS/$acc"
  ln -sf "$DATASET/$acc/dedup.fq.gz" "$READS/$acc/dedup.fq.gz"
done

# ----------------------------------------------------------------------------
# Step 1: Picard MarkDuplicates + samtools markdup (align to the viral ref, mark).
# ----------------------------------------------------------------------------
if [ "$RUN_MARKDUP" = "1" ]; then
  log "Step 1: Picard + samtools"
  for acc in "${ACCS[@]}"; do
    log "  markdup $acc"
    bash "$HERE/markdup.sh" "$DATASET/$acc/dedup.fq.gz" "$MARKDUP_DIR/$acc" "$VIRAL_REF" \
      || log "  markdup $acc FAILED"
  done
else
  log "Step 1: SKIPPED (no viral reference)"
fi

# ----------------------------------------------------------------------------
# Step 2: Duplo.
# ----------------------------------------------------------------------------
log "Step 2: Duplo"
for acc in "${ACCS[@]}"; do
  log "  Duplo $acc (length_tol=${LT[$acc]} jaccard=${JAC[$acc]})"
  snakemake --config \
      reads="$READS" output="$REPO/results/full_1m_duplo/" run_id=fullbench \
      barcodes="$BARCODES" crop_len=37 \
      length_tol="${LT[$acc]}" seq_jaccard_threshold="${JAC[$acc]}" \
      --cores "$CORES" --nolock \
      "$REPO/results/full_1m_duplo/fullbench/${acc}_clusters.json" \
    || log "  Duplo $acc FAILED"
done

# ----------------------------------------------------------------------------
# Step 3: TLS-BLAT (all-vs-all BLAT within read-length clusters, TELSVirus main).
# ----------------------------------------------------------------------------
if [ "$RUN_BLAT" = "1" ]; then
  log "Step 3: TLS-BLAT"
  BLAT_CFG="$OUTDIR/blat_config.yaml"
  cat > "$BLAT_CFG" <<EOF
email: ""
run_id: "fullbench"
output: "results/full_1m_blat/"
host_organism: "Sus Scrofa"
host_genome: ""
viral_genomes: "$VIRAL_REF"
strain_db: "$TELSVIRUS_REPO/resources/test/strain_db.tsv"
barcodes: "$BARCODES"
reads: "$READS"
crop_len: 37
sftclp_cutoff: 0.5
silimarity_threshold: 0.82
EOF
  for acc in "${ACCS[@]}"; do
    log "  BLAT $acc"
    ( cd "$TELSVIRUS_REPO" && snakemake --profile workflow/profiles/local/ \
        --configfile "$BLAT_CFG" --nolock \
        "results/full_1m_blat/fullbench/${acc}_clusters.json" ) \
      || log "  BLAT $acc FAILED"
  done
else
  log "Step 3: SKIPPED (no TELSVirus clone)"
fi

# ----------------------------------------------------------------------------
# Step 4: score all four at pair- and read-level, write TSV, print the table.
# ----------------------------------------------------------------------------
log "Step 4: scoring"
python3 "$HERE/score_full_1m.py" \
  --dataset "$DATASET" \
  --markdup-dir "$MARKDUP_DIR" \
  --duplo-dir "$DUPLO_DIR" \
  --blat-dir "$([ "$RUN_BLAT" = "1" ] && echo "$BLAT_DIR")" \
  --tsv "$OUTDIR/SCORES.tsv" \
  | tee "$OUTDIR/SCORES.txt"

log "Done -> $OUTDIR/SCORES.tsv (machine-readable), $OUTDIR/SCORES.txt (table)"
