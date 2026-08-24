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
# Deliberately a DEDICATED path, not a working checkout: the branch guard below checks out
# main, and pointing this at a repo you are editing would switch it under you.
TELSVIRUS_REPO="${TELSVIRUS_REPO:-$WORKSPACE/TELSVirus-main}"
TELSVIRUS_URL="${TELSVIRUS_URL:-https://github.com/jonathan-bravo/TELSVirus.git}"
export TELSVIRUS_REPO

# Picard/samtools are coordinate-based, so they need an alignment target; the benchmark uses
# the viral panel that ships with TELSVirus.
VIRAL_REF="${VIRAL_REF:-$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta}"
BARCODES="${BARCODES:-$REPO/resources/test/RapidBarcode.fasta}"

# Duplo clustering params per accuracy (DFS coordinate-descent optima).
declare -A LT=([acc090]=0.045 [acc095]=0.04 [acc099]=0.04)
declare -A JAC=([acc090]=0.1  [acc095]=0.15 [acc099]=0.15)

# Passed EXPLICITLY rather than inherited from config/config.yaml, so a benchmark run is
# reproducible from this script alone. Inheriting them silently is how a run once used
# endpoint_ani_threshold=0.50, which collapses pair F1 to 0.076 -- worse than Picard -- while
# read F1 rises to 0.94 and looks fine at a glance.
#
# endpoint 0.70: the operating point the edlib comparison was run at (acc090 overall pair F1
# 0.427 with edlib, 0.417 without). NOTE the endpoint sweep's own optimum was 0.75
# (pair F1 0.463) WITHOUT edlib; 0.75 with edlib is untested.
ENDPOINT_ANI="${ENDPOINT_ANI:-0.70}"
# edlib re-scoring of dashing2 candidates (the August-11 behaviour). Best measured pair F1.
USE_EDLIB="${USE_EDLIB:-true}"
SEQ_ANI="${SEQ_ANI:-0.05}"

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

# TLS-BLAT is the MAIN-branch pipeline. The clone above is skipped when the directory already
# exists, so this can resolve to a checkout sitting on some other branch -- and on a
# Duplo-lineage branch the BLAT config silently drives DUPLO's pipeline instead. The resulting
# rows look plausible precisely because they ARE Duplo output. Force the branch; skip BLAT if
# that is not possible (e.g. dirty working tree) rather than run the wrong pipeline.
if [ "$RUN_BLAT" = "1" ]; then
  git -C "$TELSVIRUS_REPO" checkout main 2>/dev/null \
    || git -C "$TELSVIRUS_REPO" checkout master 2>/dev/null \
    || { log "  cannot check out main/master in $TELSVIRUS_REPO - skipping BLAT"; RUN_BLAT=0; }
  [ "$RUN_BLAT" = "1" ] && log "  BLAT baseline on branch: $(git -C "$TELSVIRUS_REPO" branch --show-current)"
fi

# TELSVirus main's dedup chain ends at {sample}_duplicates.txt -- a flat list of read IDs to
# drop, which cannot be scored pair-wise because it does not say WHICH reads were duplicates OF
# each other. The scorer needs the per-read duplicate lists that find_duplicates.py builds
# internally and then discards. This patch dumps them as {sample}_clusters.json.
#
# It is INSTRUMENTATION ONLY: the dump happens before remove_doubles(), and write_out() is
# untouched, so BLAT's dedup decisions and its output FASTQs are bit-identical to unpatched
# main. It lives here (rather than on main) because it exists solely to make BLAT scorable.
if [ "$RUN_BLAT" = "1" ]; then
  PATCH="$HERE/blat_clusters_json.patch"
  if git -C "$TELSVIRUS_REPO" apply --reverse --check "$PATCH" 2>/dev/null; then
    log "  BLAT clusters.json patch: already applied"
  elif git -C "$TELSVIRUS_REPO" apply "$PATCH" 2>/dev/null; then
    log "  BLAT clusters.json patch: applied"
  else
    log "  BLAT clusters.json patch FAILED to apply - skipping BLAT (it would emit no scorable output)"
    RUN_BLAT=0
  fi
fi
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
  log "  Duplo $acc (length_tol=${LT[$acc]} jaccard=${JAC[$acc]} edlib=$USE_EDLIB endpoint_ani=$ENDPOINT_ANI)"
  snakemake --config \
      reads="$READS" output="$REPO/results/full_1m_duplo/" run_id=fullbench \
      barcodes="$BARCODES" crop_len=37 \
      length_tol="${LT[$acc]}" seq_jaccard_threshold="${JAC[$acc]}" \
      seq_use_edlib_ani="$USE_EDLIB" seq_ani_threshold="$SEQ_ANI" \
      endpoint_ani_threshold="$ENDPOINT_ANI" \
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
