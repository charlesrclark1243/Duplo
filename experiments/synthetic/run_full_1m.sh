#!/usr/bin/env bash
# =============================================================================
# Full 1M-read deduplication benchmark: Duplo against ten other deduplicators.
#
#   coordinate-based : Picard MarkDuplicates, samtools markdup
#   alignment-based  : TLS-BLAT (the TELSVirus main-branch pipeline)
#   exact / substitution : FASTX Collapser, FastUniq, CD-HIT-DUP, seqkit rmdup,
#                          BBTools Clumpify, TrieDedup, fastq-dupaway
#
# Runs them all on the RAmpSim synthetic dataset (1M reads x 3 read-accuracy levels), scores
# pair-level AND read-level precision/recall/F1 for each, writes the numbers to a TSV, and
# prints the whole table to the console.
#
# Note what the last group can reach on this data: they match on exact or near-exact sequence,
# and at 722bp mean length a 90%-accuracy read carries ~72 errors, so no two copies of a
# fragment are ever identical. Exact duplicates account for 1 of 1,000,000 reads at acc090,
# 2,380 at acc095 and 83,178 at acc099 -- ceilings of 0.00%, 0.26% and 9.24% recall against
# 900,148 true duplicates. Near-zero rows there are the finding, not a broken harness.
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
# Max edit distance for the edlib re-score of dashing2 candidates, as a fraction of the longer
# read; also sets that path's edge floor to 1-F. 0.30 => pairs must be >=70% identical. This is
# the August-11 behaviour, now unconditional, and the knob has never been tuned.
SEQ_EDIT_FRAC="${SEQ_EDIT_FRAC:-0.30}"

# ---- third-party baselines (Step 4) ----------------------------------------
# Seven further deduplicators, all substitution- or exact-match based. They ship in
# experiments/synthetic/environment.yaml alongside the rest of the benchmark stack.
# RUN_BASELINES=0 skips the whole step.
RUN_BASELINES="${RUN_BASELINES:-1}"
CDHIT_E="${CDHIT_E:-0}"                 # cd-hit-dup max mismatches (its own default)
CLUMPIFY_SUBS="${CLUMPIFY_SUBS:-2}"     # clumpify max substitutions (its own default)
CLUMPIFY_MEM="${CLUMPIFY_MEM:-16g}"
TRIEDEDUP_DIR="${TRIEDEDUP_DIR:-$WORKSPACE/TrieDedup}"
TRIEDEDUP_URL="${TRIEDEDUP_URL:-https://github.com/lolrenceH/TrieDedup.git}"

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
BASELINES_DIR="$OUTDIR/baselines"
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
  log "  Duplo $acc (length_tol=${LT[$acc]} jaccard=${JAC[$acc]} seq_edit_frac=$SEQ_EDIT_FRAC endpoint_ani=$ENDPOINT_ANI)"
  snakemake --config \
      reads="$READS" output="$REPO/results/full_1m_duplo/" run_id=fullbench \
      barcodes="$BARCODES" crop_len=37 \
      length_tol="${LT[$acc]}" seq_jaccard_threshold="${JAC[$acc]}" \
      seq_edit_frac="$SEQ_EDIT_FRAC" \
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
# Step 4: seven third-party deduplicators.
#
# FASTX Collapser, FastUniq, CD-HIT-DUP, seqkit rmdup, BBTools Clumpify, TrieDedup,
# fastq-dupaway. Each emits, per accuracy, the two artifacts the scorer consumes:
#     {acc}_{tool}_dups.txt        read IDs the tool removed   -> read-level
#     {acc}_{tool}_clusters.json   the tool's partition        -> pair-level
#
# cd-hit-dup (.clstr), seqkit (-D) and TrieDedup (uniq2dup) report their grouping natively.
# The rest return only survivors, so baselines/adapters.py reconstructs the partition by exact
# sequence and VERIFIES it reproduces that tool's own removal set read-for-read; on a mismatch
# it writes no clusters.json and the tool is scored read-level only rather than credited with
# a partition it never produced.
#
# ----------------------------------------------------------------------------
ADAPT="$HERE/baselines/adapters.py"
if [ "$RUN_BASELINES" = "1" ]; then
  log "Step 4: third-party baselines"
  for b in seqkit cd-hit-dup fastq-dupaway fastx_collapser fastuniq clumpify.sh; do
    command -v "$b" >/dev/null || { log "  $b not on PATH - skipping baselines"
      log "  update the env: conda env update -f $HERE/environment.yaml"; RUN_BASELINES=0; break; }
  done
fi

if [ "$RUN_BASELINES" = "1" ]; then
  mkdir -p "$BASELINES_DIR"
  for acc in "${ACCS[@]}"; do
    WORK="$BASELINES_DIR/work_$acc"; mkdir -p "$WORK"

    # ~1.2% of RAmpSim reads carry IUPAC ambiguity codes (R/Y/M/W/K/S) inherited from the real
    # viral genomes. fastx_collapser rejects any non-ACGTN base and aborts mid-file, so every
    # baseline gets the SAME IUPAC->N normalised copy and the comparison stays like-for-like.
    # This matters most for TrieDedup, whose premise is that N matches any base: it sees
    # slightly more matchable reads here than it would on the raw input.
    FQ="$WORK/${acc}_norm.fastq"
    if [ ! -s "$FQ" ]; then
      log "  $acc: normalising IUPAC ambiguity codes -> N"
      zcat "$DATASET/$acc/dedup.fq.gz" \
        | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$FQ"
    fi

    # Run at seqkit's own defaults, which compare both strands. An earlier version passed -P to
    # restrict it to the forward strand so it matched the other exact-match tools, but on this
    # data reverse-complement matching finds exactly 0 additional duplicates (measured: 4391
    # either way over 50k reads) -- RAmpSim emits reads in a consistent orientation. The flag
    # bought nothing and only added an unexplained deviation to the method record.
    log "  $acc [1/7] seqkit rmdup"
    seqkit rmdup -s -D "$WORK/seqkit_dup.txt" -o "$WORK/seqkit_out.fq" "$FQ" 2>&1 | tail -1
    python3 "$ADAPT" --tool seqkit --reads "$FQ" --native "$WORK/seqkit_dup.txt" \
        --out-prefix "$BASELINES_DIR/${acc}_seqkit" || log "    seqkit adapter FAILED"

    log "  $acc [2/7] cd-hit-dup (-e $CDHIT_E)"
    cd-hit-dup -i "$FQ" -o "$WORK/cdhit_out.fq" -e "$CDHIT_E" > "$WORK/cdhit.log" 2>&1
    python3 "$ADAPT" --tool cdhitdup --reads "$FQ" --native "$WORK/cdhit_out.fq.clstr" \
        --out-prefix "$BASELINES_DIR/${acc}_cdhitdup" || log "    cd-hit-dup adapter FAILED"

    log "  $acc [3/7] fastq-dupaway"
    fastq-dupaway -i "$FQ" -o "$WORK/dupaway_out.fq" --format fastq \
        --compare-seq tight > "$WORK/dupaway.log" 2>&1
    python3 "$ADAPT" --tool dupaway --reads "$FQ" --survivors "$WORK/dupaway_out.fq" \
        --out-prefix "$BASELINES_DIR/${acc}_dupaway" || log "    dupaway adapter FAILED"

    log "  $acc [4/7] fastx_collapser"
    fastx_collapser -i "$FQ" -o "$WORK/fastx_out.fa" -Q33 > "$WORK/fastx.log" 2>&1
    python3 "$ADAPT" --tool fastx --reads "$FQ" --survivors "$WORK/fastx_out.fa" \
        --out-prefix "$BASELINES_DIR/${acc}_fastx" || log "    fastx adapter FAILED"

    # FastUniq needs two deviations, both recorded here so they are visible in the method log
    # rather than implied by the numbers:
    #
    #  1. It is PAIRED-END ONLY -- -i names two FASTQ files whose reads are in the same order,
    #     and a pair is a duplicate when BOTH mates match. There is no single-end mode.
    #     Supplying the reads as both mates reduces that criterion to exact single-end sequence
    #     identity, which is the faithful single-end reading of the tool.
    #  2. It requires FIXED-LENGTH reads and errors out on a variable-length file ("Error in
    #     Reading pair-end FASTQ sequence!"). Reads are therefore binned by exact length and the
    #     tool run per bin. This is LOSSLESS, not an approximation: FastUniq removes reads whose
    #     sequences are byte-identical, and byte-identical sequences necessarily have equal
    #     length, so no cross-bin duplicate can exist for it to miss.
    #
    # A bin that fails is counted and reported -- never silently passed through as "no
    # duplicates", which would understate FastUniq's removals and flatter it on precision.
    log "  $acc [5/7] fastuniq (paired-mate substitution + per-length bins -- see comment)"
    FUB="$WORK/fastuniq_bins"; rm -rf "$FUB"; mkdir -p "$FUB"
    awk -v d="$FUB" 'NR%4==1{h=$0} NR%4==2{s=$0} NR%4==3{p=$0} NR%4==0{
        f=d "/len_" length(s) ".fq"
        print h >> f; print s >> f; print p >> f; print $0 >> f; close(f)}' "$FQ"
    : > "$WORK/fastuniq_out.fq"
    fu_fail=0; fu_bins=0
    for b in "$FUB"/len_*.fq; do
      fu_bins=$((fu_bins+1))
      if [ "$(( $(wc -l < "$b") / 4 ))" -lt 2 ]; then cat "$b" >> "$WORK/fastuniq_out.fq"; continue; fi
      cp "$b" "$FUB/mate2.fq"
      printf '%s\n%s\n' "$b" "$FUB/mate2.fq" > "$FUB/list.txt"
      if fastuniq -i "$FUB/list.txt" -t q -o "$FUB/o1.fq" -p "$FUB/o2.fq" 2>>"$WORK/fastuniq.log" \
         && [ -s "$FUB/o1.fq" ]; then
        cat "$FUB/o1.fq" >> "$WORK/fastuniq_out.fq"
      else
        fu_fail=$((fu_fail+1)); cat "$b" >> "$WORK/fastuniq_out.fq"
      fi
    done
    if [ "$fu_fail" -gt 0 ]; then
      log "    WARNING: fastuniq failed on $fu_fail of $fu_bins length bins; those reads were"
      log "             passed through undeduplicated, so its recall here is a LOWER BOUND."
    fi
    python3 "$ADAPT" --tool fastuniq --reads "$FQ" --survivors "$WORK/fastuniq_out.fq" \
        --out-prefix "$BASELINES_DIR/${acc}_fastuniq" || log "    fastuniq adapter FAILED"
    rm -rf "$FUB"

    log "  $acc [6/7] clumpify (subs=$CLUMPIFY_SUBS)"
    clumpify.sh -Xmx"$CLUMPIFY_MEM" in="$FQ" out="$WORK/clumpify_marked.fq" \
        markduplicates=t subs="$CLUMPIFY_SUBS" threads="$CORES" > "$WORK/clumpify.log" 2>&1
    python3 "$ADAPT" --tool clumpify --reads "$FQ" --marked "$WORK/clumpify_marked.fq" \
        --out-prefix "$BASELINES_DIR/${acc}_clumpify" || log "    clumpify adapter FAILED"

    log "  $acc [7/7] TrieDedup"
    if [ ! -d "$TRIEDEDUP_DIR" ]; then
      log "    cloning $TRIEDEDUP_URL"
      git clone --depth 1 "$TRIEDEDUP_URL" "$TRIEDEDUP_DIR" >/dev/null 2>&1 \
        || log "    clone FAILED"
    fi
    if [ -d "$TRIEDEDUP_DIR" ]; then
      ( cd "$TRIEDEDUP_DIR" && python3 TrieDedupWrapper.py python trie "$FQ" \
          uniq2dup "$WORK/triededup_uniq2dup.txt" ) > "$WORK/triededup.log" 2>&1
      if [ -s "$WORK/triededup_uniq2dup.txt" ]; then
        python3 "$ADAPT" --tool triededup --reads "$FQ" \
            --native "$WORK/triededup_uniq2dup.txt" \
            --out-prefix "$BASELINES_DIR/${acc}_triededup" || log "    triededup adapter FAILED"
      else
        log "    TrieDedup produced no output - see $WORK/triededup.log"
      fi
    fi
  done
else
  log "Step 4: baselines SKIPPED"
fi

# ----------------------------------------------------------------------------
# Step 5: score every tool at pair- and read-level, write TSV, print the table.
# ----------------------------------------------------------------------------
log "Step 5: scoring"
python3 "$HERE/score_full_1m.py" \
  --dataset "$DATASET" \
  --markdup-dir "$MARKDUP_DIR" \
  --duplo-dir "$DUPLO_DIR" \
  --blat-dir "$([ "$RUN_BLAT" = "1" ] && echo "$BLAT_DIR")" \
  --baselines-dir "$([ "$RUN_BASELINES" = "1" ] && echo "$BASELINES_DIR")" \
  --tsv "$OUTDIR/SCORES.tsv" \
  | tee "$OUTDIR/SCORES.txt"

log "Done -> $OUTDIR/SCORES.tsv (machine-readable), $OUTDIR/SCORES.txt (table)"
