#!/usr/bin/env bash
# =============================================================================
# Full 1M-read deduplication benchmark: Duplo against eleven other deduplicators.
#
#   coordinate-based : Picard MarkDuplicates, samtools markdup, FastDup
#   alignment-based  : TLS-BLAT (the TELSVirus main-branch pipeline)
#   reference-free   : pbmarkdup
#   exact / substitution : FASTX Collapser, CD-HIT-DUP, seqkit rmdup, BBTools Clumpify,
#                          TrieDedup, fastq-dupaway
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
# Tools run one at a time; each runs its three accuracies in parallel (except TrieDedup, whose
# memory use forces one accuracy at a time). --profile sets the core budget.
#
#   bash experiments/synthetic/run_full_1m.sh --profile hpc
#   DATASET=/path/to/Synth_rampsim_v2 bash experiments/synthetic/run_full_1m.sh
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
WORKSPACE="$(dirname "$REPO")"

# ---- inputs ----------------------------------------------------------------
DATASET="${DATASET:-$WORKSPACE/data/Synth_rampsim_v2}"   # acc0{90,95,99}/dedup.fq.gz + truth.tsv
CONDA_ENV="${CONDA_ENV:-duplo-bench}"
# --profile local|hpc (default local) fixes every resource setting, so a run is reproducible
# from the profile name alone:
#   Duplo, TLS-BLAT   the pipeline's own workflow/profiles/<profile> snakemake profile
#   Steps 1 and 4     one tool at a time; that tool's per-accuracy jobs run in parallel, each
#                     TOOL_THREADS wide, at most CORE_BUDGET/TOOL_THREADS at once
PROFILE="${PROFILE:-local}"
# --setting loose|moderate|strict (default moderate) fixes every tool parameter; see the table
# below. Each setting writes under its own $OUTDIR/<setting>/.
SETTING="${SETTING:-moderate}"
OUTDIR_ROOT="${OUTDIR:-$REPO/results/full_1m}"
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

# ---- tool parameters: --setting ------------------------------------------------
# Every tool with a meaningful threshold is run at three settings -- loose, moderate, strict --
# and results are reported as the moderate value with the loose..strict range. The SAME values
# apply at every accuracy, so the three accuracy rows are comparable. None of these was chosen
# by optimising against this dataset: moderate is each tool's default (or a conventional value),
# and loose/strict are even steps either side of it.
#
#                   length_tol  jaccard  seq_edit_frac  endpoint_ani | TLS-BLAT  clumpify  cd-hit-dup
#   loose              0.07      0.05        0.35           0.65     |   0.85       4          2
#   moderate           0.05      0.10        0.30           0.70     |   0.90       2          0
#   strict             0.03      0.15        0.25           0.75     |   0.95       0          0
#
# Duplo: length_tol is the fractional read-length bin width; seq_jaccard_threshold the minimum
# dashing2 Jaccard for a candidate pair; seq_edit_frac the maximum edlib edit distance for an
# edge, as a fraction of the longer read (LARGER is looser); endpoint_ani_threshold the minimum
# identity of the 60bp end-anchor records. All four are passed EXPLICITLY rather than inherited
# from config/config.yaml, so a run is reproducible from this script alone. Inheriting them
# silently is how a run once used endpoint_ani_threshold=0.50, which collapses pair F1 to 0.076.
# TLS-BLAT: similarity_threshold (moderate = TELSVirus's default). Clumpify: subs (moderate = its
# default). cd-hit-dup: -e max mismatches (moderate = its default, 0, which is also the floor --
# so strict equals moderate).
#
# Every other tool has no relevant parameter and gives the same result at every setting, so it
# runs under moderate only; loose and strict skip it automatically.
SETTING_TOOLS=(duplo telsvirus clumpify cdhitdup)

# ---- third-party baselines (Step 4) ----------------------------------------
# Seven further deduplicators. pbmarkdup is alignment-based but reference-free; the rest are
# substitution- or exact-match based. They ship in
# experiments/synthetic/environment.yaml alongside the rest of the benchmark stack.
# RUN_BASELINES=0 skips the whole step.
RUN_BASELINES="${RUN_BASELINES:-1}"
CLUMPIFY_MEM="${CLUMPIFY_MEM:-16g}"
TRIEDEDUP_DIR="${TRIEDEDUP_DIR:-$WORKSPACE/TrieDedup}"
TRIEDEDUP_URL="${TRIEDEDUP_URL:-https://github.com/lolrenceH/TrieDedup.git}"

# Selective re-runs. --step1-only, --duplo-telsvirus-only and --baselines-only each restrict the run
# to their own step(s) and are STACKABLE; e.g. giving --step1-only and --baselines-only runs
# Steps 1 and 4 and skips 2 and 3. Whatever is skipped is read back out of SCORES.tsv rather than
# recomputed, so it cannot be disturbed. Only the selected methods' rows are rewritten;
# SCORES.txt is regenerated from the merged file and the FULL table (every method) is printed
# either way. A selective run therefore needs an existing SCORES.tsv to merge into.
BASELINES_ONLY="${BASELINES_ONLY:-0}"
STEP1_ONLY="${STEP1_ONLY:-0}"
DUPLO_TELSVIRUS_ONLY="${DUPLO_TELSVIRUS_ONLY:-0}"
# --exclude: skip named tools entirely, in any step. Their EXISTING rows in SCORES.tsv are
# preserved rather than dropped, so excluding a tool never destroys a result you already have --
# it just does not refresh it.
EXCLUDE="${EXCLUDE:-}"
STEP1_TOOLS=(picard samtools fastdup)
DUPLO_TELSVIRUS_TOOLS=(duplo telsvirus)
BASELINE_TOOLS=(pbmarkdup seqkit cdhitdup dupaway fastx clumpify triededup)
ALL_TOOLS=("${STEP1_TOOLS[@]}" "${DUPLO_TELSVIRUS_TOOLS[@]}" "${BASELINE_TOOLS[@]}")
ORIG_ARGS=("$@")    # replayed once per setting when --setting names several
while [[ $# -gt 0 ]]; do
    case "$1" in
        --baselines-only)       BASELINES_ONLY=1; shift ;;
        --step1-only)           STEP1_ONLY=1; shift ;;
        --duplo-telsvirus-only) DUPLO_TELSVIRUS_ONLY=1; shift ;;
        --exclude)              EXCLUDE="${EXCLUDE:+$EXCLUDE,}$2"; shift 2 ;;
        --profile)              PROFILE="$2"; shift 2 ;;
        --setting)              SETTING="$2"; shift 2 ;;
        -h|--help) sed -n '2,25p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
                   echo
                   echo "  --profile local|hpc     resource profile (default local):"
                   echo "                            local: pipelines' local profiles; 12 cores, 4-core tool jobs"
                   echo "                            hpc:   pipelines' hpc profiles;   36 cores, 12-core tool jobs"
                   echo "  --setting LIST          loose, moderate, strict, a comma list of them, or all"
                   echo "                          (default moderate; table in the script). Several run"
                   echo "                          one after another. loose/strict run only the tools that have one."
                   echo "  --step1-only            re-run only Picard / samtools / FastDup"
                   echo "  --duplo-telsvirus-only  re-run only Duplo / TLS-BLAT"
                   echo "  --baselines-only        re-run only the third-party baselines"
                   echo "                          (stackable; each updates just its own rows in SCORES.tsv)"
                   echo "  --exclude LIST          skip these tools, e.g. --exclude triededup,telsvirus"
                   echo "                          (their existing rows are preserved, not dropped)"
                   echo "                          names: ${ALL_TOOLS[*]}"
                   exit 0 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done
case "$PROFILE" in
    local) CORE_BUDGET=12; TOOL_THREADS=4 ;;
    hpc)   CORE_BUDGET=36; TOOL_THREADS=12 ;;
    *) echo "ERROR: --profile must be 'local' or 'hpc', not '$PROFILE'" >&2; exit 1 ;;
esac
MAX_PAR=$(( CORE_BUDGET / TOOL_THREADS ))
# Both repos keep their profiles at the same relative path.
SMK_PROFILE="workflow/profiles/$PROFILE"
# Several settings: run this script once per setting, one after another, with every other
# argument unchanged. A later --setting overrides an earlier one, so appending it is enough.
[ "$SETTING" = "all" ] && SETTING="moderate,loose,strict"
# Check every name before running any: a typo late in the list must not surface hours in.
for _s in ${SETTING//,/ }; do
    case "$_s" in loose|moderate|strict) ;;
        *) echo "ERROR: --setting must be loose, moderate, strict or all, not '$_s'" >&2; exit 1 ;;
    esac
done
if [[ "$SETTING" == *,* ]]; then
    _rc=0
    for _s in ${SETTING//,/ }; do
        echo "================ setting: $_s ================"
        SETTING="$_s" bash "${BASH_SOURCE[0]}" "${ORIG_ARGS[@]}" --setting "$_s" || {
            echo "setting $_s exited with an error" >&2; _rc=1; }
    done
    exit $_rc
fi
case "$SETTING" in
    loose)    LENGTH_TOL=0.07; SEQ_JACCARD=0.05; SEQ_EDIT_FRAC=0.35; ENDPOINT_ANI=0.65
              BLAT_SIMILARITY=0.85; CLUMPIFY_SUBS=4; CDHIT_E=2 ;;
    moderate) LENGTH_TOL=0.05; SEQ_JACCARD=0.10; SEQ_EDIT_FRAC=0.30; ENDPOINT_ANI=0.70
              BLAT_SIMILARITY=0.90; CLUMPIFY_SUBS=2; CDHIT_E=0 ;;
    strict)   LENGTH_TOL=0.03; SEQ_JACCARD=0.15; SEQ_EDIT_FRAC=0.25; ENDPOINT_ANI=0.75
              BLAT_SIMILARITY=0.95; CLUMPIFY_SUBS=0; CDHIT_E=0 ;;
    *) echo "ERROR: --setting must be loose, moderate or strict, not '$SETTING'" >&2; exit 1 ;;
esac
OUTDIR="$OUTDIR_ROOT/$SETTING"
RUN_ID="fullbench_$SETTING"
# Reject unknown --exclude names up front: a typo would otherwise be ignored and the tool would
# run anyway, possibly for hours.
for _t in ${EXCLUDE//,/ }; do
    case " ${ALL_TOOLS[*]} " in *" $_t "*) ;;
        *) echo "ERROR: --exclude: unknown tool '$_t'. Names: ${ALL_TOOLS[*]}" >&2; exit 1 ;;
    esac
done
if [ "$SETTING" != "moderate" ]; then
    for _t in "${ALL_TOOLS[@]}"; do
        case " ${SETTING_TOOLS[*]} " in *" $_t "*) continue ;; esac
        case ",$EXCLUDE," in *",$_t,"*) ;; *) EXCLUDE="${EXCLUDE:+$EXCLUDE,}$_t" ;; esac
    done
fi
# SELECTIVE means "some steps were explicitly chosen"; anything not chosen is skipped.
SELECTIVE=0
if [ "$BASELINES_ONLY" = "1" ] || [ "$STEP1_ONLY" = "1" ] || [ "$DUPLO_TELSVIRUS_ONLY" = "1" ]; then
    SELECTIVE=1
fi
UPDATE_GROUPS=""
if [ "$STEP1_ONLY" = "1" ]; then UPDATE_GROUPS="markdup"; fi
if [ "$DUPLO_TELSVIRUS_ONLY" = "1" ]; then UPDATE_GROUPS="${UPDATE_GROUPS:+$UPDATE_GROUPS,}duplo_telsvirus"; fi
if [ "$BASELINES_ONLY" = "1" ]; then
    RUN_BASELINES=1        # the whole point of the flag
    UPDATE_GROUPS="${UPDATE_GROUPS:+$UPDATE_GROUPS,}baselines"
fi
# step_selected 1|23|4 -- true when that step is part of this run (ignoring --exclude)
step_selected() {
    [ "$SELECTIVE" != "1" ] && return 0
    case "$1" in
        1)  [ "$STEP1_ONLY" = "1" ] ;;
        23) [ "$DUPLO_TELSVIRUS_ONLY" = "1" ] ;;
        4)  [ "$BASELINES_ONLY" = "1" ] ;;
    esac
}

# Activate $CONDA_ENV, wherever conda lives.
#
# The old form hard-coded ~/miniconda3/etc/profile.d/conda.sh, which does not exist on an HPC
# where conda comes from `module load conda` -- the source failed, `conda activate` then died
# with "Run 'conda init' before 'conda activate'", and the run continued into a confusing
# dataset error. Locate conda from the environment instead, and treat an already-active
# environment as success so a job script that activates it beforehand just works.
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    _conda_sh=""
    if [ -n "${CONDA_EXE:-}" ]; then
        _conda_sh="$(dirname "$(dirname "$CONDA_EXE")")/etc/profile.d/conda.sh"
    elif command -v conda >/dev/null 2>&1; then
        _conda_sh="$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh"
    fi
    [ -f "$_conda_sh" ] || _conda_sh="$HOME/miniconda3/etc/profile.d/conda.sh"
    # shellcheck disable=SC1090
    [ -f "$_conda_sh" ] && source "$_conda_sh"
    conda activate "$CONDA_ENV" || {
        echo "ERROR: could not activate conda env '$CONDA_ENV'." >&2
        echo "  Activate it yourself before running this script, or set CONDA_ENV=<name>." >&2
        echo "  On an HPC that usually means: module load conda && conda activate $CONDA_ENV" >&2
        exit 1; }
fi
cd "$REPO"

log() { echo "[$(date +%H:%M:%S)] $*"; }
# want_tool <name> -- false when the tool is in --exclude
want_tool() { case ",$EXCLUDE," in *",$1,"*) return 1 ;; esac; return 0; }
# per_acc <max_parallel> <fn> -- run `fn <acc>` for every accuracy, at most max_parallel at once,
# and return only when all of them have finished, so the next tool never overlaps this one.
per_acc() {
    local max="$1" fn="$2" acc
    for acc in "${ACCS[@]}"; do
        while [ "$(jobs -rp | wc -l)" -ge "$max" ]; do wait -n; done
        "$fn" "$acc" &
    done
    wait
}
# The Step 1 markers still wanted, as a comma list for markdup.sh (empty = skip Step 1).
MARKDUP_TOOLS=""
for _t in "${STEP1_TOOLS[@]}"; do
    want_tool "$_t" && MARKDUP_TOOLS="${MARKDUP_TOOLS:+$MARKDUP_TOOLS,}$_t"
done
export MARKDUP_TOOLS
RUN_DUPLO=1
{ step_selected 23 && want_tool duplo; } || RUN_DUPLO=0

# ---- prerequisites ---------------------------------------------------------
# DATASET defaults to a sibling of the repo, which is right on a workstation and usually wrong
# on a cluster, where the data often lives elsewhere on scratch. Say so rather than only
# suggesting regeneration.
[ -d "$DATASET" ] || { echo "ERROR: dataset $DATASET missing." >&2
                       echo "  Point at an existing copy:  DATASET=/path/to/Synth_rampsim_v2 $0 $*" >&2
                       echo "  Or generate it with experiments/synthetic/datagen/run_pipeline.sh" >&2
                       exit 1; }
for _acc in "${ACCS[@]}"; do
    [ -f "$DATASET/$_acc/truth.tsv" ] || { echo "ERROR: $DATASET/$_acc/truth.tsv missing." >&2
        echo "  DATASET must hold acc0{90,95,99}/{dedup.fq.gz,truth.tsv}." >&2; exit 1; }
done

# The clone supplies both the viral reference (Step 1) and the BLAT pipeline (Step 3).
if [ ! -d "$TELSVIRUS_REPO" ] && { { step_selected 1 && [ -n "$MARKDUP_TOOLS" ]; } \
                                   || { step_selected 23 && want_tool telsvirus; }; }; then
  log "cloning TELSVirus (TLS-BLAT baseline + viral panel) -> $TELSVIRUS_REPO"
  if git clone --branch main "$TELSVIRUS_URL" "$TELSVIRUS_REPO"; then
    # The viral panel is git-lfs tracked (*.fasta in .gitattributes). A plain clone leaves a
    # ~130-byte pointer, minimap2 then "aligns" against that text stub, and every coordinate
    # based tool reports ZERO duplicates -- which looks like a result rather than a broken
    # input. Fetch the real objects.
    log "  fetching git-lfs objects (the viral panel is LFS-tracked)"
    ( cd "$TELSVIRUS_REPO" && git lfs install --local >/dev/null 2>&1; git lfs pull ) \
      || log "  git lfs pull FAILED - the viral reference will be a pointer, not a FASTA"
  else
    log "  clone FAILED - BLAT will be skipped"
  fi
fi

RUN_BLAT=1
[ -d "$TELSVIRUS_REPO" ] || RUN_BLAT=0
{ step_selected 23 && want_tool telsvirus; } || RUN_BLAT=0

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
# Validate the reference is a real FASTA, not an unfetched git-lfs pointer. Checking only for
# existence is not enough: a pointer file exists, passes -f, and silently produces a BAM with no
# alignments, so Picard/samtools/FastDup all report 0 duplicates as though that were the answer.
#
# ONLY when Step 1 will actually run. The viral panel is used by nothing else -- the Step 4
# baselines read the FASTQ directly -- so a --baselines-only run must not be blocked by it.
RUN_MARKDUP=1
_NEED_REF=0
{ step_selected 1 && [ -n "$MARKDUP_TOOLS" ]; } && _NEED_REF=1
if [ "$_NEED_REF" = "0" ]; then
  RUN_MARKDUP=0        # Step 1 is not running; the reference is irrelevant
elif [ ! -f "$VIRAL_REF" ]; then
  echo "WARNING: viral reference $VIRAL_REF missing." >&2
  echo "         Picard, samtools and FastDup will be skipped." >&2
  RUN_MARKDUP=0
elif [ "$(head -c 1 "$VIRAL_REF" 2>/dev/null)" != ">" ]; then
  echo "ERROR: $VIRAL_REF is not a FASTA -- it is almost certainly an unfetched git-lfs pointer" >&2
  echo "       ($(head -c 60 "$VIRAL_REF" 2>/dev/null | tr -d '\n'))" >&2
  echo "  Fetch it:  git -C $TELSVIRUS_REPO lfs install --local && git -C $TELSVIRUS_REPO lfs pull" >&2
  echo "  Aligning against a pointer yields an empty BAM and a spurious '0 duplicates' result," >&2
  echo "  so this is fatal rather than a warning." >&2
  exit 1
fi

READS="$OUTDIR/reads"
MARKDUP_DIR="$OUTDIR/markdup"
DUPLO_DIR="$REPO/results/full_1m_duplo/$RUN_ID"
BLAT_DIR="$TELSVIRUS_REPO/results/full_1m_blat/$RUN_ID"
BASELINES_DIR="$OUTDIR/baselines"
mkdir -p "$READS" "$MARKDUP_DIR"

# ----------------------------------------------------------------------------
# Step 0: one sample dir per accuracy, as the pipeline expects.
# ----------------------------------------------------------------------------
log "Setting: $SETTING (Duplo length_tol=$LENGTH_TOL jaccard=$SEQ_JACCARD" \
    "seq_edit_frac=$SEQ_EDIT_FRAC endpoint_ani=$ENDPOINT_ANI; TLS-BLAT $BLAT_SIMILARITY;" \
    "clumpify subs=$CLUMPIFY_SUBS; cd-hit-dup -e $CDHIT_E) -> $OUTDIR"
[ -n "$EXCLUDE" ] && log "Excluded: $EXCLUDE"
log "Step 0: reads dir -> $READS"
for acc in "${ACCS[@]}"; do
  mkdir -p "$READS/$acc"
  ln -sf "$DATASET/$acc/dedup.fq.gz" "$READS/$acc/dedup.fq.gz"
done

# ----------------------------------------------------------------------------
# Step 1: Picard MarkDuplicates + samtools markdup (align to the viral ref, mark).
# ----------------------------------------------------------------------------
# md_<phase> <acc> -- one markdup.sh phase for one accuracy (run via per_acc).
md_phase() {
  THREADS="$TOOL_THREADS" bash "$HERE/markdup.sh" "$DATASET/$2/dedup.fq.gz" "$MARKDUP_DIR/$2" \
      "$VIRAL_REF" "$1" || log "  $1 $2 FAILED"
}
md_align()    { md_phase align "$1"; }
md_picard()   { md_phase picard "$1"; }
md_samtools() { md_phase samtools "$1"; }
md_fastdup()  { md_phase fastdup "$1"; }

if [ "$RUN_MARKDUP" = "1" ]; then
  log "Step 1: coordinate markers ($MARKDUP_TOOLS; $MAX_PAR x $TOOL_THREADS threads)"
  # The index is shared by every accuracy, so build it once before aligning in parallel.
  bash "$HERE/markdup.sh" - - "$VIRAL_REF" index || log "  minimap2 index FAILED"
  log "  align"
  per_acc "$MAX_PAR" md_align
  for t in "${STEP1_TOOLS[@]}"; do
    want_tool "$t" || continue
    log "  $t"
    per_acc "$MAX_PAR" "md_$t"
  done
elif ! step_selected 1; then
  log "Step 1: SKIPPED (not selected)"
elif [ -z "$MARKDUP_TOOLS" ]; then
  log "Step 1: SKIPPED (--exclude)"
else
  log "Step 1: SKIPPED (no viral reference)"
fi

# ----------------------------------------------------------------------------
# Step 2: Duplo.
# ----------------------------------------------------------------------------
if ! step_selected 23; then
  log "Step 2: SKIPPED (not selected)"
elif [ "$RUN_DUPLO" != "1" ]; then
  log "Step 2: SKIPPED (--exclude)"
else
log "Step 2: Duplo"
for acc in "${ACCS[@]}"; do
  log "  Duplo $acc (length_tol=$LENGTH_TOL jaccard=$SEQ_JACCARD seq_edit_frac=$SEQ_EDIT_FRAC endpoint_ani=$ENDPOINT_ANI)"
  snakemake --profile "$SMK_PROFILE" --config \
      reads="$READS" output="$REPO/results/full_1m_duplo/" run_id="$RUN_ID" \
      barcodes="$BARCODES" crop_len=37 \
      length_tol="$LENGTH_TOL" seq_jaccard_threshold="$SEQ_JACCARD" \
      seq_edit_frac="$SEQ_EDIT_FRAC" \
      endpoint_ani_threshold="$ENDPOINT_ANI" \
      --nolock \
      "$DUPLO_DIR/${acc}_clusters.json" \
    || log "  Duplo $acc FAILED"
done
fi

# ----------------------------------------------------------------------------
# Step 3: TLS-BLAT (all-vs-all BLAT within read-length clusters, TELSVirus main).
# ----------------------------------------------------------------------------
if [ "$RUN_BLAT" = "1" ]; then
  log "Step 3: TLS-BLAT"
  BLAT_CFG="$OUTDIR/blat_config.yaml"
  cat > "$BLAT_CFG" <<EOF
email: ""
run_id: "$RUN_ID"
output: "results/full_1m_blat/"
host_organism: "Sus Scrofa"
host_genome: ""
viral_genomes: "$VIRAL_REF"
strain_db: "$TELSVIRUS_REPO/resources/test/strain_db.tsv"
barcodes: "$BARCODES"
reads: "$READS"
crop_len: 37
sftclp_cutoff: 0.5
similarity_threshold: $BLAT_SIMILARITY
blat_fast_map: true
EOF
  # similarity_threshold comes from --setting (moderate = TELSVirus's own default, 0.90), the same
  # for every accuracy, and is written out so the run does not depend on TELSVirus's
  # config/config.yaml staying unchanged. Earlier runs used 0.82, for no recorded reason. The key
  # was spelled silimarity_threshold before TELSVirus main renamed it; the old spelling would now
  # be ignored in favour of the repo default. blat_fast_map pins the -fastMap BLAT always used.
  for acc in "${ACCS[@]}"; do
    log "  BLAT $acc"
    ( cd "$TELSVIRUS_REPO" && snakemake --profile "$SMK_PROFILE" \
        --configfile "$BLAT_CFG" --nolock \
        "results/full_1m_blat/$RUN_ID/${acc}_clusters.json" ) \
      || log "  BLAT $acc FAILED"
  done
elif ! step_selected 23; then
  log "Step 3: SKIPPED (not selected)"
elif ! want_tool telsvirus; then
  log "Step 3: SKIPPED (--exclude)"
else
  log "Step 3: SKIPPED (no TELSVirus clone)"
fi

# ----------------------------------------------------------------------------
# Step 4: seven third-party deduplicators.
#
# pbmarkdup, FASTX Collapser, CD-HIT-DUP, seqkit rmdup, BBTools Clumpify, TrieDedup,
# fastq-dupaway.
# Each emits, per accuracy, the two artifacts the scorer consumes:
#     {acc}_{tool}_dups.txt        read IDs the tool removed   -> read-level
#     {acc}_{tool}_clusters.json   the tool's partition        -> pair-level
#
# cd-hit-dup (.clstr), seqkit (-D) and TrieDedup (uniq2dup) report their grouping natively.
# FASTX and fastq-dupaway return only survivors, so baselines/adapters.py reconstructs the
# partition by exact sequence -- which is those two tools' DOCUMENTED criterion -- and VERIFIES
# it reproduces the tool's own removal set read-for-read; on a mismatch it writes no
# clusters.json and the tool is scored read-level only.
#
# FastUniq is NOT included. It is documented as a short-read tool ("FastUniq: A Fast De Novo
# Duplicates Removal Tool for Paired Short Reads", Xu et al. 2012, PLoS ONE 7(12):e52249,
# evaluated on 35-75bp Illumina reads) and its released source fixes the maximum sequence length
# at 2000 characters (FASTQ_SEQUENCE_MAX_LENGTH in source/fastq.h), so it cannot process reads
# of this length at all.
#
# ----------------------------------------------------------------------------
ADAPT="$HERE/baselines/adapters.py"
step_selected 4 || RUN_BASELINES=0
_WANT_BASELINES=0
for _t in "${BASELINE_TOOLS[@]}"; do want_tool "$_t" && _WANT_BASELINES=1; done
if [ "$RUN_BASELINES" = "1" ] && [ "$_WANT_BASELINES" = "0" ]; then
  log "Step 4: every baseline is excluded"
  RUN_BASELINES=0
fi
if [ "$RUN_BASELINES" = "1" ]; then
  log "Step 4: third-party baselines"
  # Only the binaries of tools that will actually run (TrieDedup is cloned, not on PATH).
  for pair in seqkit:seqkit cdhitdup:cd-hit-dup dupaway:fastq-dupaway fastx:fastx_collapser \
              clumpify:clumpify.sh pbmarkdup:pbmarkdup; do
    want_tool "${pair%%:*}" || continue
    b="${pair#*:}"
    command -v "$b" >/dev/null || { log "  $b not on PATH - skipping baselines"
      log "  update the env: conda env update -f $HERE/environment.yaml"; RUN_BASELINES=0; break; }
  done
fi

# Per-accuracy working copy and normalised FASTQ (set by bl_paths in each baseline function).
bl_paths() { WORK="$BASELINES_DIR/work_$1"; FQ="$WORK/${1}_norm.fastq"; }

# ~1.2% of RAmpSim reads carry IUPAC ambiguity codes (R/Y/M/W/K/S) inherited from the real
# viral genomes. fastx_collapser rejects any non-ACGTN base and aborts mid-file, so every
# baseline gets the SAME IUPAC->N normalised copy and the comparison stays like-for-like.
# This matters most for TrieDedup, whose premise is that N matches any base: it sees
# slightly more matchable reads here than it would on the raw input.
bl_normalise() {
  local acc="$1"; bl_paths "$acc"; mkdir -p "$WORK"
  if [ ! -s "$FQ" ]; then
    log "  $acc: normalising IUPAC ambiguity codes -> N"
    zcat "$DATASET/$acc/dedup.fq.gz" \
      | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$FQ.tmp" && mv "$FQ.tmp" "$FQ"
  fi
}

# pbmarkdup, PacBio's reference-free duplicate marker. It is the closest baseline to Duplo
# in approach -- its documented scheme compares reads of similar length, checks minimiser
# similarity, aligns the first and last 250bp in both directions, and clusters -- and it
# names the representative of every duplicate in the read itself
# (DUPLICATE=<rep> DS=<count>), so it yields a native partition.
#
# SCOPE: documented for HiFi reads ("pbmarkdup takes ... HiFi reads"), and explicitly not
# CLR. acc099 is HiFi-grade; acc090 and acc095 are below that accuracy, so its rows there
# are outside its stated design range and should be read as such.
#
# The output extension must be .bam/.xml/.fa.gz/.fq.gz -- a plain .fastq is rejected.
bl_pbmarkdup() {
  local acc="$1"; bl_paths "$acc"
  rm -f "$WORK/pbmarkdup_out.fq.gz"
  if pbmarkdup "$FQ" "$WORK/pbmarkdup_out.fq.gz" --clobber -j "$TOOL_THREADS" \
       > "$WORK/pbmarkdup.log" 2>&1 && [ -s "$WORK/pbmarkdup_out.fq.gz" ]; then
    python3 "$ADAPT" --tool pbmarkdup --reads "$FQ" --marked "$WORK/pbmarkdup_out.fq.gz" \
        --out-prefix "$BASELINES_DIR/${acc}_pbmarkdup" || log "    $acc pbmarkdup adapter FAILED"
  else
    log "    $acc pbmarkdup FAILED on this dataset - no rows will be scored for it"
    log "    (see $WORK/pbmarkdup.log)"
  fi
}

# Run at seqkit's own defaults, which compare both strands. An earlier version passed -P to
# restrict it to the forward strand so it matched the other exact-match tools, but on this
# data reverse-complement matching finds exactly 0 additional duplicates (measured: 4391
# either way over 50k reads) -- RAmpSim emits reads in a consistent orientation. The flag
# bought nothing and only added an unexplained deviation to the method record.
bl_seqkit() {
  local acc="$1"; bl_paths "$acc"
  seqkit rmdup -j "$TOOL_THREADS" -s -D "$WORK/seqkit_dup.txt" -o "$WORK/seqkit_out.fq" "$FQ" \
      > "$WORK/seqkit.log" 2>&1
  # seqkit omits its -D file entirely when nothing is duplicated -- a valid "0
  # duplicates" result, not a failure. Make sure it exists for the adapter.
  [ -f "$WORK/seqkit_dup.txt" ] || : > "$WORK/seqkit_dup.txt"
  python3 "$ADAPT" --tool seqkit --reads "$FQ" --native "$WORK/seqkit_dup.txt" \
      --out-prefix "$BASELINES_DIR/${acc}_seqkit" || log "    $acc seqkit adapter FAILED"
}

bl_cdhitdup() {
  local acc="$1"; bl_paths "$acc"
  cd-hit-dup -i "$FQ" -o "$WORK/cdhit_out.fq" -e "$CDHIT_E" > "$WORK/cdhit.log" 2>&1
  python3 "$ADAPT" --tool cdhitdup --reads "$FQ" --native "$WORK/cdhit_out.fq.clstr" \
      --out-prefix "$BASELINES_DIR/${acc}_cdhitdup" || log "    $acc cd-hit-dup adapter FAILED"
}

bl_dupaway() {
  local acc="$1"; bl_paths "$acc"
  fastq-dupaway -i "$FQ" -o "$WORK/dupaway_out.fq" --format fastq \
      --compare-seq tight > "$WORK/dupaway.log" 2>&1
  python3 "$ADAPT" --tool dupaway --reads "$FQ" --survivors "$WORK/dupaway_out.fq" \
      --out-prefix "$BASELINES_DIR/${acc}_dupaway" || log "    $acc dupaway adapter FAILED"
}

bl_fastx() {
  local acc="$1"; bl_paths "$acc"
  fastx_collapser -i "$FQ" -o "$WORK/fastx_out.fa" -Q33 > "$WORK/fastx.log" 2>&1
  python3 "$ADAPT" --tool fastx --reads "$FQ" --survivors "$WORK/fastx_out.fa" \
      --out-prefix "$BASELINES_DIR/${acc}_fastx" || log "    $acc fastx adapter FAILED"
}

bl_clumpify() {
  local acc="$1"; bl_paths "$acc"
  clumpify.sh -Xmx"$CLUMPIFY_MEM" in="$FQ" out="$WORK/clumpify_marked.fq" \
      markduplicates=t subs="$CLUMPIFY_SUBS" threads="$TOOL_THREADS" > "$WORK/clumpify.log" 2>&1
  python3 "$ADAPT" --tool clumpify --reads "$FQ" --marked "$WORK/clumpify_marked.fq" \
      --out-prefix "$BASELINES_DIR/${acc}_clumpify" || log "    $acc clumpify adapter FAILED"
}

# TrieDedup, on the WHOLE file, using the C++ implementation.
#
# Not per length bin: whether the trie can merge reads of unequal length is not stated in
# the paper or the tool's docs, so binning by length cannot be justified as lossless and
# would risk suppressing merges the tool would otherwise make.
#
# 'cpp' rather than 'python': the Python trie recurses once per base and dies with
# RecursionError on any read longer than Python's 1000-frame limit, which is 16% of reads
# here. Both implementations ship with the tool and support the same uniq2dup output.
#
# If it cannot process the dataset (its paper reports ~32x the memory of pairwise
# comparison), that is reported as a failure rather than worked around. That memory is also
# why it alone runs one accuracy at a time.
bl_triededup() {
  local acc="$1"; bl_paths "$acc"
  # TrieDedupWrapper SKIPS its run and exits 0 when the output already exists and is >=100
  # bytes (a resume feature), so a stale file would be silently reused.
  rm -f "$WORK/triededup_uniq2dup.txt"
  if ( cd "$TRIEDEDUP_DIR" && python3 TrieDedupWrapper.py cpp trie "$FQ" \
         uniq2dup "$WORK/triededup_uniq2dup.txt" ) > "$WORK/triededup.log" 2>&1 \
     && [ -s "$WORK/triededup_uniq2dup.txt" ]; then
    python3 "$ADAPT" --tool triededup --reads "$FQ" \
        --native "$WORK/triededup_uniq2dup.txt" \
        --out-prefix "$BASELINES_DIR/${acc}_triededup" || log "    $acc triededup adapter FAILED"
  else
    log "    $acc TrieDedup FAILED on this dataset - no rows will be scored for it"
    log "    (see $WORK/triededup.log)"
  fi
}

if [ "$RUN_BASELINES" = "1" ]; then
  mkdir -p "$BASELINES_DIR"
  log "  normalising inputs"
  per_acc "$MAX_PAR" bl_normalise
  if want_tool triededup && [ ! -d "$TRIEDEDUP_DIR" ]; then
    log "  cloning $TRIEDEDUP_URL"
    git clone --depth 1 "$TRIEDEDUP_URL" "$TRIEDEDUP_DIR" >/dev/null 2>&1 || log "    clone FAILED"
  fi
  n=0
  for t in "${BASELINE_TOOLS[@]}"; do
    n=$((n + 1))
    if ! want_tool "$t"; then log "  [$n/7] $t SKIPPED (--exclude)"; continue; fi
    case "$t" in
      cdhitdup)  log "  [$n/7] cd-hit-dup (-e $CDHIT_E)" ;;
      clumpify)  log "  [$n/7] clumpify (subs=$CLUMPIFY_SUBS)" ;;
      triededup) log "  [$n/7] TrieDedup (cpp, whole file, one accuracy at a time)" ;;
      *)         log "  [$n/7] $t" ;;
    esac
    if [ "$t" = "triededup" ]; then
      [ -d "$TRIEDEDUP_DIR" ] || { log "    no TrieDedup clone - skipped"; continue; }
      per_acc 1 bl_triededup
    else
      per_acc "$MAX_PAR" "bl_$t"
    fi
  done
else
  log "Step 4: baselines SKIPPED"
fi

# ----------------------------------------------------------------------------
# Step 5: score, write TSV, print the table.
#
# In a selective run this MERGES: only the selected groups' rows are recomputed and rewritten,
# every other method's rows are carried over from the file, and the table printed and saved to
# SCORES.txt is rendered from the merged result -- so it shows all methods, not just the ones
# that were re-run. The scorer names anything that ends up with no rows at all.
# ----------------------------------------------------------------------------
if [ "$SELECTIVE" = "1" ]; then
  [ -s "$OUTDIR/SCORES.tsv" ] || { echo "ERROR: a selective re-run needs an existing $OUTDIR/SCORES.tsv" >&2
                                   echo "  run the full benchmark once first." >&2; exit 1; }
  log "Step 5: scoring (updating: $UPDATE_GROUPS)"
  python3 "$HERE/score_full_1m.py" \
    --dataset "$DATASET" \
    --markdup-dir "$MARKDUP_DIR" \
    --duplo-dir "$DUPLO_DIR" \
    --blat-dir "$([ "$RUN_BLAT" = "1" ] && echo "$BLAT_DIR")" \
    --baselines-dir "$BASELINES_DIR" \
    --tsv "$OUTDIR/SCORES.tsv" \
    --update "$UPDATE_GROUPS" \
    --exclude "$EXCLUDE" \
    | tee "$OUTDIR/SCORES.txt"
else
  log "Step 5: scoring"
  python3 "$HERE/score_full_1m.py" \
    --dataset "$DATASET" \
    --markdup-dir "$MARKDUP_DIR" \
    --duplo-dir "$DUPLO_DIR" \
    --blat-dir "$([ "$RUN_BLAT" = "1" ] && echo "$BLAT_DIR")" \
    --baselines-dir "$([ "$RUN_BASELINES" = "1" ] && echo "$BASELINES_DIR")" \
    --exclude "$EXCLUDE" \
    --tsv "$OUTDIR/SCORES.tsv" \
    | tee "$OUTDIR/SCORES.txt"
fi

log "Done -> $OUTDIR/SCORES.tsv (machine-readable), $OUTDIR/SCORES.txt (table)"
