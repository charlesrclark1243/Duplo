#!/usr/bin/env bash
# =============================================================================
# Parent-similarity GRADIENT benchmark -- single entry point.
#
# Carves subsamples out of one base parent library via a banded parent-chain walk, then
# evaluates all four deduplicators across the whole gradient at BOTH pair- and read-level:
# Duplo, Picard, samtools, TLS-BLAT. Renders the two 3x3 grids.
#
#   sample_chain.py -> per-cell configs + RUNLIST.tsv -> run_batches.py
#                   -> score_gradient.py -> plot_gradient_grids.py
#
# Prerequisites (one-time, large -- NOT run here; see datagen/):
#   * Base parent library:        datagen/run_pipeline.sh            -> $BASE
#   * Pairwise parent-ANI matrix: datagen/parent_ani.py
#                                 + datagen/build_u8_matrix.py       -> $U8
#
#   bash experiments/synthetic/run_gradient.sh
#   TAG=_variant TOOLS=Duplo bash experiments/synthetic/run_gradient.sh
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
WORKSPACE="$(dirname "$REPO")"

CONDA_ENV="${CONDA_ENV:-duplo-bench}"
BASE="${BASE:-$WORKSPACE/data/Synth_rampsim_v2}"      # base parent library
U8="${U8:-$WORKSPACE/data/founder_ani_u8.npy}"        # pairwise parent-ANI matrix
CHAIN="${CHAIN:-$WORKSPACE/data/Synth_chain}"         # sample_chain.py output dir
ANI_IDS="${ANI_IDS:-$WORKSPACE/data/founder_ani_matrix.tsv.ids}"
OUTDIR="${OUTDIR:-$REPO/results/gradient}"
export BASE U8 CHAIN ANI_IDS

# TLS-BLAT is the TELSVirus MAIN-branch pipeline, cloned into the workspace root.
# Deliberately a DEDICATED path, not a working checkout: pointing this at a repo you are editing
# runs BLAT against whatever branch happens to be checked out. That is exactly what happened --
# it resolved to the no-edlib branch, which has no {sample}_duplicates.txt rule, and all 130
# cells died with MissingRuleException. Same path run_full_1m.sh uses.
TELSVIRUS_REPO="${TELSVIRUS_REPO:-$WORKSPACE/TELSVirus-main}"
TELSVIRUS_URL="${TELSVIRUS_URL:-https://github.com/jonathan-bravo/TELSVirus.git}"
export TELSVIRUS_REPO
VIRAL_REF="${VIRAL_REF:-$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta}"
STRAIN_DB="${STRAIN_DB:-$TELSVIRUS_REPO/resources/test/strain_db.tsv}"
BARCODES="${BARCODES:-$REPO/resources/test/RapidBarcode.fasta}"
export VIRAL_REF STRAIN_DB BARCODES

# Chain-walk params (match the validated figure): 10 seeds, band 0.1, nback=3, k=100 parents.
# NOTE: the reported grids used --nback 3 (each new parent stays band-similar to the last 3
# members, keeping the chain tight). nback=1 (pure Markov) diverges far more and collapses.
SEEDS="${SEEDS:-0-9}"; BAND="${BAND:-0.1}"; NBACK="${NBACK:-3}"; K="${K:-100}"
MARKDUP_JOBS="${MARKDUP_JOBS:-4}"; SNAKE_JOBS="${SNAKE_JOBS:-2}"   # keep snakemake jobs low (shared .snakemake/)

# ---- run identity ----------------------------------------------------------
# TAG suffixes every output of this run (scores TSV + both grids) so a new configuration never
# lands on top of an earlier run's results. Existing outputs are never overwritten unless
# FORCE=1. LABEL is stamped into the figure titles so a plot always says what produced it.
TAG="${TAG:-}"
LABEL="${LABEL:-}"
FORCE="${FORCE:-0}"

# This script is configured entirely through the ENVIRONMENT, not flags. Silently ignoring a
# stray argument is how `./run_gradient.sh FORCE=1` ran with FORCE still 0 and then refused to
# overwrite -- the setting looked applied but never was. Reject anything positional and say how.
if [ "$#" -gt 0 ]; then
    case "$1" in
        -h|--help) sed -n '2,19p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
                   echo "All settings are environment variables, e.g.:"
                   echo "  FORCE=1 $0"
                   echo "  TAG=_variant TOOLS=Duplo $0"
                   exit 0 ;;
    esac
    echo "ERROR: unexpected argument '$1'." >&2
    echo "  This script takes no positional arguments -- settings are environment variables." >&2
    echo "  Did you mean:  ${1} $0" >&2
    exit 1
fi
SCORES="${SCORES:-$OUTDIR/gradient_scores${TAG}.tsv}"
PLOT_PREFIX="${PLOT_PREFIX:-gradient_grid${TAG}}"

# The only Duplo knob the endpoint filter still exposes.
#
# 0.70, matching the full-1M benchmark. This was 0.5, which was harmless only while the binary
# applied a flat 0.30 edit ceiling that pinned the effective threshold at 0.70 no matter what
# was configured. The current binary derives the edit budget from the threshold, so 0.5 now
# means 0.5 -- and on a 60bp anchor record that admits 30 edits, which makes the anchor graph
# dense enough that Leiden stops subdividing at all.
export ENDPOINT_ANI_THRESHOLD="${ENDPOINT_ANI_THRESHOLD:-0.7}"

# Cells are seed-deterministic, so a re-run with different Duplo params should reuse them
# rather than re-extract (faster, and it cannot disturb data other runs are scored against).
REUSE_CELLS="${REUSE_CELLS:-1}"

# Which tools to run. markdup and BLAT do not depend on any Duplo parameter, so when only the
# Duplo config changed, TOOLS=Duplo reuses their existing outputs (scoring reads them off disk)
# instead of recomputing them for hours.
TOOLS="${TOOLS:-markdup,Duplo,BLAT,baselines}"

# Third-party baselines (step 2b). They read only the cell's reads, never a Duplo parameter,
# so a sweep that varies only Duplo settings can drop "baselines" from TOOLS and reuse them.
CDHIT_E="${CDHIT_E:-0}"                 # cd-hit-dup max mismatches (its own default)
CLUMPIFY_SUBS="${CLUMPIFY_SUBS:-2}"     # clumpify max substitutions (its own default)
CLUMPIFY_MEM="${CLUMPIFY_MEM:-16g}"
TRIEDEDUP_DIR="${TRIEDEDUP_DIR:-$WORKSPACE/TrieDedup}"
TRIEDEDUP_URL="${TRIEDEDUP_URL:-https://github.com/lolrenceH/TrieDedup.git}"

# Snakemake tracks neither the config file nor the C++ binaries as rule inputs, so an existing
# {acc}_clusters.json looks up to date even when the parameters or the binary changed -- a
# re-run would then silently re-score stale output. Deleting the Duplo products first is what
# actually forces the new configuration to take effect. Trimmed reads are kept (crop_len is
# unchanged and re-trimming is expensive).
FRESH_DUPLO="${FRESH_DUPLO:-1}"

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
mkdir -p "$OUTDIR"

# ---- prerequisites ---------------------------------------------------------
[ -d "$BASE" ] || { echo "ERROR: base library $BASE missing." >&2
                    echo "  Build it with experiments/synthetic/datagen/run_pipeline.sh" >&2; exit 1; }
[ -f "$U8" ]   || { echo "ERROR: parent-ANI matrix $U8 missing." >&2
                    echo "  Build it with datagen/parent_ani.py + datagen/build_u8_matrix.py" >&2; exit 1; }

if [[ ",$TOOLS," == *",BLAT,"* ]] && [ ! -d "$TELSVIRUS_REPO" ]; then
  echo "Cloning TELSVirus (TLS-BLAT baseline + viral panel) -> $TELSVIRUS_REPO"
  if git clone --branch main "$TELSVIRUS_URL" "$TELSVIRUS_REPO"; then
    # The viral panel is git-lfs tracked; a plain clone leaves a pointer, and aligning against
    # that yields an empty BAM and a spurious "0 duplicates".
    ( cd "$TELSVIRUS_REPO" && git lfs install --local >/dev/null 2>&1; git lfs pull ) \
      || echo "  git lfs pull FAILED - the viral reference will be a pointer, not a FASTA" >&2
  else
    echo "  clone FAILED - BLAT rows will be skipped" >&2
  fi
fi

# TELSVirus main ends its dedup chain at {sample}_duplicates.txt and emits no clusters.json, so
# BLAT cannot be scored pair-wise without this instrumentation-only patch (it dumps the per-read
# duplicate lists find_duplicates.py already builds, before remove_doubles(); the dedup decisions
# and output FASTQs are untouched). run_full_1m.sh applies the same patch.
if [[ ",$TOOLS," == *",BLAT,"* ]] && [ -d "$TELSVIRUS_REPO" ]; then
  _patch="$HERE/blat_clusters_json.patch"
  if git -C "$TELSVIRUS_REPO" apply --reverse --check "$_patch" 2>/dev/null; then
    echo "  BLAT clusters.json patch: already applied"
  elif git -C "$TELSVIRUS_REPO" apply "$_patch" 2>/dev/null; then
    echo "  BLAT clusters.json patch: applied"
  else
    echo "  BLAT clusters.json patch FAILED to apply - BLAT rows will be unscorable" >&2
  fi
fi

# TLS-BLAT is the MAIN-branch pipeline. The clone above is skipped when the directory already
# exists, so this can resolve to a checkout on some other branch -- and on a Duplo-lineage
# branch the BLAT config silently drives DUPLO's pipeline instead, producing rows that look
# plausible because they ARE Duplo output. Force the branch before running BLAT.
if [[ ",$TOOLS," == *",BLAT,"* ]] && [ -d "$TELSVIRUS_REPO" ]; then
  git -C "$TELSVIRUS_REPO" checkout main 2>/dev/null \
    || git -C "$TELSVIRUS_REPO" checkout master 2>/dev/null \
    || echo "WARNING: cannot check out main/master in $TELSVIRUS_REPO - BLAT rows may be INVALID" >&2
  echo "  BLAT baseline on branch: $(git -C "$TELSVIRUS_REPO" branch --show-current)"
fi

# ---- refuse to clobber a previous run's outputs ----------------------------
if [ "$FORCE" != "1" ]; then
    clash=""
    for f in "$SCORES" "$OUTDIR/${PLOT_PREFIX}_pair.png" "$OUTDIR/${PLOT_PREFIX}_read.png"; do
        [ -e "$f" ] && clash="$clash  $f\n"
    done
    if [ -n "$clash" ]; then
        printf "ERROR: these outputs already exist:\n%b" "$clash" >&2
        echo "Set TAG for a new run, or FORCE to overwrite -- both are ENV VARS, not flags:" >&2
        echo "  TAG=_variant $0" >&2
        echo "  FORCE=1 $0" >&2
        exit 1
    fi
fi
echo "Run: TAG='${TAG}' endpoint_ani=${ENDPOINT_ANI_THRESHOLD} -> $(basename "$SCORES")"

# ---- 1. generate gradient subsamples (chain walk) + per-cell configs + RUNLIST ----
echo "[1/4] generating chain subsamples (seeds=$SEEDS band=$BAND nback=$NBACK k=$K) ..."
CONFIGS_ONLY=""
if [ "$REUSE_CELLS" = "1" ] && [ -f "$CHAIN/grid.tsv" ]; then
    echo "      reusing existing cells in $CHAIN (REUSE_CELLS=1); regenerating configs only"
    CONFIGS_ONLY="--configs-only"
fi
python3 "$HERE/sample_chain.py" --seeds "$SEEDS" --band "$BAND" --nback "$NBACK" --k "$K" $CONFIGS_ONLY
RUNLIST="$CHAIN/RUNLIST.tsv"
[ -f "$RUNLIST" ] || { echo "ERROR: $RUNLIST not produced" >&2; exit 1; }

# ---- 2. run the requested tools across every cell (commands come from RUNLIST) ----
# NOTE: intentionally NO --skip-done. Skipping on output-existence silently keeps stale
# clusters.json when the config or the C++ binary changed (snakemake does not track either
# as an input), which is exactly how an 8-day-old output once got scored. Always re-run;
# snakemake still no-ops cells whose tracked inputs are genuinely unchanged.
echo "[2/4] running tools across the gradient (TOOLS=$TOOLS) ..."

if [ "$FRESH_DUPLO" = "1" ] && [[ ",$TOOLS," == *",Duplo,"* ]]; then
    echo "      clearing stale Duplo outputs so the current config/binary actually take effect"
    n=0
    for d in "$REPO"/results/rampsim_synth/sweep_ch_*/; do
        [ -d "$d" ] || continue
        for acc in acc090 acc095 acc099; do
            find "$d" -maxdepth 1 -name "${acc}_*" \
                 ! -name "${acc}_trimmed.fastq.gz" ! -name "${acc}_trimmed.log" \
                 -exec rm -rf {} + 2>/dev/null
        done
        n=$((n+1))
    done
    echo "      cleared Duplo products in $n cells (trimmed reads kept)"
fi

IFS=',' read -ra TOOL_LIST <<< "$TOOLS"
for tool in "${TOOL_LIST[@]}"; do
    # baselines are not RUNLIST-driven; step 2b below runs them directly
    [ "$tool" = "baselines" ] && continue
    case "$tool" in
        markdup) jobs="$MARKDUP_JOBS" ;;
        *)       jobs="$SNAKE_JOBS" ;;
    esac
    echo "  -> $tool (jobs=$jobs)"
    python3 "$HERE/run_batches.py" --runlist "$RUNLIST" --repo "$REPO" --tools "$tool" --jobs "$jobs"
done

# ---- 2b. third-party baselines, per cell x accuracy ----
# Seven deduplicators (pbmarkdup is reference-free; the rest exact/substitution), emitting the same two artifacts the full-1M
# benchmark uses: {acc}_{tool}_dups.txt (removed read IDs) and, where the partition could be
# established, {acc}_{tool}_clusters.json. They land beside markdup's outputs in the cell dir,
# which is where score_gradient.py looks.
#
# These do not depend on any Duplo parameter, so a sweep that only varies Duplo settings can
# skip them with BASELINES=0 and reuse what is already there.
if [[ ",$TOOLS," == *",baselines,"* ]]; then
  echo "[2b/4] third-party baselines ..."
  ADAPT="$HERE/baselines/adapters.py"
  _missing=""
  for b in seqkit cd-hit-dup fastq-dupaway fastx_collapser clumpify.sh pbmarkdup; do
    command -v "$b" >/dev/null || _missing="$_missing $b"
  done
  if [ -n "$_missing" ]; then
    echo "      missing:$_missing - skipping baselines (conda env update -f $HERE/environment.yaml)" >&2
  else
    if [ ! -d "$TRIEDEDUP_DIR" ]; then
      git clone --depth 1 "$TRIEDEDUP_URL" "$TRIEDEDUP_DIR" >/dev/null 2>&1 \
        || echo "      TrieDedup clone FAILED - it will be skipped" >&2
    fi
    while IFS=$'\t' read -r lbl _rest; do
      [ "$lbl" = "label" ] && continue
      for acc in acc090 acc095 acc099; do
        RFQ="$CHAIN/$lbl/reads/$acc/reads.fq.gz"
        [ -s "$RFQ" ] || continue
        CELL="$CHAIN/$lbl"
        # Skip a cell/accuracy already done: unlike Duplo these outputs cannot go stale from a
        # config change, since no baseline reads the Duplo config.
        [ -s "$CELL/${acc}_seqkit_dups.txt" ] && [ "$FORCE" != "1" ] && continue
        W="$CELL/_bl_$acc"; mkdir -p "$W"
        FQ="$W/norm.fastq"
        [ -s "$FQ" ] || zcat "$RFQ" \
          | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$FQ"

        # pbmarkdup: reference-free, and names each duplicate's representative in the read
        # header (du:Z:), so it yields a native partition. Documented for HiFi reads, so acc090
        # and acc095 are below its stated design accuracy.
        rm -f "$W/pbmarkdup.fq.gz"
        if pbmarkdup "$FQ" "$W/pbmarkdup.fq.gz" --clobber -j 8 >>"$W/log" 2>&1 \
           && [ -s "$W/pbmarkdup.fq.gz" ]; then
          python3 "$ADAPT" --tool pbmarkdup --reads "$FQ" --marked "$W/pbmarkdup.fq.gz" \
              --out-prefix "$CELL/${acc}_pbmarkdup" >>"$W/log" 2>&1
        else
          echo "      pbmarkdup FAILED on $lbl/$acc (see $W/log)" >&2
        fi

        # seqkit omits its -D file entirely when nothing is duplicated, which is the common
        # case in a small cell. That is a valid "0 duplicates" result, not a failure, so make
        # sure the file exists before the adapter reads it.
        seqkit rmdup -s -D "$W/seqkit_dup.txt" -o /dev/null "$FQ" >>"$W/log" 2>&1
        [ -f "$W/seqkit_dup.txt" ] || : > "$W/seqkit_dup.txt"
        python3 "$ADAPT" --tool seqkit --reads "$FQ" --native "$W/seqkit_dup.txt" \
            --out-prefix "$CELL/${acc}_seqkit" >>"$W/log" 2>&1

        cd-hit-dup -i "$FQ" -o "$W/cdhit.fq" -e "$CDHIT_E" >>"$W/log" 2>&1
        python3 "$ADAPT" --tool cdhitdup --reads "$FQ" --native "$W/cdhit.fq.clstr" \
            --out-prefix "$CELL/${acc}_cdhitdup" >>"$W/log" 2>&1

        fastq-dupaway -i "$FQ" -o "$W/dupaway.fq" --format fastq --compare-seq tight >>"$W/log" 2>&1
        python3 "$ADAPT" --tool dupaway --reads "$FQ" --survivors "$W/dupaway.fq" \
            --out-prefix "$CELL/${acc}_dupaway" >>"$W/log" 2>&1

        fastx_collapser -i "$FQ" -o "$W/fastx.fa" -Q33 >>"$W/log" 2>&1
        python3 "$ADAPT" --tool fastx --reads "$FQ" --survivors "$W/fastx.fa" \
            --out-prefix "$CELL/${acc}_fastx" >>"$W/log" 2>&1

        clumpify.sh -Xmx"$CLUMPIFY_MEM" in="$FQ" out="$W/clumped.fq" \
            markduplicates=t subs="$CLUMPIFY_SUBS" threads=8 >>"$W/log" 2>&1
        python3 "$ADAPT" --tool clumpify --reads "$FQ" --marked "$W/clumped.fq" \
            --out-prefix "$CELL/${acc}_clumpify" >>"$W/log" 2>&1

        # TrieDedup: whole file, 'cpp' implementation. Not binned -- whether the trie can merge
        # reads of unequal length is undocumented, so binning cannot be justified as lossless.
        # 'cpp' because the Python trie recurses once per base and hits Python's 1000-frame
        # limit on long reads. The wrapper SKIPS and exits 0 if the output already exists and is
        # >=100 bytes, so it is removed first.
        if [ -d "$TRIEDEDUP_DIR" ]; then
          rm -f "$W/td.txt"
          if ( cd "$TRIEDEDUP_DIR" && python3 TrieDedupWrapper.py cpp trie "$FQ" \
                 uniq2dup "$W/td.txt" ) >>"$W/log" 2>&1 && [ -s "$W/td.txt" ]; then
            python3 "$ADAPT" --tool triededup --reads "$FQ" \
                --native "$W/td.txt" --out-prefix "$CELL/${acc}_triededup" >>"$W/log" 2>&1
          else
            echo "      TrieDedup FAILED on $lbl/$acc (see $W/log)" >&2
          fi
        fi
        rm -f "$W/norm.fastq" "$W"/*.fq "$W"/*.fq.gz "$W"/*.fa "$W"/*.clstr 2>/dev/null
      done
    done < "$CHAIN/grid.tsv"
  fi
fi

# ---- 3. score all four at pair- and read-level ----
echo "[3/4] scoring ..."
python3 "$HERE/score_gradient.py" --out-root "$CHAIN" --repo "$REPO" --out "$SCORES"

# ---- 4. render the 3x3 grids (pair + read) ----
echo "[4/4] plotting 3x3 grids ..."
PLOT_LABEL="${LABEL:-endpoint_ani=${ENDPOINT_ANI_THRESHOLD}}"
python3 "$HERE/plot_gradient_grids.py" --scores "$SCORES" --outdir "$OUTDIR" \
    --prefix "$PLOT_PREFIX" --label "$PLOT_LABEL" $([ "$FORCE" = "1" ] && echo --force)

echo "Done -> $SCORES, $OUTDIR/${PLOT_PREFIX}_{pair,read}.png"
