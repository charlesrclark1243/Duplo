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

# TLS-BLAT is the TELSVirus main-branch pipeline; it is cloned into the workspace root.
TELSVIRUS_REPO="${TELSVIRUS_REPO:-$WORKSPACE/TELSVirus}"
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
SCORES="${SCORES:-$OUTDIR/gradient_scores${TAG}.tsv}"
PLOT_PREFIX="${PLOT_PREFIX:-gradient_grid${TAG}}"

# The only Duplo knob the endpoint filter still exposes.
export ENDPOINT_ANI_THRESHOLD="${ENDPOINT_ANI_THRESHOLD:-0.5}"

# Cells are seed-deterministic, so a re-run with different Duplo params should reuse them
# rather than re-extract (faster, and it cannot disturb data other runs are scored against).
REUSE_CELLS="${REUSE_CELLS:-1}"

# Which tools to run. markdup and BLAT do not depend on any Duplo parameter, so when only the
# Duplo config changed, TOOLS=Duplo reuses their existing outputs (scoring reads them off disk)
# instead of recomputing them for hours.
TOOLS="${TOOLS:-markdup,Duplo,BLAT}"

# Snakemake tracks neither the config file nor the C++ binaries as rule inputs, so an existing
# {acc}_clusters.json looks up to date even when the parameters or the binary changed -- a
# re-run would then silently re-score stale output. Deleting the Duplo products first is what
# actually forces the new configuration to take effect. Trimmed reads are kept (crop_len is
# unchanged and re-trimming is expensive).
FRESH_DUPLO="${FRESH_DUPLO:-1}"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"
cd "$REPO"
mkdir -p "$OUTDIR"

# ---- prerequisites ---------------------------------------------------------
[ -d "$BASE" ] || { echo "ERROR: base library $BASE missing." >&2
                    echo "  Build it with experiments/synthetic/datagen/run_pipeline.sh" >&2; exit 1; }
[ -f "$U8" ]   || { echo "ERROR: parent-ANI matrix $U8 missing." >&2
                    echo "  Build it with datagen/parent_ani.py + datagen/build_u8_matrix.py" >&2; exit 1; }

if [[ ",$TOOLS," == *",BLAT,"* ]] && [ ! -d "$TELSVIRUS_REPO" ]; then
  echo "Cloning TELSVirus (TLS-BLAT baseline) -> $TELSVIRUS_REPO"
  git clone --branch main "$TELSVIRUS_URL" "$TELSVIRUS_REPO" \
    || echo "  clone FAILED - BLAT rows will be skipped" >&2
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
        echo "Set TAG=_something for a new run, or FORCE=1 to overwrite." >&2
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
    case "$tool" in
        markdup) jobs="$MARKDUP_JOBS" ;;
        *)       jobs="$SNAKE_JOBS" ;;
    esac
    echo "  -> $tool (jobs=$jobs)"
    python3 "$HERE/run_batches.py" --runlist "$RUNLIST" --repo "$REPO" --tools "$tool" --jobs "$jobs"
done

# ---- 3. score all four at pair- and read-level ----
echo "[3/4] scoring ..."
python3 "$HERE/score_gradient.py" --out-root "$CHAIN" --repo "$REPO" --out "$SCORES"

# ---- 4. render the 3x3 grids (pair + read) ----
echo "[4/4] plotting 3x3 grids ..."
PLOT_LABEL="${LABEL:-endpoint_ani=${ENDPOINT_ANI_THRESHOLD}}"
python3 "$HERE/plot_gradient_grids.py" --scores "$SCORES" --outdir "$OUTDIR" \
    --prefix "$PLOT_PREFIX" --label "$PLOT_LABEL" $([ "$FORCE" = "1" ] && echo --force)

echo "Done -> $SCORES, $OUTDIR/${PLOT_PREFIX}_{pair,read}.png"
