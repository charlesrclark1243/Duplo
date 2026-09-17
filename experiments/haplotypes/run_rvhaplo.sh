#!/usr/bin/env bash
# =============================================================================
# Haplotype reconstruction on deduplicated reads, with RVHaplo, one run per accession.
#
# Duplo replaces each duplicate cluster with a single POA consensus. Where a cluster is pure that
# is error correction; where it merged reads from different molecules -- and pair-level precision
# says clusters are systematically too large -- heaviest-bundling emits the MAJORITY base at every
# discriminating position, so a minority haplotype is overwritten with no ambiguity code and no
# drop in the (flat) quality string. Running a haplotype reconstructor on the deduplicated reads
# is the direct test of whether that has happened: compare the haplotype count and the haplotype
# sequences per accession, pre-dedup versus post-dedup, per tool.
#
# End to end, one invocation:
#   1. create the conda env if it does not exist, and activate it
#   2. check out the pinned RVHaplo submodule and verify it
#   3. dereplicate the reference panel (exact duplicates only)
#   4. align, split per accession, run RVHaplo on each
#   5. tabulate the results
#
# Ported from TELSVirus's add-rvhaplo branch (workflow/scripts/run_rvhaplo.sh). Differences:
# that pipeline consumed SAMs produced by an earlier Snakemake rule and a directory of per-virus
# FASTAs; this is standalone -- it aligns, splits by accession, and drives the pinned RVHaplo itself.
#
# Usage:
#   run_rvhaplo.sh --reads dedup.fastq.gz --ref panel.fasta --outdir DIR [options]
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"

READS=""; REF=""; OUTDIR=""; LABEL=""; STRAIN_DB=""
THREADS="$(nproc 2>/dev/null || echo 8)"
MIN_READS=100
REF_LENGTH_LIMIT=50000
# RVHaplo's own default (50) requires an MCL cluster of >=50 reads before it is eligible for
# hierarchical merging into a haplotype; if every cluster falls below that, the "large" bucket is
# empty and hierarchical_cluster.py crashes (nod[:, 0] on a 1-D array -- np.array([]) collapses
# ragged/empty lists to 1-D). Deduplicated accessions routinely produce small read graphs (a few
# dozen to a few hundred nodes), well under 50, so the default is set for pre-dedup-scale depth
# and needs lowering here. patch_rvhaplo.py additionally guards the crash itself, so an empty
# "large" bucket now reports one haplotype instead of dying.
LAR_CLUSTER=5
# RVHaplo's -or: the number of SNV sites two reads must BOTH cover before an edge between them is
# even considered. Upstream's 5 assumes a reference dense in SNVs relative to read length. On
# SRR28475757 the accessions that succeeded carry 20-92 SNV/kb, so a ~500bp read spans 10-46
# sites and clears 5 easily; the ones that failed carry 3.8-11.0 SNV/kb, giving 1.7-4.5 sites per
# read -- below the threshold, so almost no pair forms an edge and the graph starves.
#
# 3 is the floor worth using. The weight test that follows is
# (1-(0.1+d)/(N+0.1)) >= weight_read, so at N=3 a single disagreement scores 0.645 and fails: an
# edge still means all three shared sites agree. At N=1 it degenerates to "do these two reads
# match at the one site they share", a coin flip at a biallelic site -- that wires up half of all
# overlapping pairs at random and MCL clusters on noise, which is worse than an honest failure.
OVLAP_READ=5
ACCESSIONS=""
KEEP_BAM=0
DEREP=1
TABULATE=1
ENV_NAME="rvhaplo"
RVHAPLO_DIR="${RVHAPLO_DIR:-$REPO/RVHaplo}"
CREATE_ENV=0

usage() {
    sed -n '3,25p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    cat <<'EOF'

Options:
  --reads FILE        deduplicated reads (FASTQ/FASTQ.GZ). Required.
  --ref FILE          reference panel FASTA to align against. Required.
  --outdir DIR        output root. Required.
  --label NAME        tag for the output rows, e.g. "duplo_apr03_bc05" (default: reads basename).
  --strain-db FILE    accession<TAB>virus table, passed to parse_rvhaplo.py to name the Virus
                      column in the tabulated output.
  --accessions LIST   comma list, or a file with one per line, restricting which accessions are
                      run. Default: every accession with >= --min-reads aligned reads.
  --min-reads N       skip accessions with fewer aligned reads (default 100). RVHaplo needs
                      depth to call SNV sites; below ~100 it reports nothing and costs minutes.
  --ref-length-limit N
                      skip accessions longer than this (default 50000). RVHaplo's read graph is
                      quadratic-ish in reference length; the flag file records the skip.
  --lar-cluster N     RVHaplo's -l: minimum MCL-cluster size to treat as a haplotype candidate
                      (default 5, RVHaplo's own default is 50). RVHaplo's default assumes deep
                      pre-dedup-scale coverage; on a heavily deduplicated accession every MCL
                      cluster can fall below 50. Raise this back towards 50 for very deep
                      (e.g. pre-dedup) accessions if you want RVHaplo's default sensitivity there.
  --ovlap-read N      RVHaplo's -or: SNV sites two reads must share before an edge is considered
                      (default 5). Lower to 3 on references with sparse SNVs; see the comment on
                      OVLAP_READ above for why 1 is not a safe floor.
  --no-derep          do not dereplicate the reference panel. Only for a panel already known to
                      be free of exact duplicates -- duplicates force MAPQ 0, which zeroes every
                      read-graph edge weight and produces an empty graph.
  --no-tabulate       skip the final parse_rvhaplo.py step.
  --threads N         threads for minimap2 and RVHaplo (default: nproc).
  --create-env        create the rvhaplo conda env from environment.yaml, then exit. Not normally
                      needed: a normal run creates the env if it is missing.
  --keep-bam          keep the per-accession SAM/BAM files (they are large).
  -h, --help          this message.

Environment:
  RVHAPLO_DIR   RVHaplo checkout to use (default: the pinned RVHaplo submodule in this repo).
                Point it elsewhere only to test a different RVHaplo; the pin check is skipped
                when it is not the submodule.
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --reads)             READS="$2"; shift 2 ;;
        --ref)               REF="$2"; shift 2 ;;
        --outdir)            OUTDIR="$2"; shift 2 ;;
        --label)             LABEL="$2"; shift 2 ;;
        --strain-db)         STRAIN_DB="$2"; shift 2 ;;
        --accessions)        ACCESSIONS="$2"; shift 2 ;;
        --min-reads)         MIN_READS="$2"; shift 2 ;;
        --ref-length-limit)  REF_LENGTH_LIMIT="$2"; shift 2 ;;
        --lar-cluster)       LAR_CLUSTER="$2"; shift 2 ;;
        --ovlap-read)        OVLAP_READ="$2"; shift 2 ;;
        --threads)           THREADS="$2"; shift 2 ;;
        --no-derep)          DEREP=0; shift ;;
        --no-tabulate)       TABULATE=0; shift ;;
        --create-env)        CREATE_ENV=1; shift ;;
        --keep-bam)          KEEP_BAM=1; shift ;;
        -h|--help)           usage; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; usage >&2; exit 1 ;;
    esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

# ---------------------------------------------------------------------------
# Conda: create the env if it is missing, then activate it.
#
# Activating from inside a script needs conda.sh sourced explicitly -- `conda activate` is a
# shell function, not the conda binary, so it does not exist in a non-interactive shell. `set -u`
# has to come off around it: conda's own activation scripts read unset variables and would abort
# the run on an error that is not ours.
#
# This matters more than it looks. duplo-bench carries minimap2 and samtools but not tqdm, pysam,
# mcl or medaka, so a run launched from the wrong env aligns perfectly, then every RVHaplo Python
# stage dies on `import` -- and rvhaplo.sh runs its downstream stages unconditionally and exits 0
# with "complete reconstructing haplotypes" at the end of a log that is nothing but tracebacks.
# 31 accessions produced 31 identically-sized logs and no output that way.
# ---------------------------------------------------------------------------
ensure_env() {
    command -v conda >/dev/null || die "conda not on PATH"
    local base; base="$(conda info --base 2>/dev/null)" || die "could not locate the conda base"
    [ -f "$base/etc/profile.d/conda.sh" ] || die "$base/etc/profile.d/conda.sh not found"

    if ! conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
        log "conda env '$ENV_NAME' not found - creating from $HERE/environment.yaml"
        conda env create -f "$HERE/environment.yaml" || die "env creation failed"
    fi

    if [ "${CONDA_DEFAULT_ENV:-}" != "$ENV_NAME" ]; then
        set +u
        # shellcheck disable=SC1091
        source "$base/etc/profile.d/conda.sh"
        conda activate "$ENV_NAME"
        local rc=$?
        set -u
        [ "$rc" -eq 0 ] || die "could not activate conda env '$ENV_NAME'"
        log "activated conda env '$ENV_NAME'"
    else
        log "conda env '$ENV_NAME' already active"
    fi
}

if [ "$CREATE_ENV" = 1 ]; then
    command -v conda >/dev/null || die "conda not on PATH"
    if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
        log "conda env '$ENV_NAME' already exists - nothing to do"
    else
        log "creating conda env '$ENV_NAME' from $HERE/environment.yaml"
        conda env create -f "$HERE/environment.yaml" || die "env creation failed"
    fi
    log "now: conda activate $ENV_NAME"
    exit 0
fi

[ -n "$READS" ]  || die "--reads is required"
[ -n "$REF" ]    || die "--ref is required"
[ -n "$OUTDIR" ] || die "--outdir is required"
[ -f "$READS" ]  || die "reads not found: $READS"
[ -f "$REF" ]    || die "reference not found: $REF"
[ -n "$LABEL" ]  || LABEL="$(basename "$READS" | sed 's/\.f\(ast\)\?q\(\.gz\)\?$//')"
[ -z "$STRAIN_DB" ] || [ -f "$STRAIN_DB" ] || die "strain db not found: $STRAIN_DB"

ensure_env

# Every one of these is present in rvhaplo and absent from at least one of the other envs in this
# repo, so the check is what separates "right env" from "close enough to align".
for t in minimap2 samtools python3 mcl mcxload mcxdump medaka; do
    command -v "$t" >/dev/null || die "$t not on PATH (conda activate $ENV_NAME)"
done
python3 -c "import tqdm, pysam, scipy, numpy" 2>/dev/null \
    || die "tqdm/pysam/scipy/numpy missing from '$ENV_NAME' -- recreate it with --create-env"

# ---------------------------------------------------------------------------
# RVHaplo itself: clone to a sibling directory, then patch it.
#
# The patch is required, not cosmetic, and its failure is silent: unpatched, RVHaplo's fork-based
# ProcessPoolExecutor yields nothing, so every accession finishes in ~1s reporting zero
# haplotypes. That reads as "no variation here" rather than as a crash -- which on this
# experiment is precisely the wrong conclusion. patch_rvhaplo.py verifies its own work and exits
# non-zero if any ProcessPoolExecutor survives, so a failure stops the run instead of producing
# 88 empty results.
# ---------------------------------------------------------------------------
# RVHaplo is a pinned submodule: jonathan-bravo/RVHaplo, the fork TELSVirus uses. It carries six
# fixes upstream lacks -- fork/ProcessPool replaced by threads, the binomtest n=0 crash on
# deletion-only columns, read-graph files truncated rather than appended, the empty-graph check
# corrected for subgraph mode, empty MCL partitions handled, and medaka's single-haplotype
# handoff -- so pinning it is what makes a run reproducible instead of dependent on whatever
# upstream happens to be. The checkout is verified against the recorded pin: a stale submodule
# would otherwise change results silently, which is the failure mode this whole pipeline keeps
# running into.
if [ "$RVHAPLO_DIR" = "$REPO/RVHaplo" ]; then
    if [ ! -f "$RVHAPLO_DIR/rvhaplo.sh" ]; then
        log "initialising RVHaplo submodule"
        git -C "$REPO" submodule update --init --recursive RVHaplo >/dev/null 2>&1 \
            || die "could not initialise the RVHaplo submodule"
    fi
    want=$(git -C "$REPO" rev-parse :RVHaplo 2>/dev/null)
    have=$(git -C "$RVHAPLO_DIR" rev-parse HEAD 2>/dev/null)
    if [ -n "$want" ] && [ "$want" != "$have" ]; then
        die "RVHaplo checkout is $have but the pin is $want -- run: git submodule update --init --recursive"
    fi
fi
[ -f "$RVHAPLO_DIR/rvhaplo.sh" ] || die "$RVHAPLO_DIR does not look like an RVHaplo checkout"

python3 "$HERE/patch_rvhaplo.py" --rvhaplo-dir "$RVHAPLO_DIR" \
    || die "could not patch RVHaplo -- refusing to run, results would be silently empty"

# Logs live OUTSIDE the run directory: rvhaplo.sh starts with `rm -rf $file_path`, so anything
# written into its own -o directory is deleted the moment it starts.
mkdir -p "$OUTDIR"/{aln,refs,runs,logs,panel}

# ---------------------------------------------------------------------------
# Dereplicate the panel.
#
# Two accessions carrying the same sequence are indistinguishable to minimap2, so every read that
# lands on the pair gets MAPQ 0. RVHaplo's read-graph edge weight is
#     (1-10**(-MAPQ_i/10)) * (1-10**(-MAPQ_j/10)) * (1-(0.1+d)/(N+0.1))
# whose first two factors are exactly zero at MAPQ 0 -- so no edge can ever clear weight_read,
# the graph comes out empty, and the accession dies at "No enough reads with overlaps". On the
# 58,221-sequence panel this cost four accessions to two redundant records (JF713713.1 /
# NC_023675.1 and NC_022787.1 / JQ860350.1); dereplication removed 13,864 exact duplicates.
#
# Cached on mtime: the scan is 33M comparisons and ~15s, not worth repeating per run.
# ---------------------------------------------------------------------------
if [ "$DEREP" = 1 ]; then
    DEREP_REF="$OUTDIR/panel/$(basename "${REF%.*}").derep.fasta"
    DEREP_MAP="${DEREP_REF%.fasta}_mapping.tsv"
    if [ -s "$DEREP_REF" ] && [ "$DEREP_REF" -nt "$REF" ]; then
        log "panel dereplication cached -> $(basename "$DEREP_REF")"
    else
        log "dereplicating $(basename "$REF")"
        python3 "$REPO/experiments/common/derep_panel.py" --panel "$REF" \
            --outfile "$DEREP_REF" --mapping "$DEREP_MAP" || die "panel dereplication failed"
    fi
    REF="$DEREP_REF"
fi

WORK="$OUTDIR/aln/$LABEL"

# ---------------------------------------------------------------------------
# Align once against the whole panel, then split per accession. Aligning per accession instead
# would let every read map somewhere regardless of how poorly it fits, inventing coverage on
# references the read never belonged to.
#
# The cache is invalidated by a panel newer than the BAM -- otherwise a first run on the raw
# panel would leave a BAM that a later dereplicated run silently reuses, keeping every MAPQ 0.
# ---------------------------------------------------------------------------
if [ ! -s "$WORK.bam" ] || [ "$REF" -nt "$WORK.bam" ]; then
    log "$LABEL: aligning to $(basename "$REF")"
    minimap2 -ax map-ont --secondary=no -t "$THREADS" "$REF" "$READS" 2>/dev/null \
        | samtools sort -@ "$THREADS" -o "$WORK.bam" - || die "alignment failed"
    samtools index "$WORK.bam"
else
    log "$LABEL: alignment cached"
fi

# ---- which accessions to run ------------------------------------------------
ACC_LIST="$OUTDIR/aln/${LABEL}.accessions"
if [ -n "$ACCESSIONS" ] && [ -f "$ACCESSIONS" ]; then
    cp "$ACCESSIONS" "$ACC_LIST"
elif [ -n "$ACCESSIONS" ]; then
    tr ',' '\n' <<< "$ACCESSIONS" > "$ACC_LIST"
else
    samtools idxstats "$WORK.bam" \
        | awk -v m="$MIN_READS" -F'\t' '$1!="*" && $3>=m {print $1}' > "$ACC_LIST"
fi
NACC=$(wc -l < "$ACC_LIST")
log "$LABEL: $NACC accession(s) with >= $MIN_READS reads"
# A sample where nothing clears the depth floor is a real result -- an empty one -- not an error.
# It still gets a summary table, for two reasons: it belongs in the denominator of any prevalence
# claim ("101 of 104 samples" is wrong if two samples were dropped for being empty), and any
# resume logic keyed on "does a summary table exist" would otherwise re-align it on every restart
# forever. SRR28475841 and SRR28475853 are both of these.
if [ "$NACC" -eq 0 ]; then
    log "$LABEL: no accession reached --min-reads $MIN_READS - empty sample"
    if [ "$TABULATE" = 1 ]; then
        tab_args=(--indir "$OUTDIR/runs" --out-prefix "$OUTDIR/$LABEL"
                  --label "$LABEL" --logs-dir "$OUTDIR/logs")
        [ -n "$STRAIN_DB" ] && tab_args+=(--strain-db "$STRAIN_DB")
        python3 "$HERE/parse_rvhaplo.py" "${tab_args[@]}" || die "tabulation failed"
    fi
    exit 0
fi

# ---- per-accession RVHaplo --------------------------------------------------
while read -r acc; do
    [ -n "$acc" ] || continue
    rundir="$OUTDIR/runs/${LABEL}__${acc}"
    [ -s "$rundir/rvhaplo_haplotypes.fasta" ] && { log "  $acc: cached"; continue; }
    mkdir -p "$rundir"

    accref="$OUTDIR/refs/${acc}.fasta"
    [ -s "$accref" ] || samtools faidx "$REF" "$acc" > "$accref" 2>/dev/null
    [ -s "$accref" ] || { log "  $acc: not in $REF - skipping"; continue; }

    reflen=$(awk '/^>/{next}{n+=length($0)} END{print n+0}' "$accref")
    if [ "$reflen" -ge "$REF_LENGTH_LIMIT" ]; then
        touch "$rundir/viral-ref-too-long.flag"
        log "  $acc: reference ${reflen}bp >= $REF_LENGTH_LIMIT - skipping"
        continue
    fi

    # RVHaplo's src/count_frequency.py does `ref_name = bamfile.references[0]` -- it ignores the
    # -r reference entirely and counts coverage on whatever @SQ comes FIRST in the header. A SAM
    # carrying the whole panel's header therefore gets scored against the panel's first accession,
    # which has no reads here, producing a header-only ACGT table, zero SNV sites, and a cascade
    # of downstream failures that still exits 0. So the header must be cut down to this accession.
    # awk rather than grep: accessions contain dots, which are regex metacharacters.
    sam="$OUTDIR/aln/${LABEL}__${acc}.sam"
    { samtools view -H "$WORK.bam" \
        | awk -v a="$acc" '$1!="@SQ"{print; next} {for(i=2;i<=NF;i++) if($i=="SN:"a){print; break}}'
      samtools view -F 260 "$WORK.bam" "$acc"; } > "$sam" 2>/dev/null
    reads=$(samtools view -c -F 260 "$sam" 2>/dev/null || echo 0)
    if [ "$reads" -lt "$MIN_READS" ]; then
        log "  $acc: $reads reads < $MIN_READS - skipping"
        rm -f "$sam"; continue
    fi

    # RVHaplo partitions its read graph; upstream's own heuristic is one subgraph per 25k reads.
    sub_graph=1
    [ "$reads" -gt 50000 ] && sub_graph=$(( reads / 25000 ))

    log "  $acc: ${reads} reads, ${reflen}bp, sub_graph=${sub_graph}"
    abs_sam=$(readlink -f "$sam"); abs_ref=$(readlink -f "$accref")
    abs_out=$(readlink -f "$rundir")
    # Run from RVHaplo's own directory: rvhaplo.sh resolves ./src/ relatively.
    rlog="$OUTDIR/logs/${LABEL}__${acc}.log"
    ( cd "$RVHAPLO_DIR" && bash rvhaplo.sh -i "$abs_sam" -r "$abs_ref" \
        -t "$THREADS" -sg "$sub_graph" -l "$LAR_CLUSTER" -or "$OVLAP_READ" -o "$abs_out/" ) \
        > "$rlog" 2>&1 \
        || log "  $acc: RVHaplo FAILED (see $rlog) - continuing"

    [ "$KEEP_BAM" = 1 ] || rm -f "$sam"
done < "$ACC_LIST"

[ "$KEEP_BAM" = 1 ] || rm -f "$WORK.bam" "$WORK.bam.bai"

log "$LABEL: done -> $OUTDIR/runs/"

# ---- tabulate ---------------------------------------------------------------
# rvhaplo.sh's exit status is meaningless (it exits 0 through any failure), so the tables are
# where a run is actually read. classify_failure() in parse_rvhaplo.py separates an empty read
# graph from a clustering crash from a genuinely clonal population -- distinctions that decide
# whether a missing haplotype is a pipeline artifact or a result.
if [ "$TABULATE" = 1 ]; then
    log "$LABEL: tabulating"
    tab_args=(--indir "$OUTDIR/runs" --out-prefix "$OUTDIR/$LABEL"
              --label "$LABEL" --logs-dir "$OUTDIR/logs")
    [ -n "$STRAIN_DB" ] && tab_args+=(--strain-db "$STRAIN_DB")
    python3 "$HERE/parse_rvhaplo.py" "${tab_args[@]}" || die "tabulation failed"
    log "$LABEL: wrote $OUTDIR/${LABEL}_summary.tsv and $OUTDIR/${LABEL}_haplotypes.tsv"
fi

exit 0
