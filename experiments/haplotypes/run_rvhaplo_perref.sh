#!/usr/bin/env bash
# =============================================================================
# Per-reference haplotype reconstruction: align one sample against EVERY reference in the panel
# individually, then run RVHaplo on each resulting BAM.
#
# Why per-reference rather than one panel-wide alignment (what run_rvhaplo.sh does):
# aligning against the whole panel forces minimap2 to choose between near-identical references,
# and it cannot -- so reads land at MAPQ 0. RVHaplo's read-graph edge weight is
#
#     (1 - 10**(-MAPQ_i/10)) * (1 - 10**(-MAPQ_j/10)) * (1 - (0.1 + d)/(N + 0.1))
#
# whose first two factors are exactly zero at MAPQ 0, so no edge can clear weight_read and the
# accession dies with an empty read graph. Measured on the oral cohort: all 400 failures were
# empty read graphs, failing accessions averaged ~90% MAPQ-0 reads, and realigning those same
# reads to their reference ALONE lifted usable MAPQ from 0-1% to 94-100% in 8 of 8 cases.
#
# The trade-off is real and deliberate: with only one reference in the index every read maps
# somewhere regardless of how well it fits, so a BAM here is "reads that align to this reference
# at all", not "reads that belong to this reference". Read assignment is no longer exclusive --
# the same read appears in many BAMs. Downstream analysis has to account for that.
#
# Two phases, because the second is far more expensive than the first and you want every
# alignment banked before starting it:
#
#   1. align    one minimap2 per reference, 4 concurrent x 4 threads
#   2. rvhaplo  one RVHaplo per BAM,        4 concurrent x 4 threads
#
# Both phases are resumable. Completion is recorded by a marker file written only AFTER the work
# lands atomically, so an interrupted job leaves no marker and is simply redone on the next
# invocation. Re-running the script is always safe and always picks up where it stopped.
#
# Usage:
#   run_rvhaplo_perref.sh --reads S.fastq.gz --ref panel.fasta --outdir DIR [options]
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"

# ---------------------------------------------------------------------------
# Worker dispatch. The script re-invokes itself for each unit of work so that `xargs -P` can do
# the scheduling; everything a worker needs arrives through the environment, exported below.
# These branches must come before argument parsing, which they do not use.
# ---------------------------------------------------------------------------
if [ "${1:-}" = "--worker-align" ]; then
    acc="$2"
    ref="$PR_OUT/refs/${acc}.fasta"
    bam="$PR_OUT/bam/${acc}.bam"
    log="$PR_OUT/logs/align/${acc}.log"
    [ -s "$ref" ] || samtools faidx "$PR_PANEL" "$acc" > "$ref" 2>>"$log"
    if [ ! -s "$ref" ]; then echo "faidx failed for $acc" >> "$log"; exit 0; fi
    # Write to .tmp and rename: a killed job then leaves a stray .tmp and NO .done, so the next
    # run redoes it. A BAM at its final path is therefore always complete.
    if minimap2 -ax map-ont --secondary=no -t "$PR_THREADS" "$ref" "$PR_READS" 2>>"$log" \
        | samtools view -b -F 0x904 - 2>>"$log" \
        | samtools sort -@ 2 -o "$bam.tmp" - 2>>"$log"; then
        mv -f "$bam.tmp" "$bam"
        samtools index "$bam" 2>>"$log"
        samtools view -c "$bam" > "$PR_OUT/bam/${acc}.count" 2>>"$log"
        touch "$PR_OUT/bam/${acc}.done"
    else
        rm -f "$bam.tmp"
        echo "alignment failed" >> "$log"
    fi
    exit 0
fi

if [ "${1:-}" = "--worker-rvhaplo" ]; then
    acc="$2"
    ref="$PR_OUT/refs/${acc}.fasta"
    bam="$PR_OUT/bam/${acc}.bam"
    rundir="$PR_OUT/runs/${acc}"
    log="$PR_OUT/logs/rvhaplo/${acc}.log"
    stat="$PR_OUT/runs/${acc}.status"

    n=$(cat "$PR_OUT/bam/${acc}.count" 2>/dev/null || echo 0)
    if [ "$n" -lt "$PR_MIN_READS" ]; then
        echo "skipped:below_min_reads	$n" > "$stat"
        touch "$PR_OUT/runs/${acc}.done"; exit 0
    fi
    reflen=$(awk 'NR==1{next}{n+=length($0)} END{print n+0}' "$ref")
    if [ "$reflen" -ge "$PR_REF_LEN_LIMIT" ]; then
        echo "skipped:ref_too_long	$reflen" > "$stat"
        touch "$PR_OUT/runs/${acc}.done"; exit 0
    fi

    # RVHaplo partitions its read graph; upstream's own heuristic is one subgraph per 25k reads.
    sg=1; [ "$n" -gt 50000 ] && sg=$(( n / 25000 ))

    # rvhaplo.sh opens with `rm -rf` on its own -o path, so logs live outside it. It also
    # resolves ./src/ relatively, hence the cd.
    ( cd "$PR_RVHAPLO_DIR" && bash rvhaplo.sh -i "$bam" -r "$ref" \
        -t "$PR_THREADS" -sg "$sg" -l "$PR_LAR_CLUSTER" -or "$PR_OVLAP_READ" \
        -o "$rundir/" ) > "$log" 2>&1
    rc=$?

    # rvhaplo.sh exits 0 through essentially any failure, so the FASTA is the real signal.
    if [ -s "$rundir/rvhaplo_haplotypes.fasta" ]; then
        echo "ok	$n	$(grep -c '^>' "$rundir/rvhaplo_haplotypes.fasta")" > "$stat"
    else
        echo "failed	$n	rc=$rc" > "$stat"
    fi
    # Marked done either way: a legitimate no-result must not be retried forever. Reaching this
    # line at all means RVHaplo ran to completion rather than the job being killed.
    touch "$PR_OUT/runs/${acc}.done"
    exit 0
fi

# ---------------------------------------------------------------------------
READS=""; REF=""; OUTDIR=""
JOBS=4
THREADS=4
MIN_READS=0
REF_LEN_LIMIT=50000
# RVHaplo's own defaults. Nothing is retuned here, and nothing is patched: RVHaplo is the pinned
# jonathan-bravo fork, run exactly as Johnny ships it (see PATCH_FLAGS below).
LAR_CLUSTER=50
OVLAP_READ=5
PHASE="all"
DEREP=1
# Empty on purpose: RVHaplo is now the pinned jonathan-bravo fork, which already carries the
# threading change AND the binomtest n=0 guard, plus four fixes our patch layer never had. Our
# own guards are therefore not applied -- what runs is Johnny's code. patch_rvhaplo.py still
# runs, but as a VERIFIER: against the fork it modifies 0 files and simply asserts that no
# ProcessPoolExecutor or live fork start-method survives.
PATCH_FLAGS=""
TARGETS=""
SELECT=0; STRAIN_DB=""; HOST=""; SKIP_HOST=0
ENV_NAME="rvhaplo"
RVHAPLO_DIR="${RVHAPLO_DIR:-$REPO/RVHaplo}"

usage() {
    sed -n '3,35p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    cat <<'EOF'

Options:
  --reads FILE        reads for the ONE sample to process (FASTQ/FASTQ.GZ). Required.
  --ref FILE          reference panel FASTA. Every record becomes its own alignment. Required.
  --outdir DIR        output root. Required.
  --jobs N            concurrent jobs per phase (default 4).
  --threads N         threads per job (default 4).
  --phase P           align | rvhaplo | all | status   (default all)
  --min-reads N       phase 2 skips a BAM with fewer aligned reads (default 0: attempt every BAM).
  --ref-length-limit N  phase 2 skips references at or above this length (default 50000).
  --lar-cluster N     RVHaplo -l  (default 50, RVHaplo's own default).
  --ovlap-read N      RVHaplo -or (default 5, RVHaplo's own default).
  --targets FILE      restrict to these accessions, one per line. Produced by
                      select_targets.sh, which applies TELSVirus's selection: >80% horizontal
                      coverage, then the single best accession per virus. Without it every
                      reference in the panel is processed, which on a 44k panel meant 43,296
                      empty BAMs and 925 PRRSV references reconstructing one population.
  --select-targets    choose ONE reference per virus with TELSVirus's own method before running,
                      instead of every reference: host removal, one panel-wide alignment, soft-clip
                      filter, then breadth > 80% and the broadest reference per virus. Runs
                      select_targets.sh, which calls TELSVirus's scripts unchanged. Needs
                      --strain-db, and --host unless --skip-host-removal.
  --strain-db FILE    accession<TAB>virus table, for --select-targets.
  --host FILE         host genome FASTA(.gz), for --select-targets.
  --skip-host-removal select from the reads as given (not TELSVirus-faithful).
  --no-derep          skip exact-duplicate removal from the panel.
  --patch-flags STR   flags passed to patch_rvhaplo.py (default "": apply nothing, just verify
                      the pinned fork. Use "--with-cmore-guard" to add the empty-c_more guard,
                      which the fork does NOT carry).
  -h, --help          this message.
EOF
}

# An option whose value is missing silently swallows the NEXT flag: `--outdir $D` with D unset
# became `--outdir --phase`, leaving "rvhaplo" as a stray argument. Reject a value that is empty
# or looks like a flag instead.
req() {
    case "${2:-}" in
        ""|--*) echo "ERROR: $1 requires a value (got '${2:-}')" >&2; exit 1 ;;
    esac
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --reads)             req "$1" "${2:-}"; READS="$2"; shift 2 ;;
        --ref)               req "$1" "${2:-}"; REF="$2"; shift 2 ;;
        --outdir)            req "$1" "${2:-}"; OUTDIR="$2"; shift 2 ;;
        --jobs)              req "$1" "${2:-}"; JOBS="$2"; shift 2 ;;
        --threads)           req "$1" "${2:-}"; THREADS="$2"; shift 2 ;;
        --phase)             req "$1" "${2:-}"; PHASE="$2"; shift 2 ;;
        --min-reads)         req "$1" "${2:-}"; MIN_READS="$2"; shift 2 ;;
        --ref-length-limit)  req "$1" "${2:-}"; REF_LEN_LIMIT="$2"; shift 2 ;;
        --lar-cluster)       req "$1" "${2:-}"; LAR_CLUSTER="$2"; shift 2 ;;
        --ovlap-read)        req "$1" "${2:-}"; OVLAP_READ="$2"; shift 2 ;;
        --targets)           req "$1" "${2:-}"; TARGETS="$2"; shift 2 ;;
        --select-targets)    SELECT=1; shift ;;
        --strain-db)         req "$1" "${2:-}"; STRAIN_DB="$2"; shift 2 ;;
        --host)              req "$1" "${2:-}"; HOST="$2"; shift 2 ;;
        --skip-host-removal) SKIP_HOST=1; shift ;;
        --no-derep)          DEREP=0; shift ;;
        --patch-flags)       req "$1" "${2:-}"; PATCH_FLAGS="$2"; shift 2 ;;
        -h|--help)           usage; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; usage >&2; exit 1 ;;
    esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -n "$READS" ]  || die "--reads is required"
[ -n "$REF" ]    || die "--ref is required"
[ -n "$OUTDIR" ] || die "--outdir is required"
[ -f "$READS" ]  || die "reads not found: $READS"
[ -f "$REF" ]    || die "reference not found: $REF"

# ---- conda -----------------------------------------------------------------
command -v conda >/dev/null || die "conda not on PATH"
CONDA_BASE="$(conda info --base 2>/dev/null)" || die "could not locate the conda base"
if [ "${CONDA_DEFAULT_ENV:-}" != "$ENV_NAME" ]; then
    set +u; . "$CONDA_BASE/etc/profile.d/conda.sh"; conda activate "$ENV_NAME"; rc=$?; set -u
    [ "$rc" -eq 0 ] || die "could not activate conda env '$ENV_NAME'"
    log "activated conda env '$ENV_NAME'"
fi
for t in minimap2 samtools python3 mcl mcxload mcxdump medaka; do
    command -v "$t" >/dev/null || die "$t not on PATH (conda activate $ENV_NAME)"
done
python3 -c "import tqdm, pysam, scipy, numpy" 2>/dev/null || die "python deps missing from '$ENV_NAME'"

# mkdir BEFORE readlink: `readlink -f` returns an EMPTY string when more than the final path
# component is missing, which silently blanked OUTDIR and sent every derived path to /panel/...
mkdir -p "$OUTDIR" || die "could not create $OUTDIR"
OUTDIR="$(readlink -f "$OUTDIR")"
[ -n "$OUTDIR" ] || die "could not resolve --outdir"
mkdir -p "$OUTDIR"/{refs,bam,runs,panel,logs/align,logs/rvhaplo}

# ---- panel -----------------------------------------------------------------
# Exact duplicates would otherwise produce two identical BAMs and two identical RVHaplo runs.
ORIG_REF="$REF"
if [ "$DEREP" = 1 ]; then
    DEREP_REF="$OUTDIR/panel/$(basename "${REF%.*}").derep.fasta"
    if [ -s "$DEREP_REF" ] && [ "$DEREP_REF" -nt "$REF" ]; then
        log "panel dereplication cached"
    else
        log "dereplicating $(basename "$REF")"
        python3 "$REPO/experiments/common/derep_panel.py" --panel "$REF" \
            --outfile "$DEREP_REF" --mapping "${DEREP_REF%.fasta}_mapping.tsv" \
            || die "panel dereplication failed"
    fi
    REF="$DEREP_REF"
fi
[ -s "$REF.fai" ] || samtools faidx "$REF" || die "could not index $REF"
# ---- optional: TELSVirus target selection ------------------------------------
# Selection runs against the ORIGINAL panel, exactly as TELSVirus does, because dereplication
# changes which near-identical references compete for reads. The one bridge needed: if TELSVirus
# picks an accession that dereplication dropped, that name no longer exists in this run's panel
# and would silently vanish from --targets. The derep mapping records its byte-identical kept
# twin, so the pick is translated to that name -- same sequence, so the same reference.
if [ "$SELECT" = 1 ]; then
    [ -z "$TARGETS" ] || die "--select-targets and --targets are mutually exclusive"
    [ -n "$STRAIN_DB" ] || die "--select-targets needs --strain-db"
    if [ "$SKIP_HOST" = 1 ]; then host_args=(--skip-host-removal)
    else [ -n "$HOST" ] || die "--select-targets needs --host (or --skip-host-removal)"; host_args=(--host "$HOST"); fi
    SEL_DIR="$OUTDIR/selection"
    # -f, not -s: an EMPTY targets.txt is a finished selection (no virus above 80% breadth),
    # and must be cached like any other result rather than re-running host removal every time.
    if [ -f "$SEL_DIR/targets.txt" ]; then
        log "target selection cached ($(wc -l < "$SEL_DIR/targets.txt") target(s))"
    else
        log "selecting targets with TELSVirus's method"
        "$HERE/select_targets.sh" --reads "$READS" --ref "$ORIG_REF" --strain-db "$STRAIN_DB" \
            --outdir "$SEL_DIR" --threads "$(( JOBS * THREADS ))" "${host_args[@]}" \
            || die "target selection failed"
    fi
    MAP="${REF%.fasta}_mapping.tsv"
    if [ "$DEREP" = 1 ] && [ -s "$MAP" ]; then
        awk -F'\t' 'NR==FNR { if (FNR>1) twin[$1]=$2; next }
                    { if ($1 in twin) { print twin[$1]; printf "  %s -> %s (dereplicated twin)\n", $1, twin[$1] > "/dev/stderr" }
                      else print $1 }' "$MAP" "$SEL_DIR/targets.txt" | sort -u > "$SEL_DIR/targets.panel.txt"
    else
        sort -u "$SEL_DIR/targets.txt" > "$SEL_DIR/targets.panel.txt"
    fi
    TARGETS="$SEL_DIR/targets.panel.txt"
    if [ ! -s "$TARGETS" ]; then
        # A result, not a failure: TELSVirus reports no targets for this sample either.
        log "no virus passed selection (>80% breadth); nothing for RVHaplo to run"
        log "per-reference scores: $SEL_DIR/viral_targets.log"
        exit 0
    fi
    log "running $(wc -l < "$TARGETS") selected target(s)"
    # TELSVirus aligns to each target from non_host.fastq.gz (align_to_target_virus takes
    # non_host_reads), not from the reads it started with. Do the same, so the per-target BAMs
    # are what TELSVirus would hand RVHaplo. On apr03/bc01 that is 55,267 of 206,102 reads.
    if [ "$SKIP_HOST" = 0 ] && [ -s "$SEL_DIR/non_host.fastq.gz" ]; then
        READS="$SEL_DIR/non_host.fastq.gz"
        log "per-target alignment will use host-removed reads"
    fi
fi

ACC_LIST="$OUTDIR/panel/accessions.txt"
if [ -n "$TARGETS" ]; then
    [ -f "$TARGETS" ] || die "--targets file not found: $TARGETS"
    # Keep only targets that actually exist in the panel: a target list built against a
    # different panel would otherwise fail one accession at a time, deep into the run.
    grep -Fxf <(cut -f1 "$REF.fai") "$TARGETS" | sort -u > "$ACC_LIST"
    missing=$(( $(sort -u "$TARGETS" | wc -l) - $(wc -l < "$ACC_LIST") ))
    [ "$missing" -eq 0 ] || log "warning: $missing target(s) not present in the panel, skipped"
    [ -s "$ACC_LIST" ] || die "no targets from $TARGETS are present in $REF"
else
    cut -f1 "$REF.fai" > "$ACC_LIST"
fi
NREF=$(wc -l < "$ACC_LIST")
log "panel: $NREF reference(s)"

# Prioritise phase 2 by aligned depth, SHALLOWEST first among the references that have reads.
# An empty BAM still costs a full RVHaplo launch (~2s) and can only fail, and on this panel they
# outnumber the real references ~30:1, so alphabetical order buries every informative result
# behind tens of thousands of guaranteed failures. Ascending rather than descending for two
# reasons: it maximises how many references finish before a deadline, and it keeps the heaviest
# jobs from all being in flight at once (six 38k-read jobs is ~18GB, which swaps on 30GB).
# Flip `sort -k1,1n` to `-k1,1nr` if you would rather have the deepest references first.
if [ "$PHASE" != align ] && [ -d "$OUTDIR/bam" ]; then
    awk -v d="$OUTDIR/bam" '{n=0; f=d"/"$0".count"; if((getline l < f)>0) n=l+0; close(f); print n"\t"$0}' \
        "$ACC_LIST" | sort -k1,1n -s | cut -f2 > "$ACC_LIST.pri" \
        && mv "$ACC_LIST.pri" "$ACC_LIST"
    log "phase 2 queue ordered by aligned depth"
fi

# ---- RVHaplo ---------------------------------------------------------------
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
# --with-binom-guard fixes an upstream crash, it does not retune anything: scipy rejects n=0 in
# second_binomial, so a single column where every covering read carries a deletion relative to
# the reference kills the whole accession. Without it, 880 of 978 attempted accessions died here
# on apr03/bc01 -- 848 of them real PRRSV references at a median 18,430 reads. The c_more guard
# stays OFF, so an empty large-cluster bucket still surfaces as a failure.
python3 "$HERE/patch_rvhaplo.py" --rvhaplo-dir "$RVHAPLO_DIR" $PATCH_FLAGS \
    || die "could not patch RVHaplo -- refusing to run, results would be silently empty"

# ---- shared worker environment ---------------------------------------------
# RVHaplo's Python stages pull in numpy, whose OpenBLAS builds a pool sized to the whole machine
# in its library initialiser, before main() runs. Unset, that is 24 threads per job on top of the
# 4 this script asked for, so 6 jobs oversubscribe 24 cores several times over. RVHaplo barely
# calls BLAS, so the pool spins rather than works. Same root cause as
# TELSVirus/openblas_thread_investigation.txt.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PR_OUT="$OUTDIR" PR_PANEL="$REF" PR_READS="$(readlink -f "$READS")"
export PR_THREADS="$THREADS" PR_MIN_READS="$MIN_READS" PR_REF_LEN_LIMIT="$REF_LEN_LIMIT"
export PR_LAR_CLUSTER="$LAR_CLUSTER" PR_OVLAP_READ="$OVLAP_READ" PR_RVHAPLO_DIR="$RVHAPLO_DIR"
SELF="$HERE/$(basename "${BASH_SOURCE[0]}")"

count_done() { find "$1" -maxdepth 1 -name '*.done' -printf . 2>/dev/null | wc -c; }

# Accessions with no .done marker in $1, as a set difference. Testing each of 44k accessions
# with a subshell instead would fork 44k times on every invocation, which on a resume is most of
# the runtime before any work starts.
pending() {
    # Order-preserving set difference, done-set read from a file rather than piped into awk.
    # The obvious `awk 'NR==FNR{d[$0];next} !($0 in d)' done acc` is WRONG here: when the
    # done-set is empty awk never switches files, treats the accession list as the done-set, and
    # reports nothing pending -- so a FRESH run would silently do no work at all.
    local dl="$OUTDIR/panel/.done_$(basename "$1")"
    find "$1" -maxdepth 1 -name '*.done' -printf '%f\n' 2>/dev/null | sed 's/\.done$//' | sort > "$dl"
    if [ -s "$dl" ]; then grep -vxF -f "$dl" "$ACC_LIST"; else cat "$ACC_LIST"; fi
}

status() {
    local a r
    a=$(count_done "$OUTDIR/bam"); r=$(count_done "$OUTDIR/runs")
    echo "  phase 1 (align):   $a / $NREF"
    echo "  phase 2 (rvhaplo): $r / $NREF"
    if [ -d "$OUTDIR/runs" ]; then
        cat "$OUTDIR"/runs/*.status 2>/dev/null | cut -f1 | sort | uniq -c \
            | sed 's/^/    /' || true
    fi
}

# ---- phase 1: align --------------------------------------------------------
run_align() {
    local todo="$OUTDIR/panel/.todo_align"
    pending "$OUTDIR/bam" > "$todo"
    local n; n=$(wc -l < "$todo")
    log "phase 1: $((NREF - n)) already aligned, $n to do  (${JOBS}x${THREADS} threads)"
    [ "$n" -gt 0 ] || return 0
    tr '\n' '\0' < "$todo" | xargs -0 -P "$JOBS" -I{} "$SELF" --worker-align {}
    log "phase 1: $(count_done "$OUTDIR/bam") / $NREF aligned"
}

# ---- phase 2: rvhaplo ------------------------------------------------------
run_rvhaplo() {
    local a; a=$(count_done "$OUTDIR/bam")
    if [ "$a" -lt "$NREF" ]; then
        die "phase 2 needs every alignment first ($a / $NREF done). Run --phase align."
    fi
    local todo="$OUTDIR/panel/.todo_rvhaplo"
    pending "$OUTDIR/runs" > "$todo"
    local n; n=$(wc -l < "$todo")
    log "phase 2: $((NREF - n)) already run, $n to do  (${JOBS}x${THREADS} threads)"
    [ "$n" -gt 0 ] || return 0
    tr '\n' '\0' < "$todo" | xargs -0 -P "$JOBS" -I{} "$SELF" --worker-rvhaplo {}
    log "phase 2: $(count_done "$OUTDIR/runs") / $NREF run"
}

case "$PHASE" in
    status)  status ;;
    align)   run_align ;;
    rvhaplo) run_rvhaplo ;;
    all)     run_align; run_rvhaplo ;;
    *) die "--phase must be align, rvhaplo, all or status" ;;
esac

log "done"
status
exit 0
