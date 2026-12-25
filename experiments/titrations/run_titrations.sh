#!/usr/bin/env bash
# =============================================================================
# Serum titration experiment: on-target enrichment before and after dedup.
#
# Consolidates the TELSVirus host-removal / on-target stats rules into one CLI, so Duplo's
# workflow stays reference-free. It reads the intermediates a previous Duplo run already
# produced ({sample}_trimmed.fastq.gz and {sample}_dedup.fastq.gz), runs Picard and samtools
# over the same trimmed reads, and counts reads before and after deduplication -- total, host,
# and on-target -- for every titration point.
#
# The 13 rules this replaces (all inlined below, same commands):
#   pre-dedup : align_to_host_pre_dedup, host_sam_to_bam_pre_dedup, remove_host_dna_pre_dedup,
#               extract_non_host_reads_pre_dedup, align_to_viruses_for_stats_pre_dedup,
#               viruses_alignment_stats_pre_dedup, host_removal_stats_pre_dedup,
#               merge_viral_alignment_stats_pre_dedup
#   post-dedup: align_to_host, host_sam_to_bam, remove_host_dna, host_removal_stats,
#               on_target_stats
#
# Usage:
#   bash run_titrations.sh \
#       --duplo-dir results/apr15 [--duplo-dir results/apr07 ...] \
#       --host-genome /path/Sus_scrofa.fna.gz \
#       --viral-genomes /path/allvirusgenomes.fasta \
#       [--blat-stats apr15=/path/on_target_stats.tsv] \
#       [--outdir results/titrations] [--threads 16]
#
# Each --duplo-dir is ONE SAMPLE (a sequencing run); the samples inside it are that sample's
# titration points, ordered lexicographically on the x-axis.
# =============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"

DUPLO_DIRS=()
BLAT_STATS=()
HOST_GENOME=""
VIRAL_GENOMES=""
HOST_ORGANISM=""
EMAIL=""
STRAIN_DB=""
SFTCLP_CUTOFF="0.5"
THREADS="$(nproc 2>/dev/null || echo 8)"
OUTDIR="$REPO/results/titrations"
TOOLS="duplo,blat,picard,samtools,fastdup,seqkit,cdhitdup,dupaway,fastx,clumpify,triededup,pbmarkdup"

# Processing order, independent of the order given in --tools. Duplo first so the headline
# numbers land early; TELSVirus next as the direct comparator; then the coordinate-based
# markdup tools; then the rest. TrieDedup and pbmarkdup go last because they are the two that
# routinely run for hours, so a run that is interrupted still has everything else finished.
TOOL_ORDER="duplo blat picard samtools fastdup seqkit cdhitdup dupaway fastx clumpify triededup pbmarkdup"
EXCLUDE="${EXCLUDE:-}"
KEEP_INTERMEDIATES=0

# Reproduction of Table 2 / Figure 4 of the TELSVirus paper (see experiments/common/README.md). Off by default: it adds a
# second alignment pass per tool per titration point.
TARGET_STATS=0
TARGETS_PANEL=""                # defaults to --viral-genomes
TARGETS_DEFAULT_STRAIN=""
TARGETS_VIRUS=""
# Score every tool on the accession the PRE-DEDUP arm selected, per titration point. Without it
# each cell picks its own best-covered reference, and on a panel of near-identical genomes the
# top candidates are separated by hundredths of a coverage point while their mean depth differs
# several-fold -- so two arms get compared on different references and the depth ratio moves by
# ~4x. Set to "" to restore per-cell selection.
TARGETS_PIN_ARM="pre_dedup"
BLAT_READS=()

# Third-party baselines. adapters.py is shared with the synthetic benchmark -- it is the one
# place that knows each tool's output format, so the two experiments cannot disagree about
# what a given tool removed.
ADAPT="${ADAPT:-$REPO/experiments/synthetic/baselines/adapters.py}"
CDHIT_E="${CDHIT_E:-0}"                 # cd-hit-dup max mismatches (its own default)
CLUMPIFY_SUBS="${CLUMPIFY_SUBS:-2}"     # clumpify max substitutions (its own default)
CLUMPIFY_MEM="${CLUMPIFY_MEM:-16g}"
TRIEDEDUP_DIR="${TRIEDEDUP_DIR:-$(dirname "$REPO")/TrieDedup}"
TRIEDEDUP_URL="${TRIEDEDUP_URL:-https://github.com/lolrenceH/TrieDedup.git}"

usage() {
    sed -n '3,28p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    cat <<'EOF'

Options:
  --duplo-dir DIR         Results dir of a previous Duplo run = one sample. Repeatable.
                          Must contain {titration}_trimmed.fastq.gz and _dedup.fastq.gz.
  --host-genome FILE      Host reference FASTA (.fna/.fna.gz). Required unless
                          --host-organism is given.
  --viral-genomes FILE    Viral panel FASTA. Required.
  --host-organism NAME    Download the host reference from RefSeq instead of passing one
                          (e.g. "Sus Scrofa"); uses get_ref.py.
  --email ADDR            Contact address for the NCBI download. Only used with
                          --host-organism.
  --strain-db FILE        Accession->virus-name table. Only consumed by --target-stats; the
                          on-target chain itself does not use it.
  --blat-stats S=FILE     Precomputed TELSVirus-BLAT on_target_stats.tsv for sample S
                          (S = basename of its --duplo-dir). Repeatable.
  --blat-reads S=DIR      Directory of TELSVirus-deduplicated {titration}_dedup.fastq.gz for
                          sample S. Repeatable. Only needed for --target-stats: --blat-stats
                          supplies read counts, but genome fraction and depth need the reads.
  --target-stats          Also compute per-target genome fraction and mean depth for every
                          tool, reproducing Table 2 and the Figure 4 coverage profiles of the
                          TELSVirus paper. Requires --strain-db. Adds one alignment pass per
                          tool per titration point.
  --targets-panel FILE    Reference panel for --target-stats (default: --viral-genomes). The
                          paper aligned the dilution series to the full 58,221-accession NCBI
                          panel used for probe design, which is not necessarily the panel you
                          want for on-target counting -- hence the separate flag.
  --targets-default-strain NAME
                          Virus name for panel sequences absent from --strain-db. Needed for a
                          panel the strain db does not key on, e.g. the PRRSV-only reference
                          whose MVDL-PRRSv-* names appear in no strain db. See
                          experiments/common/README.md for why this changes the grouping.
  --targets-virus NAME    Follow this virus in the target table and coverage profiles
                          (substring match on the strain name, e.g. "reproductive and
                          respiratory"). Strongly recommended on a multi-virus panel: without
                          it the best-covered target is followed, which in a porcine sample can
                          be an incidental co-infection rather than the virus under study.
  --targets-pin-arm ARM   Score every tool on the accession ARM selected, per titration point
                          (default: pre_dedup). Without a pin each cell picks its own
                          best-covered reference, so two arms can be compared on different
                          genomes -- worth ~4x in the reported depth ratio on a panel of
                          near-identical references. Pass "" for the old per-cell behavior.
  --sftclp-cutoff F       Soft-clip fraction cutoff for on-target calling (default 0.5).
  --tools LIST            Comma list of tools to run (default: all).
  --exclude LIST          Skip these tools, e.g. --exclude triededup. Their EXISTING
                          on_target_<tool>.tsv tables are still merged into titrations.tsv,
                          so excluding a tool never drops results you already have.
  --threads N             Threads for minimap2/samtools (default: nproc).
  --outdir DIR            Output root (default: results/titrations).
  --keep-intermediates    Keep the per-titration SAM/BAM files (they are large).
  -h, --help              This message.
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --duplo-dir)         DUPLO_DIRS+=("$2"); shift 2 ;;
        --blat-stats)        BLAT_STATS+=("$2"); shift 2 ;;
        --host-genome)       HOST_GENOME="$2"; shift 2 ;;
        --viral-genomes)     VIRAL_GENOMES="$2"; shift 2 ;;
        --host-organism)     HOST_ORGANISM="$2"; shift 2 ;;
        --email)             EMAIL="$2"; shift 2 ;;
        --strain-db)         STRAIN_DB="$2"; shift 2 ;;
        --sftclp-cutoff)     SFTCLP_CUTOFF="$2"; shift 2 ;;
        --target-stats)      TARGET_STATS=1; shift ;;
        --targets-panel)     TARGETS_PANEL="$2"; shift 2 ;;
        --targets-default-strain) TARGETS_DEFAULT_STRAIN="$2"; shift 2 ;;
        --targets-virus)     TARGETS_VIRUS="$2"; shift 2 ;;
        --targets-pin-arm)   TARGETS_PIN_ARM="$2"; shift 2 ;;
        --blat-reads)        BLAT_READS+=("$2"); shift 2 ;;
        --tools)             TOOLS="$2"; shift 2 ;;
        --exclude)           EXCLUDE="${EXCLUDE:+$EXCLUDE,}$2"; shift 2 ;;
        --threads)           THREADS="$2"; shift 2 ;;
        --outdir)            OUTDIR="$2"; shift 2 ;;
        --keep-intermediates) KEEP_INTERMEDIATES=1; shift ;;
        -h|--help)           usage; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; usage >&2; exit 1 ;;
    esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
# want_tool <name> -- false when the tool is in --exclude
want_tool() { case ",$EXCLUDE," in *",$1,"*) return 1 ;; esac; return 0; }

[ ${#DUPLO_DIRS[@]} -gt 0 ] || die "at least one --duplo-dir is required"
[ -n "$VIRAL_GENOMES" ] || die "--viral-genomes is required"
[ -f "$VIRAL_GENOMES" ] || die "viral panel not found: $VIRAL_GENOMES"
if [ "$TARGET_STATS" = 1 ]; then
    [ -n "$STRAIN_DB" ] || die "--target-stats requires --strain-db"
    [ -f "$STRAIN_DB" ] || die "strain db not found: $STRAIN_DB"
    [ -n "$TARGETS_PANEL" ] || TARGETS_PANEL="$VIRAL_GENOMES"
    [ -f "$TARGETS_PANEL" ] || die "targets panel not found: $TARGETS_PANEL"
    VT="$REPO/experiments/common/viral_targets.sh"
    [ -x "$VT" ] || die "not executable: $VT"
elif [ -n "$STRAIN_DB" ]; then
    log "NOTE: --strain-db is only used by --target-stats, which is off (see --help)"
fi

mkdir -p "$OUTDIR"

# Host reference: either supplied, or fetched from RefSeq by organism name.
if [ -z "$HOST_GENOME" ]; then
    [ -n "$HOST_ORGANISM" ] || die "pass --host-genome, or --host-organism to download one"
    HOST_GENOME="$OUTDIR/$(echo "$HOST_ORGANISM" | tr ' ' '_')_ref_genome.fna.gz"
    if [ ! -f "$HOST_GENOME" ]; then
        log "downloading host reference for '$HOST_ORGANISM' -> $HOST_GENOME"
        python3 "$HERE/get_ref.py" --organism "$HOST_ORGANISM" --outfile "$HOST_GENOME" \
            || die "host reference download failed"
    fi
fi
[ -f "$HOST_GENOME" ] || die "host reference not found: $HOST_GENOME"

for t in minimap2 samtools bgzip python3; do
    command -v "$t" >/dev/null || die "$t not on PATH (conda activate duplo-bench)"
done
if [[ ",$TOOLS," == *",picard,"* ]] && ! command -v picard >/dev/null; then
    die "picard not on PATH but requested in --tools"
fi
if [[ ",$TOOLS," == *",fastdup,"* ]] && ! command -v "${FASTDUP_BIN:-fastdup}" >/dev/null; then
    die "fastdup not on PATH but requested in --tools"
fi

# Each requested baseline must be present BEFORE any alignment starts: a missing binary
# discovered on the last titration point would waste the whole run.
declare -A _BL_BIN=( [seqkit]=seqkit [cdhitdup]=cd-hit-dup [dupaway]=fastq-dupaway
                     [fastx]=fastx_collapser [clumpify]=clumpify.sh [pbmarkdup]=pbmarkdup )
for t in "${!_BL_BIN[@]}"; do
    if [[ ",$TOOLS," == *",$t,"* ]] && ! command -v "${_BL_BIN[$t]}" >/dev/null; then
        die "${_BL_BIN[$t]} not on PATH but '$t' requested in --tools
  update the env: conda env update -f $HERE/environment.yaml"
    fi
done
if [[ ",$TOOLS," == *",seqkit,"* ]] || [[ ",$TOOLS," == *",cdhitdup,"* ]] \
   || [[ ",$TOOLS," == *",dupaway,"* ]] || [[ ",$TOOLS," == *",fastx,"* ]] \
   || [[ ",$TOOLS," == *",clumpify,"* ]] || [[ ",$TOOLS," == *",pbmarkdup,"* ]] \
   || [[ ",$TOOLS," == *",triededup,"* ]]; then
    command -v seqkit >/dev/null || die "seqkit is required to filter survivor reads by ID"
    [ -f "$ADAPT" ] || die "adapters.py not found at $ADAPT (set ADAPT=...)"
fi
if [[ ",$TOOLS," == *",triededup,"* ]] && [ ! -d "$TRIEDEDUP_DIR" ]; then
    log "cloning TrieDedup -> $TRIEDEDUP_DIR"
    git clone --depth 1 "$TRIEDEDUP_URL" "$TRIEDEDUP_DIR" >/dev/null 2>&1 \
        || die "TrieDedup clone failed; drop 'triededup' from --tools or set TRIEDEDUP_DIR"
fi

# ---------------------------------------------------------------------------
# host_viral_chain <reads.fq.gz> <workdir> <titration> <tag>
#
# One titration point through host removal + viral alignment, producing the two idxstats
# files the stats merge consumes. `tag` is "_pre_dedup" for the pre-dedup pass and "" for a
# post-dedup pass; it is baked into the filenames because samtools_idxstats.py recovers the
# sample name by stripping exactly those suffixes.
#
# Commands are byte-for-byte the ones in the Snakemake rules they replace.
# ---------------------------------------------------------------------------
# target_stats <reads> <sample> <tool> <titration>
# Genome fraction and mean depth per panel accession, via the TELSVirus pipeline's own
# find_viral_targets step. Reproduces the TELSVirus paper's Table 2 (selected target) and, through the
# per-position depth track, its Figure 4 coverage profiles. Appends a row to the targets parts file so the
# tabulator and the profile plot can find the result.
target_stats() {
    local reads="$1" sample="$2" tool="$3" s="$4"
    local tdir="$OUTDIR/targets/$sample" pfx="${tool}_${s}"
    mkdir -p "$tdir"
    if [ ! -s "$tdir/${pfx}_selected_viral_targets.log" ]; then
        "$VT" --reads "$reads" \
              --viral-genomes "$TARGETS_PANEL" \
              --strain-db "$STRAIN_DB" \
              ${TARGETS_DEFAULT_STRAIN:+--default-strain "$TARGETS_DEFAULT_STRAIN"} \
              --outdir "$tdir" --prefix "$pfx" \
              --threads "$THREADS" --sftclp-cutoff "$SFTCLP_CUTOFF" \
              >> "$tdir/${pfx}_targets.log" 2>&1 \
            || { log "      $s: target stats FAILED ($tool) - see $tdir/${pfx}_targets.log"; \
                 return 1; }
    fi
    # Field 6 is the UNfiltered log. The table is built from it rather than from the >80%
    # selection so a dilution series keeps reporting once it drops below threshold -- otherwise
    # the tail of the series, which is the interesting part, is simply blank.
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$sample" "$tool" "$s" \
        "$tdir/${pfx}_selected_viral_targets.log" "$tdir/${pfx}_depth.tsv" \
        "$tdir/${pfx}_viral_targets.log" \
        >> "$TARGETS_PARTS"
    return 0
}

host_viral_chain() {
    local reads="$1" wd="$2" s="$3" tag="$4"
    local host_idx="$wd/${s}${tag}_remove_host_samtools.idxstats"
    local viral_idx="$wd/${s}${tag}_all_viruses_samtools.idxstats"
    [ -s "$host_idx" ] && [ -s "$viral_idx" ] && { log "      $s: cached"; return 0; }

    local sam="$wd/${s}${tag}_host.sam"
    local hbam="$wd/${s}${tag}_host_sorted.bam"
    local rbam="$wd/${s}${tag}_host_removed_sorted.bam"
    local nhfq="$wd/${s}${tag}_non_host.fastq.gz"
    local vsam="$wd/${s}${tag}_viruses.sam"
    local vbam="$wd/${s}${tag}_viruses_sorted.bam"
    local sftbam="$wd/${s}${tag}_viruses_sorted_sftclp.bam"

    # align_to_host / align_to_host_pre_dedup
    minimap2 --secondary=no -t "$THREADS" -o "$sam" -a "$HOST_GENOME" "$reads" || return 1
    # host_sam_to_bam / _pre_dedup
    samtools view -Sb "$sam" | samtools sort -@ "$THREADS" -o "$hbam" || return 1
    rm -f "$sam"
    # remove_host_dna / _pre_dedup
    samtools index "$hbam"
    samtools view -h -F 2048 -b "$hbam" | samtools idxstats - > "$host_idx" || return 1
    samtools view -h -f 4 -b "$hbam" -o "$rbam" || return 1
    rm -f "$hbam" "$hbam.bai"
    # extract_non_host_reads / _pre_dedup
    samtools fastq "$rbam" 2>/dev/null | bgzip -@ "$THREADS" -c > "$nhfq" || return 1
    [ "$KEEP_INTERMEDIATES" = "1" ] || rm -f "$rbam"
    # align_to_viruses_for_stats(_no_secondary|_pre_dedup)
    minimap2 --secondary=no --q-occ-frac 0 -f 0 -t "$THREADS" -o "$vsam" \
        -a "$VIRAL_GENOMES" "$nhfq" || return 1
    [ "$KEEP_INTERMEDIATES" = "1" ] || rm -f "$nhfq"
    # viruses_alignment_stats / _pre_dedup
    samtools view -h -F 2048 -Sb "$vsam" | samtools sort -@ "$THREADS" -o "$vbam" || return 1
    rm -f "$vsam"
    samtools index -@ "$THREADS" "$vbam"
    python3 "$HERE/sftclipper.py" --cutoff "$SFTCLP_CUTOFF" --bam "$vbam" --outfile "$sftbam" \
        || return 1
    samtools index -@ "$THREADS" "$sftbam"
    samtools idxstats "$sftbam" > "$viral_idx" || return 1
    rm -f "$vbam" "$vbam.bai"
    [ "$KEEP_INTERMEDIATES" = "1" ] || rm -f "$sftbam" "$sftbam.bai" "${sftbam%%.*}_REMOVED.bam"
    return 0
}

# ---------------------------------------------------------------------------
# markdup_fastq <trimmed.fq.gz> <workdir> <titration> <picard|samtools>
#
# Picard and samtools mark duplicates on an alignment; they do not emit reads. Align to the
# viral panel, mark, then drop the flagged (0x400) records and write the survivors back to
# FASTQ -- that file is this tool's equivalent of Duplo's {sample}_dedup.fastq.gz. Unmapped
# reads stay in the BAM and therefore in the output, so only duplicates are lost.
# ---------------------------------------------------------------------------
markdup_fastq() {
    local reads="$1" wd="$2" s="$3" tool="$4"
    local out="$wd/${s}_dedup.fastq.gz"
    [ -s "$out" ] && { echo "$out"; return 0; }

    local sorted="$wd/${s}.sorted.bam" marked="$wd/${s}.marked.bam"
    if [ ! -s "$sorted" ]; then
        # The @RG line is REQUIRED, not cosmetic: minimap2 emits none, and fastdup SEGFAULTS on
        # a BAM without one. Picard and samtools markdup are indifferent to it, so it is added
        # unconditionally rather than only on the fastdup path.
        minimap2 -ax map-ont -R "@RG\tID:${s}\tSM:${s}\tPL:ONT" \
            -t "$THREADS" "$VIRAL_GENOMES" "$reads" 2>/dev/null \
            | samtools sort -@ "$THREADS" -o "$sorted" - >/dev/null 2>&1 || return 1
        samtools index "$sorted" >/dev/null 2>&1
    fi
    case "$tool" in
        picard)
            # Nothing in this function may write to stdout: the caller captures it to get $out.
            picard MarkDuplicates I="$sorted" O="$marked" \
                M="$wd/${s}.picard_metrics.txt" >/dev/null 2>&1 || return 1
            ;;
        fastdup)
            # FastDup 1.0 can hang after marking, while writing the unmapped tail of a BAM (oral sample
            # SRR28475780: output complete up to the 8,894th unmapped read, then an endless
            # "write 0 reads to output" loop). A time limit turns such a hang into a FAILED sample.
            timeout "${FASTDUP_TIMEOUT:-3600}" "${FASTDUP_BIN:-fastdup}" --input "$sorted" --output "$marked" \
                --metrics "$wd/${s}.fastdup_metrics.txt" --num-threads "$THREADS" \
                >/dev/null 2>&1 || return 1
            ;;
        *)
            samtools markdup "$sorted" "$marked" >/dev/null 2>&1 || return 1
            ;;
    esac
    samtools view -h -F 0x400 -b "$marked" | samtools fastq - 2>/dev/null \
        | bgzip -@ "$THREADS" -c > "$out" || return 1
    [ "$KEEP_INTERMEDIATES" = "1" ] || rm -f "$marked"
    echo "$out"
}

# ---------------------------------------------------------------------------
# baseline_fastq <trimmed.fq.gz> <workdir> <titration> <tool> <shared_work_dir>
#
# The six third-party deduplicators, each reduced to the same artifact the other tools
# produce: a deduplicated FASTQ for the host/viral chain.
#
# Two properties are deliberate:
#
#  * The tool DECIDES on an IUPAC->N normalized copy (fastx_collapser aborts on any non-ACGTN
#    base), but the emitted FASTQ contains the ORIGINAL reads for the surviving IDs. Every
#    tool therefore feeds minimap2 byte-identical sequences and only the SUBSET differs, so a
#    curve can never move because of normalization.
#  * Survivors are derived from the tool's removal set via adapters.py rather than from the
#    tool's own output file, so tools that rewrite headers (fastx_collapser emits '>N-count')
#    or emit FASTA still yield a valid FASTQ.
#
# Nothing here may write to stdout: the caller captures it to get the output path.
# ---------------------------------------------------------------------------
baseline_fastq() {
    local reads="$1" wd="$2" s="$3" tool="$4" shared="$5"
    local out="$wd/${s}_dedup.fastq.gz"
    [ -s "$out" ] && { echo "$out"; return 0; }

    local log="$wd/${s}_${tool}.log"
    local fq="$shared/${s}_norm.fastq"

    # Normalized copy, built once per titration point and reused by all seven tools.
    if [ ! -s "$fq" ]; then
        zcat "$reads" | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$fq" || return 1
    fi

    local pfx="$wd/${s}_${tool}"
    case "$tool" in
        seqkit)
            seqkit rmdup -s -D "$wd/${s}_seqkit_dup.txt" -o /dev/null "$fq" >>"$log" 2>&1
            # seqkit writes no -D file when nothing is duplicated; that is a valid result.
            [ -f "$wd/${s}_seqkit_dup.txt" ] || : > "$wd/${s}_seqkit_dup.txt"
            python3 "$ADAPT" --tool seqkit --reads "$fq" \
                --native "$wd/${s}_seqkit_dup.txt" --out-prefix "$pfx" >>"$log" 2>&1 || return 1 ;;
        cdhitdup)
            cd-hit-dup -i "$fq" -o "$wd/${s}_cdhit.fq" -e "$CDHIT_E" >>"$log" 2>&1
            python3 "$ADAPT" --tool cdhitdup --reads "$fq" \
                --native "$wd/${s}_cdhit.fq.clstr" --out-prefix "$pfx" >>"$log" 2>&1 || return 1 ;;
        dupaway)
            fastq-dupaway -i "$fq" -o "$wd/${s}_dupaway.fq" --format fastq \
                --compare-seq tight >>"$log" 2>&1
            python3 "$ADAPT" --tool dupaway --reads "$fq" \
                --survivors "$wd/${s}_dupaway.fq" --out-prefix "$pfx" >>"$log" 2>&1 || return 1 ;;
        fastx)
            fastx_collapser -i "$fq" -o "$wd/${s}_fastx.fa" -Q33 >>"$log" 2>&1
            python3 "$ADAPT" --tool fastx --reads "$fq" \
                --survivors "$wd/${s}_fastx.fa" --out-prefix "$pfx" >>"$log" 2>&1 || return 1 ;;
        pbmarkdup)
            # Reference-free; names each duplicate's representative in the read header (du:Z:).
            # Documented for HiFi reads. Output extension must be .fq.gz (it may still write
            # uncompressed; the adapter sniffs the magic bytes).
            rm -f "$wd/${s}_pbmd.fq.gz"
            pbmarkdup "$fq" "$wd/${s}_pbmd.fq.gz" --clobber -j "$THREADS" >>"$log" 2>&1 \
                && [ -s "$wd/${s}_pbmd.fq.gz" ] || return 1
            python3 "$ADAPT" --tool pbmarkdup --reads "$fq" \
                --marked "$wd/${s}_pbmd.fq.gz" --out-prefix "$pfx" >>"$log" 2>&1 || return 1 ;;
        clumpify)
            clumpify.sh -Xmx"$CLUMPIFY_MEM" in="$fq" out="$wd/${s}_clumped.fq" \
                markduplicates=t subs="$CLUMPIFY_SUBS" threads="$THREADS" >>"$log" 2>&1
            python3 "$ADAPT" --tool clumpify --reads "$fq" \
                --marked "$wd/${s}_clumped.fq" --out-prefix "$pfx" >>"$log" 2>&1 || return 1 ;;
        triededup)
            # Whole file, 'cpp' implementation. Not binned: whether the trie can merge reads of
            # unequal length is undocumented, so binning cannot be justified as lossless. 'cpp'
            # because the Python trie recurses once per base and hits Python's 1000-frame limit.
            # The wrapper SKIPS and exits 0 if the output exists and is >=100 bytes, so remove it.
            [ -d "$TRIEDEDUP_DIR" ] || return 1
            rm -f "$wd/${s}_td.txt"
            ( cd "$TRIEDEDUP_DIR" && python3 TrieDedupWrapper.py cpp trie "$fq" \
                uniq2dup "$wd/${s}_td.txt" ) >>"$log" 2>&1 || return 1
            [ -s "$wd/${s}_td.txt" ] || return 1
            python3 "$ADAPT" --tool triededup --reads "$fq" \
                --native "$wd/${s}_td.txt" --out-prefix "$pfx" >>"$log" 2>&1 || return 1 ;;
        *) return 1 ;;
    esac

    # Emit the ORIGINAL reads for everything the tool did not remove.
    [ -s "${pfx}_dups.txt" ] || : > "${pfx}_dups.txt"
    seqkit grep -v -f "${pfx}_dups.txt" "$reads" 2>>"$log" \
        | bgzip -@ "$THREADS" -c > "$out" || return 1

    if [ "$KEEP_INTERMEDIATES" != "1" ]; then
        rm -f "$wd/${s}_seqkit_dup.txt" "$wd/${s}_cdhit.fq"* "$wd/${s}_dupaway.fq" \
              "$wd/${s}_fastx.fa" "$wd/${s}_clumped.fq" "$wd/${s}_td.txt"
    fi
    echo "$out"
}

# ---------------------------------------------------------------------------
IFS=',' read -ra TOOL_LIST <<< "$TOOLS"
MERGED="$OUTDIR/titrations.tsv"
# WORKER_SAMPLES (comma list of titration points; used for the oral FastDup arm): run only
# those points through the requested tools' per-point steps (deduplication, host/viral chain, target
# statistics), skip the pre-dedup phase and every shared table (parts files, per-replicate stats,
# metrics_long.tsv, titrations.tsv), and exit. Several workers can then share one --outdir; a normal run
# afterwards finds their per-point outputs cached and builds the tables.
WORKER_SAMPLES="${WORKER_SAMPLES:-}"
TARGETS_PARTS="$OUTDIR/targets.parts"
if [ -n "$WORKER_SAMPLES" ]; then
    TARGETS_PARTS="$(mktemp)"
else
    : > "$MERGED.parts"
    [ "$TARGET_STATS" = 1 ] && : > "$TARGETS_PARTS"
fi

# Long-form results, written a slice at a time. A (tool, replicate) slice is final the moment
# that tool finishes that replicate, so it is emitted there rather than at the end of the run --
# a run that is interrupted, or still hours from finishing, still has every completed slice on
# disk in its final form. Rows are keyed on (Sample, Titration, Tool) and a re-run replaces its
# own slice, so this is safe to resume into.
METRICS_TSV="$OUTDIR/metrics_long.tsv"

# emit_metrics <sample> <tool> [on_target_table]
# TARGET_STATS is 0/1, not empty/set, so it needs a real test -- ${TARGET_STATS:+...} would
# expand on the string "0" and pass a parts file that was never written.
emit_metrics() {
    local args=(--sample "$1" --tool "$2" --out-tsv "$METRICS_TSV")
    [ -n "${3:-}" ] && args+=(--on-target "$3")
    if [ "$TARGET_STATS" = 1 ]; then
        args+=(--targets-parts "$TARGETS_PARTS")
        [ -n "$TARGETS_PIN_ARM" ] && args+=(--pin-arm "$TARGETS_PIN_ARM")
        [ -n "$TARGETS_VIRUS" ]   && args+=(--virus "$TARGETS_VIRUS")
    fi
    python3 "$REPO/experiments/common/append_metrics.py" "${args[@]}" \
        || log "  metrics row append FAILED ($2/$1)"
}

# Phase 1 -- pre-dedup, once per replicate. It has to precede every tool because merge_stats
# folds its two tables into each tool's on_target table as the shared denominator columns.
SAMPLES=(); declare -A SAMPLE_DIR=(); declare -A SAMPLE_TITR=()
for ddir in "${DUPLO_DIRS[@]}"; do
    [ -d "$ddir" ] || { log "SKIP missing --duplo-dir $ddir"; continue; }
    sample="$(basename "${ddir%/}")"

    # Titration points = the samples of that Duplo run, lexicographic.
    mapfile -t TITR < <(find "$ddir" -maxdepth 1 -name '*_trimmed.fastq.gz' -printf '%f\n' \
                        | sed 's/_trimmed\.fastq\.gz$//' | sort)
    [ ${#TITR[@]} -gt 0 ] || { log "  no *_trimmed.fastq.gz in $ddir - skipping"; continue; }

    if [ -n "$WORKER_SAMPLES" ]; then
        KEEP=(); for s in "${TITR[@]}"; do case ",$WORKER_SAMPLES," in *",$s,"*) KEEP+=("$s") ;; esac; done
        TITR=("${KEEP[@]}")
        SAMPLES+=("$sample"); SAMPLE_DIR["$sample"]="$ddir"; SAMPLE_TITR["$sample"]="${TITR[*]}"
        log "=== [worker] $sample: ${TITR[*]}"
        continue
    fi
    SAMPLES+=("$sample"); SAMPLE_DIR["$sample"]="$ddir"; SAMPLE_TITR["$sample"]="${TITR[*]}"
    log "=== [pre-dedup] $sample  (${#TITR[@]} titration points: ${TITR[*]})"

    swd="$OUTDIR/$sample"; mkdir -p "$swd/pre_dedup"
    # Normalized copies, built once per titration point and shared by every baseline.
    mkdir -p "$swd/_baseline_shared"

    for s in "${TITR[@]}"; do
        log "    $s"
        host_viral_chain "$ddir/${s}_trimmed.fastq.gz" "$swd/pre_dedup" "$s" "_pre_dedup" \
            || log "      $s FAILED (pre-dedup)"
        [ "$TARGET_STATS" = 1 ] && \
            target_stats "$ddir/${s}_trimmed.fastq.gz" "$sample" "pre_dedup" "$s"
    done
    python3 "$HERE/samtools_idxstats.py" \
        -i "$swd"/pre_dedup/*_pre_dedup_remove_host_samtools.idxstats \
        -o "$swd/pre_dedup_host_removal_stats.tsv" 2>/dev/null \
        || log "  pre-dedup host stats merge FAILED"
    python3 "$HERE/samtools_idxstats.py" \
        -i "$swd"/pre_dedup/*_pre_dedup_all_viruses_samtools.idxstats \
        -o "$swd/pre_dedup_all_viruses_stats.tsv" 2>/dev/null \
        || log "  pre-dedup viral stats merge FAILED"
    # The baseline slice. No on_target table exists for it -- pre-dedup counts live in the
    # _PreDedup columns of every tool's table -- so this row carries the coverage metrics only.
    [ "$TARGET_STATS" = 1 ] && emit_metrics "$sample" "pre_dedup"
done
[ ${#SAMPLES[@]} -gt 0 ] || die "no usable --duplo-dir"

# Phase 2 -- tools outer, replicates inner: a tool finishes across every replicate and every
# titration point before the next one starts. That way an interrupted run leaves whole tools
# complete rather than every tool half-done, and the two slowest (TrieDedup, pbmarkdup) sit at
# the end where they cost the least. Order is TOOL_ORDER, not the order given in --tools.
for tool in $TOOL_ORDER; do
    case ",$TOOLS," in *",$tool,"*) ;; *) continue ;; esac
    if ! want_tool "$tool"; then
        log "### [$tool] SKIPPED (--exclude); its existing table is still merged"
        continue
    fi
    # TELSVirus deduplicates nothing here: like Duplo, its {titration}_dedup.fastq.gz already
    # exists (under --blat-reads), and from there it takes the same host/viral chain, on-target
    # merge and metrics as every other tool, so its counts are directly comparable.
    if [ "$tool" = "blat" ] && [ ${#BLAT_READS[@]} -eq 0 ]; then
        log "### [blat] no --blat-reads given - skipping"
        continue
    fi

    log "### tool: $tool"
    for sample in "${SAMPLES[@]}"; do
        ddir="${SAMPLE_DIR[$sample]}"; read -ra TITR <<< "${SAMPLE_TITR[$sample]}"
        swd="$OUTDIR/$sample"; twd="$swd/$tool"; BLSHARED="$swd/_baseline_shared"
        if [ "$tool" = "blat" ]; then
            rdir=""
            for spec in "${BLAT_READS[@]}"; do
                [ "${spec%%=*}" = "$sample" ] && rdir="${spec#*=}"
            done
            [ -n "$rdir" ] || { log "  [blat] no --blat-reads for $sample"; continue; }
            [ -d "$rdir" ] || { log "  [blat] dir not found: $rdir"; continue; }
        fi
        mkdir -p "$twd"
        log "  [$tool] $sample"
        for s in "${TITR[@]}"; do
            case "$tool" in
                duplo)
                    dfq="$ddir/${s}_dedup.fastq.gz"
                    [ -s "$dfq" ] || { log "    $s: no ${s}_dedup.fastq.gz - skipping"; continue; }
                    ;;
                blat)
                    dfq="$rdir/${s}_dedup.fastq.gz"
                    [ -s "$dfq" ] || { log "    $s: no ${s}_dedup.fastq.gz in $rdir - skipping"; continue; }
                    ;;
                picard|samtools|fastdup)
                    log "    $s: $tool markdup"
                    dfq="$(markdup_fastq "$ddir/${s}_trimmed.fastq.gz" "$twd" "$s" "$tool")" \
                        || { log "    $s: $tool markdup FAILED"; continue; }
                    ;;
                seqkit|cdhitdup|dupaway|fastx|clumpify|triededup|pbmarkdup)
                    log "    $s: $tool"
                    dfq="$(baseline_fastq "$ddir/${s}_trimmed.fastq.gz" "$twd" "$s" "$tool" "$BLSHARED")" \
                        || { log "    $s: $tool FAILED (see $twd/${s}_${tool}.log)"; continue; }
                    ;;
                *) log "    unknown tool '$tool'"; continue ;;
            esac
            log "    $s"
            host_viral_chain "$dfq" "$twd" "$s" "" || log "      $s FAILED ($tool)"
            [ "$TARGET_STATS" = 1 ] && target_stats "$dfq" "$sample" "$tool" "$s"
        done
        [ -n "$WORKER_SAMPLES" ] && continue      # worker: no shared tables
        python3 "$HERE/samtools_idxstats.py" -i "$twd"/*_remove_host_samtools.idxstats \
            -o "$swd/${tool}_host_removal_stats.tsv" 2>/dev/null \
            || { log "  $tool host stats merge FAILED ($sample)"; continue; }
        python3 "$HERE/samtools_idxstats.py" -i "$twd"/*_all_viruses_samtools.idxstats \
            -o "$swd/${tool}_all_viruses_stats.tsv" 2>/dev/null \
            || { log "  $tool viral stats merge FAILED ($sample)"; continue; }

        # on_target_stats: post-dedup counts plus the shared pre-dedup columns
        python3 "$HERE/merge_stats.py" \
            --host_stats "$swd/${tool}_host_removal_stats.tsv" \
            --viral_stats "$swd/${tool}_all_viruses_stats.tsv" \
            --host_stats_pre_dedup "$swd/pre_dedup_host_removal_stats.tsv" \
            --viral_stats_pre_dedup "$swd/pre_dedup_all_viruses_stats.tsv" \
            --outfile "$swd/on_target_${tool}.tsv" \
            && echo -e "${sample}\t${tool}\t${swd}/on_target_${tool}.tsv" >> "$MERGED.parts" \
            || log "  $tool on-target merge FAILED ($sample)"

        # This (tool, replicate) slice is now final: its reads are deduplicated, aligned, scored
        # and merged. Write its rows before starting the next replicate.
        emit_metrics "$sample" "$tool" "$swd/on_target_${tool}.tsv"
        log "  [$tool] $sample -> $METRICS_TSV"
    done
done

if [ -n "$WORKER_SAMPLES" ]; then
    rm -f "$TARGETS_PARTS"; log "worker done"; exit 0
fi

for sample in "${SAMPLES[@]}"; do
    swd="$OUTDIR/$sample"

    # ---- carry forward tools that did NOT run this time --------------------------------
    # The parts file is rebuilt from scratch on every invocation, so without this an --exclude
    # (or a narrowed --tools) would quietly delete that tool's rows from titrations.tsv. Its
    # on_target_<tool>.tsv is still on disk from the earlier run, so merge it back in. Only
    # tables absent from the parts file are added, so a tool that ran this time is never
    # duplicated by its own stale entry.
    for existing in "$swd"/on_target_*.tsv; do
        [ -e "$existing" ] || continue
        t="$(basename "$existing")"; t="${t#on_target_}"; t="${t%.tsv}"
        if ! grep -qP "^${sample}\t${t}\t" "$MERGED.parts" 2>/dev/null; then
            log "  [$t] not run this time - merging its existing table"
            echo -e "${sample}\t${t}\t${existing}" >> "$MERGED.parts"
        fi
    done

    # ---- TELSVirus-BLAT on-target counts: precomputed table supplied by the caller ----
    # Fallback for when TELSVirus's reads are not available here. A precomputed table was
    # measured against the panel of the run that produced it, so if --viral-genomes changed
    # since, it is no longer comparable with the other tools' freshly computed counts. When
    # --blat-reads produced an on_target_blat.tsv (this run or an earlier one), that table is
    # already in the parts file and wins, so the arm is never listed twice.
    for spec in ${BLAT_STATS[@]+"${BLAT_STATS[@]}"}; do
        key="${spec%%=*}"; path="${spec#*=}"
        [ "$key" = "$sample" ] || continue
        if grep -qP "^${sample}\tblat\t" "$MERGED.parts" 2>/dev/null; then
            log "  [blat] on_target_blat.tsv computed from --blat-reads - ignoring $path"
            continue
        fi
        if [ -f "$path" ]; then
            log "  [blat] using precomputed on-target table $path"
            echo -e "${sample}\tblat\t${path}" >> "$MERGED.parts"
        else
            log "  [blat] $path not found - skipping"
        fi
    done
done

# ---------------------------------------------------------------------------
log "merging + plotting"
python3 "$HERE/plot_titrations.py" \
    --parts "$MERGED.parts" \
    --out-tsv "$MERGED" \
    --out-png "$OUTDIR/titrations_on_target.png" \
    || die "plotting failed"

if [ "$TARGET_STATS" = 1 ] && [ -s "$TARGETS_PARTS" ]; then
    log "tabulating viral targets (Table 2 analogue)"
    # tabulate_targets.py takes arm/sample/path; here the arm is the tool and the sample is
    # "<replicate>/<titration>", so one table spans every tool and every dilution.
    awk -F'\t' 'BEGIN{OFS="\t"} {print $2, $1"/"$3, $6}' "$TARGETS_PARTS" \
        > "$OUTDIR/targets.tabparts"
    python3 "$REPO/experiments/common/tabulate_targets.py" \
        --parts "$OUTDIR/targets.tabparts" \
        ${TARGETS_VIRUS:+--virus "$TARGETS_VIRUS"} \
        ${TARGETS_PIN_ARM:+--pin-arm "$TARGETS_PIN_ARM"} \
        --out-tsv "$OUTDIR/viral_targets.tsv" \
        --out-table "$OUTDIR/viral_targets_table.txt" \
        || log "  target tabulation FAILED"

    log "plotting coverage profiles (Figure 4 analogue)"
    python3 "$HERE/plot_coverage_profiles.py" \
        --parts "$TARGETS_PARTS" \
        ${TARGETS_VIRUS:+--virus "$TARGETS_VIRUS"} \
        --out-png "$OUTDIR/titrations_coverage_profiles.png" \
        || log "  coverage profile plot FAILED"
fi

log "Done."
log "  per-tool tables : $OUTDIR/<sample>/on_target_<tool>.tsv"
log "  merged long form: $MERGED"
log "  figure          : $OUTDIR/titrations_on_target.png"
if [ "$TARGET_STATS" = 1 ]; then
    log "  target table    : $OUTDIR/viral_targets_table.txt (+ viral_targets.tsv)"
    log "  coverage profile: $OUTDIR/titrations_coverage_profiles.png"
fi
