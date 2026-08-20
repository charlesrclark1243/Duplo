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
TOOLS="duplo,picard,samtools"
KEEP_INTERMEDIATES=0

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
  --strain-db FILE        Accepted for parity with the TELSVirus config. NOT consumed by any
                          of the 13 rules above -- it drives strain-level breakdown, which is a
                          different rule set -- so passing it changes nothing here.
  --blat-stats S=FILE     Precomputed TELSVirus-BLAT on_target_stats.tsv for sample S
                          (S = basename of its --duplo-dir). Repeatable.
  --sftclp-cutoff F       Soft-clip fraction cutoff for on-target calling (default 0.5).
  --tools LIST            Comma list from duplo,picard,samtools (default: all three).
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
        --tools)             TOOLS="$2"; shift 2 ;;
        --threads)           THREADS="$2"; shift 2 ;;
        --outdir)            OUTDIR="$2"; shift 2 ;;
        --keep-intermediates) KEEP_INTERMEDIATES=1; shift ;;
        -h|--help)           usage; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; usage >&2; exit 1 ;;
    esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ ${#DUPLO_DIRS[@]} -gt 0 ] || die "at least one --duplo-dir is required"
[ -n "$VIRAL_GENOMES" ] || die "--viral-genomes is required"
[ -f "$VIRAL_GENOMES" ] || die "viral panel not found: $VIRAL_GENOMES"
[ -n "$STRAIN_DB" ] && log "NOTE: --strain-db is accepted but unused by this analysis (see --help)"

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
    command -v "$t" >/dev/null || die "$t not on PATH (conda activate duplo-titrations)"
done
if [[ ",$TOOLS," == *",picard,"* ]] && ! command -v picard >/dev/null; then
    die "picard not on PATH but requested in --tools"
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
        minimap2 -ax map-ont -t "$THREADS" "$VIRAL_GENOMES" "$reads" 2>/dev/null \
            | samtools sort -@ "$THREADS" -o "$sorted" - >/dev/null 2>&1 || return 1
        samtools index "$sorted" >/dev/null 2>&1
    fi
    if [ "$tool" = "picard" ]; then
        # Nothing in this function may write to stdout: the caller captures it to get $out.
        picard MarkDuplicates I="$sorted" O="$marked" \
            M="$wd/${s}.picard_metrics.txt" >/dev/null 2>&1 || return 1
    else
        samtools markdup "$sorted" "$marked" >/dev/null 2>&1 || return 1
    fi
    samtools view -h -F 0x400 -b "$marked" | samtools fastq - 2>/dev/null \
        | bgzip -@ "$THREADS" -c > "$out" || return 1
    [ "$KEEP_INTERMEDIATES" = "1" ] || rm -f "$marked"
    echo "$out"
}

# ---------------------------------------------------------------------------
IFS=',' read -ra TOOL_LIST <<< "$TOOLS"
MERGED="$OUTDIR/titrations.tsv"
: > "$MERGED.parts"

for ddir in "${DUPLO_DIRS[@]}"; do
    [ -d "$ddir" ] || { log "SKIP missing --duplo-dir $ddir"; continue; }
    sample="$(basename "${ddir%/}")"
    log "=== sample $sample  ($ddir)"

    # Titration points = the samples of that Duplo run, lexicographic.
    mapfile -t TITR < <(find "$ddir" -maxdepth 1 -name '*_trimmed.fastq.gz' -printf '%f\n' \
                        | sed 's/_trimmed\.fastq\.gz$//' | sort)
    [ ${#TITR[@]} -gt 0 ] || { log "  no *_trimmed.fastq.gz in $ddir - skipping"; continue; }
    log "  ${#TITR[@]} titration points: ${TITR[*]}"

    swd="$OUTDIR/$sample"; mkdir -p "$swd/pre_dedup"

    # ---- pre-dedup pass (the trimmed reads, before any deduplication) ----
    log "  [pre-dedup] host removal + viral alignment"
    for s in "${TITR[@]}"; do
        log "    $s"
        host_viral_chain "$ddir/${s}_trimmed.fastq.gz" "$swd/pre_dedup" "$s" "_pre_dedup" \
            || log "      $s FAILED (pre-dedup)"
    done
    python3 "$HERE/samtools_idxstats.py" \
        -i "$swd"/pre_dedup/*_pre_dedup_remove_host_samtools.idxstats \
        -o "$swd/pre_dedup_host_removal_stats.tsv" 2>/dev/null \
        || log "  pre-dedup host stats merge FAILED"
    python3 "$HERE/samtools_idxstats.py" \
        -i "$swd"/pre_dedup/*_pre_dedup_all_viruses_samtools.idxstats \
        -o "$swd/pre_dedup_all_viruses_stats.tsv" 2>/dev/null \
        || log "  pre-dedup viral stats merge FAILED"

    # ---- one post-dedup pass per tool ----
    for tool in "${TOOL_LIST[@]}"; do
        log "  [$tool] host removal + viral alignment"
        twd="$swd/$tool"; mkdir -p "$twd"
        for s in "${TITR[@]}"; do
            case "$tool" in
                duplo)
                    dfq="$ddir/${s}_dedup.fastq.gz"
                    [ -s "$dfq" ] || { log "    $s: no ${s}_dedup.fastq.gz - skipping"; continue; }
                    ;;
                picard|samtools)
                    log "    $s: $tool markdup"
                    dfq="$(markdup_fastq "$ddir/${s}_trimmed.fastq.gz" "$twd" "$s" "$tool")" \
                        || { log "    $s: $tool markdup FAILED"; continue; }
                    ;;
                *) log "    unknown tool '$tool'"; continue ;;
            esac
            log "    $s"
            host_viral_chain "$dfq" "$twd" "$s" "" || log "      $s FAILED ($tool)"
        done
        python3 "$HERE/samtools_idxstats.py" -i "$twd"/*_remove_host_samtools.idxstats \
            -o "$swd/${tool}_host_removal_stats.tsv" 2>/dev/null \
            || { log "  $tool host stats merge FAILED"; continue; }
        python3 "$HERE/samtools_idxstats.py" -i "$twd"/*_all_viruses_samtools.idxstats \
            -o "$swd/${tool}_all_viruses_stats.tsv" 2>/dev/null \
            || { log "  $tool viral stats merge FAILED"; continue; }

        # on_target_stats: post-dedup counts plus the shared pre-dedup columns
        python3 "$HERE/merge_stats.py" \
            --host_stats "$swd/${tool}_host_removal_stats.tsv" \
            --viral_stats "$swd/${tool}_all_viruses_stats.tsv" \
            --host_stats_pre_dedup "$swd/pre_dedup_host_removal_stats.tsv" \
            --viral_stats_pre_dedup "$swd/pre_dedup_all_viruses_stats.tsv" \
            --outfile "$swd/on_target_${tool}.tsv" \
            && echo -e "${sample}\t${tool}\t${swd}/on_target_${tool}.tsv" >> "$MERGED.parts" \
            || log "  $tool on-target merge FAILED"
    done

    # ---- TELSVirus-BLAT: precomputed stats supplied by the caller ----
    for spec in "${BLAT_STATS[@]}"; do
        key="${spec%%=*}"; path="${spec#*=}"
        if [ "$key" = "$sample" ]; then
            if [ -f "$path" ]; then
                log "  [blat] using precomputed $path"
                echo -e "${sample}\tblat\t${path}" >> "$MERGED.parts"
            else
                log "  [blat] $path not found - skipping"
            fi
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

log "Done."
log "  per-tool tables : $OUTDIR/<sample>/on_target_<tool>.tsv"
log "  merged long form: $MERGED"
log "  figure          : $OUTDIR/titrations_on_target.png"
