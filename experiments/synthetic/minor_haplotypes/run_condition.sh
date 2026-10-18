#!/usr/bin/env bash
# =============================================================================
# One minor-haplotype condition: simulate, deduplicate, score.
#
#   run_condition.sh <haplotypes.fasta> <div label> <minor frac> <outroot> <seed> <cores>
#
# Simulation reuses the benchmark chain unchanged (datagen/run_pipeline.sh steps 6-10):
# make_fragments.py (RAmpSim itself, background sampler only, on the two RVHaplo haplotypes) -> assign_founders.py -> pcr_simulator.py (10 cycles, efficiency 0.9,
# error 1e-4) -> PBSIM3 errhmm ONT-HQ at 0.90/0.95/0.99 -> check_accuracy.py -> build_truth.py.
# Reads per library = 10 x fragments, the ratio of the held-out libraries (1M reads, 100k fragments).
#
# Duplo runs at the moderate setting with the same --config as run_full_1m.sh Step 2. The
# coordinate-based grouping is computed from a minimap2 map-ont alignment to the major haplotype
# (markdup.sh index/align), as in Supplementary Tables S20 and S24.
#
# Every product goes under <outroot>; nothing shared is written. A finished step is skipped on a
# rerun (its output exists), so a preempted job can be resubmitted.
# =============================================================================
set -euo pipefail
HAPS="$1"; DIV="$2"; FRAC="$3"; ROOT="$4"; SEED="$5"; CORES="$6"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SYN="$(dirname "$HERE")"; DG="$SYN/datagen"; REPO="$(cd "$SYN/../.." && pwd)"
N_FRAG="${N_FRAG:-20000}"; N_READS=$(( 10 * N_FRAG ))
PCT=$(python3 -c "print(f'{100*$FRAC:g}')")
COND="div${DIV}_minor${PCT}"
D="$ROOT/data/$COND"; RUN="$ROOT/runs/$COND"
mkdir -p "$D" "$RUN/reads"
[ -s "$RUN/summary.tsv" ] && { echo "$COND: already done"; exit 0; }
log() { echo "[$(date '+%F %T')] $COND: $*"; }

# ---- simulate ------------------------------------------------------------------------------
if [ ! -s "$D/founders.tsv" ]; then
    log "fragments + founders"
    python3 "$HERE/make_fragments.py" --haplotypes "$HAPS" --minor-frac "$FRAC" --n "$N_FRAG" \
        --out "$D/fragments.fa"
    python3 "$DG/assign_founders.py" --fragments "$D/fragments.fa" \
        --out-fasta "$D/founders.fa.tmp" --out-tsv "$D/founders.tsv.tmp"
    mv "$D/founders.fa.tmp" "$D/founders.fa"; mv "$D/founders.tsv.tmp" "$D/founders.tsv"
fi
if [ ! -s "$D/pcr_reads.fa" ]; then
    log "PCR ($N_READS reads)"
    python3 "$DG/pcr_simulator.py" --input "$D/founders.fa" --output "$D/pcr_reads.fa.tmp" \
        --num-cycles 10 --probability 0.9 --pcr-error-rate 1e-4 --num-reads "$N_READS" --seed "$SEED"
    mv "$D/pcr_reads.fa.tmp" "$D/pcr_reads.fa"
fi
MODEL="$CONDA_PREFIX/data/ERRHMM-ONT-HQ.model"
for acc in 0.90 0.95 0.99; do
    tag="acc$(echo "$acc" | tr -d '.')"; dir="$D/$tag"
    [ -s "$dir/truth.tsv" ] && [ -s "$dir/dedup.fq.gz" ] && continue
    log "PBSIM3 $tag"
    rm -rf "$dir"; mkdir -p "$dir"
    pbsim --strategy templ --method errhmm --errhmm "$MODEL" --template "$D/pcr_reads.fa" \
          --accuracy-mean "$acc" --seed "$SEED" --prefix "$dir/dedup" 2>&1 | tail -2
    for f in "$dir"/dedup*.fastq "$dir"/dedup*.fq; do [ -e "$f" ] && gzip -f "$f"; done
    for f in "$dir"/dedup*.maf; do [ -e "$f" ] && gzip -f "$f"; done
    fq=$(ls "$dir"/dedup*.f*q.gz | head -1); [ "$fq" = "$dir/dedup.fq.gz" ] || mv "$fq" "$dir/dedup.fq.gz"
    python3 "$DG/check_accuracy.py" --maf "$dir"/dedup*.maf.gz --target "$acc" --tol 0.02 \
        --label "$COND $tag" --out "$dir/realized_accuracy.tsv" || log "accuracy gate flagged $tag"
    python3 "$DG/build_truth.py" --maf "$dir"/dedup*.maf.gz --founders "$D/founders.tsv" \
        --out-truth "$dir/truth.tsv" --out-pcr "$dir/pcr.tsv"
done

# ---- deduplicate and score -----------------------------------------------------------------
cd "$REPO"
REF="$D/fragments.fa.ref.fa"
bash "$SYN/markdup.sh" - - "$REF" index
rm -f "$RUN/summary.tsv.part"
for tag in acc090 acc095 acc099; do
    mkdir -p "$RUN/reads/$tag"; ln -sf "$D/$tag/dedup.fq.gz" "$RUN/reads/$tag/dedup.fq.gz"
    CL="$RUN/duplo/$COND/${tag}_clusters.json"
    if [ ! -s "$CL" ]; then
        log "Duplo $tag"
        t0=$(date +%s)
        snakemake --profile workflow/profiles/local --cores "$CORES" --config \
            reads="$RUN/reads" output="$RUN/duplo/" run_id="$COND" \
            barcodes="$REPO/resources/test/RapidBarcode.fasta" crop_len=37 \
            length_tol=0.05 seq_jaccard_threshold=0.10 seq_edit_frac=0.30 endpoint_ani_threshold=0.70 \
            --nolock "$CL" "$RUN/duplo/$COND/${tag}_dedup.fastq.gz" > "$RUN/duplo_${tag}.log" 2>&1 || { log "Duplo $tag FAILED (see $RUN/duplo_${tag}.log)"; exit 1; }
        echo -e "$COND\t$tag\t$(( $(date +%s) - t0 ))" >> "$RUN/duplo_seconds.tsv"
    fi
    if [ ! -s "$RUN/coord/$tag.sorted.bam.bai" ]; then
        log "align $tag"; mkdir -p "$RUN/coord"
        THREADS="$CORES" bash "$SYN/markdup.sh" "$D/$tag/dedup.fq.gz" "$RUN/coord/$tag" "$REF" align
    fi
    # Allele-level inputs: the reads Picard keeps, and Duplo's output aligned like every read.
    [ -s "$RUN/coord/$tag.picard_dups.txt" ] || THREADS="$CORES" bash "$SYN/markdup.sh" - "$RUN/coord/$tag" "$REF" picard
    if [ ! -s "$RUN/duplo/$COND/${tag}_dedup.sorted.bam.bai" ]; then
        minimap2 -ax map-ont -t "$CORES" "$REF.map-ont.mmi" "$RUN/duplo/$COND/${tag}_dedup.fastq.gz" 2>/dev/null \
            | samtools sort -@ "$CORES" -o "$RUN/duplo/$COND/${tag}_dedup.sorted.bam" - \
            && samtools index "$RUN/duplo/$COND/${tag}_dedup.sorted.bam"
    fi
    for part in duplo coord; do
        inp=$([ $part = duplo ] && echo "$CL" || echo "$RUN/coord/$tag.sorted.bam")
        python3 "$HERE/score_minor.py" --truth "$D/$tag/truth.tsv" --snps "$D/fragments.fa.snps.tsv" \
            --partition "$part" --input "$inp" --label "$(printf '%s\t%s\t%s' "$DIV" "$FRAC" "$tag")" \
            --summary "$RUN/summary.tsv.part" --prefix "$RUN/$tag"
        outbam=$([ $part = duplo ] && echo "$RUN/duplo/$COND/${tag}_dedup.sorted.bam" || echo "$RUN/coord/$tag.picard.bam")
        python3 "$HERE/score_alleles.py" --truth "$D/$tag/truth.tsv" --snps "$D/fragments.fa.snps.tsv" \
            --input-bam "$RUN/coord/$tag.sorted.bam" --output-bam "$outbam" --partition "$part" \
            --label "$(printf '%s\t%s\t%s' "$DIV" "$FRAC" "$tag")" --summary "$RUN/summary.tsv.part"
    done
done
mv "$RUN/summary.tsv.part" "$RUN/summary.tsv"
log "done"
