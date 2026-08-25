#!/usr/bin/env bash
set -uo pipefail

# ----- Tool availability check -----
missing=()
for tool in minimap2 samtools pbsim; do
    command -v "$tool" >/dev/null 2>&1 || missing+=("$tool")
done
if (( ${#missing[@]} > 0 )); then
    echo "ERROR: missing tools: ${missing[*]}" >&2
    echo "  These live in the benchmark conda env. Activate it first:" >&2
    echo "      conda activate ${CONDA_ENV:-duplo-bench}" >&2
    exit 1
fi

# ----- Inputs -----
# Overridable with discoverable defaults; nothing is tied to one machine. See run_pipeline.sh,
# which is the current pipeline -- this script is its predecessor and shares the conventions.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$SCRIPT_DIR/../../.." && pwd)"
WORKSPACE="$(dirname "$REPO")"

# RAmpSim is a Rust program, not a conda package: use a sibling checkout, else clone and build.
RAMPSIM_DIR="${RAMPSIM_DIR:-$WORKSPACE/RAmpSim}"
RAMPSIM_URL="${RAMPSIM_URL:-https://github.com/az002/RAmpSim.git}"
RAMPSIM="${RAMPSIM:-$RAMPSIM_DIR/target/release/read_sim}"
if [[ ! -x "$RAMPSIM" ]]; then
    if command -v read_sim >/dev/null 2>&1; then
        RAMPSIM="$(command -v read_sim)"
    else
        [[ -d "$RAMPSIM_DIR" ]] || { echo "RAmpSim not found -> cloning $RAMPSIM_URL" >&2
            git clone --depth 1 "$RAMPSIM_URL" "$RAMPSIM_DIR" >&2 \
                || { echo "ERROR: RAmpSim clone failed. Set RAMPSIM=/path/to/read_sim." >&2; exit 1; }; }
        command -v cargo >/dev/null 2>&1 \
            || { echo "ERROR: cargo (Rust) is required to build RAmpSim and is not on PATH." >&2
                 echo "  Install Rust, or set RAMPSIM=/path/to/an/existing/read_sim." >&2; exit 1; }
        ( cd "$RAMPSIM_DIR" && cargo build --release ) >&2 \
            || { echo "ERROR: RAmpSim build failed in $RAMPSIM_DIR." >&2; exit 1; }
        RAMPSIM="$RAMPSIM_DIR/target/release/read_sim"
    fi
fi

# Probe/reference assets live in the TELSVirus tree, not in this repo.
ASSETS="${ASSETS:-${TELSVIRUS_REPO:-$WORKSPACE/TELSVirus-main}}"
[[ -d "$ASSETS/rampsim" ]] || for _c in "$WORKSPACE/TELSVirus" "$WORKSPACE/TELSVirus-main"; do
    [[ -d "$_c/rampsim" ]] && { ASSETS="$_c"; break; }
done
PROBES="${PROBES:-$ASSETS/rampsim/SHIC30_probes.fasta}"   # SHIC30 baits (19,136 x 120 bp)
VIRAL="${VIRAL:-$ASSETS/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta}"
HOST_GZ="${HOST_GZ:-$ASSETS/resources/downloaded_ref_files/Sus_Scrofa_ref_genome.fna.gz}"
for f in "$PROBES" "$VIRAL" "$HOST_GZ"; do
    [[ -e "$f" ]] || { echo "ERROR: missing input: $f" >&2
                       echo "  Set ASSETS=/path/to/TELSVirus (currently '$ASSETS')." >&2; exit 1; }
done

# ----- Outputs -----
OUT_BASE="${OUT_BASE:-$WORKSPACE/data/Synth_rampsim}"
mkdir -p "$OUT_BASE"
THREADS="${THREADS:-8}"

# Step 1: decompress host (RAmpSim/minimap2 want uncompressed)
HOST="$OUT_BASE/host.fna"
[[ -f "$HOST" ]] || { echo "Decompressing host..."; gunzip -c "$HOST_GZ" > "$HOST"; }

# Step 2: combine viral + host as the reference panel
COMBINED="$OUT_BASE/refs_combined.fa"
[[ -f "$COMBINED" ]] || cat "$VIRAL" "$HOST" > "$COMBINED"

# Step 3: build abundance + seqid files (virus-level, log-skewed, host background)
#   - abundance is set per VIRUS (accessions grouped via strain_db), not per accession
#   - most viruses are ABSENT (0); present ones are log-normal (bimodal presence)
#   - the Sus scrofa host dominates the background pool (off-target reads)
#   See rampsim/make_abundances.py for the model + tunables. --seed picks the sample.
STRAIN_DB=$TELS/resources/test/strain_db.tsv
python3 "$TELS/rampsim/make_abundances.py" \
    --strain-db "$STRAIN_DB" \
    --viral-fasta "$VIRAL" \
    --host-fasta "$HOST_GZ" \
    --out-abundances "$OUT_BASE/abundances.txt" \
    --out-seqids "$OUT_BASE/seqids.txt" \
    --out-present-accessions "$OUT_BASE/present_accessions.txt" \
    --host-name "Sus scrofa" \
    --seed 42

# Step 4: probe multiplicity for the capture baits (Pareto-like)
python3 - <<EOF
import random
random.seed(42)
n = 0
with open("$PROBES") as f, open("$OUT_BASE/probe_mult.tsv", "w") as o:
    for line in f:
        if line.startswith(">"):
            pid = line[1:].strip().split()[0]
            m = max(1, min(int(random.paretovariate(1.5)), 50))
            o.write(f"{pid}\t{m}\n")
            n += 1
print(f"probe_mult: {n} probes")
EOF

# Step 5: align capture probes to the VIRAL references only.
#   Capture probes target viruses; the host is off-target carryover, NOT probe-
#   enriched. Aligning to viral-only keeps host OUT of RAmpSim's on-target
#   (telseq) pool, so host appears only as background. Combined with abundances
#   that make host dominate the background pool, --split then maps directly to
#   the on-target:off-target (virus:host) ratio -- no host-weight tuning needed.
SAM="$OUT_BASE/probe_alignments.sam"
echo "Aligning probes to viral references..."
# 120 bp baits: standard k-mer anchors them.
# --MD: RAmpSim reconstructs the reference bases from the MD tag for its thermo
#       scoring (panics "NoSequence" without it).
# --secondary=no: emit only primary alignments. minimap2 writes SEQ=* on secondary
#       records, and RAmpSim panics iterating a record with no query sequence. One
#       primary hit per probe (its best viral target) is what we want anyway.
UNSORTED_SAM="${SAM%.sam}.unsorted.sam"
if ! minimap2 -a --MD --secondary=no -k 15 -w 10 -t $THREADS \
        "$VIRAL" "$PROBES" > "$UNSORTED_SAM" 2> "$OUT_BASE/minimap2.err"; then
    echo "ERROR: minimap2 failed; see $OUT_BASE/minimap2.err" >&2
    tail -20 "$OUT_BASE/minimap2.err" >&2
    exit 1
fi
# Drop unmapped (RAmpSim panics on them) and sort.
SORTED_SAM="${SAM%.sam}.sorted.sam"
if ! samtools view -h -F 4 "$UNSORTED_SAM" \
        | samtools sort -@ $THREADS -o "$SORTED_SAM"; then
    echo "ERROR: samtools view/sort failed" >&2
    exit 1
fi
# Keep only hits on PRESENT viruses. RAmpSim's telseq sampler builds a weighted
# index over a probe's hit scores (thermo * abundance); if a probe hits only
# ABSENT viruses (abundance 0) every weight is 0 and it panics. Absent viruses
# also shouldn't yield enriched fragments, so dropping their hits is correct.
awk -F'\t' 'NR==FNR{keep[$1]=1; next} /^@/{print; next} ($3 in keep)' \
    "$OUT_BASE/present_accessions.txt" "$SORTED_SAM" > "$SAM"
rm -f "$UNSORTED_SAM" "$SORTED_SAM"
n_mapped=$(grep -vc '^@' "$SAM")
echo "  $n_mapped probe alignments on present viruses"
if (( n_mapped == 0 )); then
    echo "ERROR: no probe alignments on present viruses; RAmpSim has nothing to enrich." >&2
    echo "  The present viruses for this seed may lack SHIC30 probe coverage. Try another" >&2
    echo "  --seed, raise --core-size/--tail-prob, or loosen minimap2 sensitivity (-k/-w)." >&2
    exit 1
fi

# Step 6: run RAmpSim
FRAGS="$OUT_BASE/fragments.fa"
echo "Running RAmpSim..."
"$RAMPSIM" \
    --ref-path "$COMBINED" \
    --sam-path "$SAM" \
    --out-path "$FRAGS" \
    --abundances "$OUT_BASE/abundances.txt" \
    --seqids "$OUT_BASE/seqids.txt" \
    --mult-file "$OUT_BASE/probe_mult.tsv" \
    --temperature 60.0 \
    --nfrag 100000 \
    --split 0.7 \
    --flen 700 \
    --lognorm-sd 0.4 \
    --hits-path "$OUT_BASE/hits.txt"
echo "  RAmpSim wrote $(grep -c '^>' "$FRAGS") fragments"

# Step 7: PCR amplification (Galton-Watson, lineage-faithful mutations).
#  RAmpSim fragments are the unique founder molecules. pcr_simulator.py amplifies
#  each founder and draws reads proportional to its amplified abundance, so reads
#  sharing a founder are true sequence-level PCR duplicates (with inherited,
#  genealogically-correlated PCR errors). The founder id is the dedup truth label.
PCR_READS="$OUT_BASE/pcr_reads.fa"
NREADS=1000000   # total reads drawn across all founders (tune for desired depth)
python3 "$TELS/rampsim/pcr_simulator.py" \
    --input "$FRAGS" \
    --output "$PCR_READS" \
    --num-cycles 10 \
    --probability 0.9 \
    --pcr-error-rate 1e-4 \
    --num-reads $NREADS \
    --seed 42
echo "  PCR simulator wrote $(grep -c '^>' "$PCR_READS") reads"

# Step 8: PBSIM3 over PCR products → noisy ONT reads (one read per template, in order)
for acc in 0.90 0.95 0.99; do
    tag=$(echo $acc | tr -d '.')
    mkdir -p "$OUT_BASE/acc${tag}"
    echo "PBSIM3 acc=${acc}..."
    pbsim --strategy templ --method qshmm \
          --qshmm $CONDA_PREFIX/data/QSHMM-ONT-HQ.model \
          --template "$PCR_READS" \
          --accuracy-mean $acc \
          --difference-ratio 39:24:36 \
          --seed 42 \
          --prefix "$OUT_BASE/acc${tag}/dedup" 2>&1 | tail -3
done

# NOTE: no ground-truth file is generated. Duplicates are defined operationally
# (downstream) as reads that align to ~the same start/end coordinates with high
# sequence similarity, so the founder->read mapping is not needed here.

echo
echo "Done. Outputs in $OUT_BASE"
echo "  fragments:     $FRAGS"
echo "  PCR products:  $PCR_READS"
echo "  per-acc reads: $OUT_BASE/acc{090,095,099}/dedup*.fq.gz"
