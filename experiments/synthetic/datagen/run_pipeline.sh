#!/usr/bin/env bash
# =============================================================================
# rampsim-attempt-2: labeled synthetic dedup-benchmark pipeline.
#
# Implements dedup_benchmark_pipeline.md. The difference from the original
# run_rampsim_pipeline.sh is that this version PRESERVES PROVENANCE: a stable
# founder id is stamped onto every RAmpSim fragment (stage 2) and survives every
# downstream boundary, so a ground-truth table (read -> founder = duplicate
# family) is produced. Nothing in the original pipeline is modified; the existing
# Galton-Watson PCR simulator is reused UNCHANGED and merely fed founders.fa.
#
#   RAmpSim -> assign_founders.py -> pcr_simulator.py -> pbsim3 -> build_truth.py
#
# Stated deviation from the spec: the markdown's copy id `F{i}.C{k}` / emitted
# pcr.tsv are replaced by the PCR sim's native `F{i}_read{k}` ids, and pcr.tsv is
# derived in build_truth.py. The CORE INVARIANT (founder id survives end to end)
# is fully preserved -- that is what the benchmark depends on.
# =============================================================================
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TELS="$(cd "$SCRIPT_DIR/.." && pwd)"

# ----- Tool availability check -----
missing=()
for tool in minimap2 samtools pbsim python3; do
    command -v "$tool" >/dev/null 2>&1 || missing+=("$tool")
done
if (( ${#missing[@]} > 0 )); then
    echo "ERROR: missing tools: ${missing[*]}" >&2
    echo "  These live in the benchmark conda env. Activate it first:" >&2
    echo "      conda env create -f $TELS/environment.yaml   # first time" >&2
    echo "      conda activate ${CONDA_ENV:-duplo-bench}" >&2
    exit 1
fi

# ----- Inputs -----
# Nothing below is hard-coded to one machine: each path is an override with a discoverable
# default, so this runs from any checkout. REPO is the Duplo repo, WORKSPACE its parent -- the
# same sibling-directory convention run_full_1m.sh uses for its TELSVirus and TrieDedup clones.
REPO="$(cd "$SCRIPT_DIR/../../.." && pwd)"
WORKSPACE="$(dirname "$REPO")"

# RAmpSim is a Rust program, not a conda package. Use a sibling checkout if there is one,
# otherwise clone and build it -- same treatment as the other external tools.
RAMPSIM_DIR="${RAMPSIM_DIR:-$WORKSPACE/RAmpSim}"
RAMPSIM_URL="${RAMPSIM_URL:-https://github.com/az002/RAmpSim.git}"
RAMPSIM="${RAMPSIM:-$RAMPSIM_DIR/target/release/read_sim}"
if [[ ! -x "$RAMPSIM" ]]; then
    if command -v read_sim >/dev/null 2>&1; then
        RAMPSIM="$(command -v read_sim)"
    else
        if [[ ! -d "$RAMPSIM_DIR" ]]; then
            echo "RAmpSim not found -> cloning $RAMPSIM_URL to $RAMPSIM_DIR" >&2
            git clone --depth 1 "$RAMPSIM_URL" "$RAMPSIM_DIR" >&2 \
                || { echo "ERROR: RAmpSim clone failed. Set RAMPSIM=/path/to/read_sim." >&2; exit 1; }
        fi
        command -v cargo >/dev/null 2>&1 \
            || { echo "ERROR: cargo (Rust) is required to build RAmpSim, and it is not on PATH." >&2
                 echo "  Install Rust, or set RAMPSIM=/path/to/an/existing/read_sim." >&2; exit 1; }
        echo "building RAmpSim (cargo build --release) ..." >&2
        ( cd "$RAMPSIM_DIR" && cargo build --release ) >&2 \
            || { echo "ERROR: RAmpSim build failed in $RAMPSIM_DIR." >&2; exit 1; }
        RAMPSIM="$RAMPSIM_DIR/target/release/read_sim"
    fi
fi

# The probe/reference assets live in the TELSVirus tree, not in this repo. Default to the same
# sibling clone run_full_1m.sh uses; override with ASSETS=/path/to/TELSVirus.
ASSETS="${ASSETS:-${TELSVIRUS_REPO:-$WORKSPACE/TELSVirus-main}}"
[[ -d "$ASSETS/rampsim" ]] || for _c in "$WORKSPACE/TELSVirus" "$WORKSPACE/TELSVirus-main"; do
    [[ -d "$_c/rampsim" ]] && { ASSETS="$_c"; break; }
done

MKABUND="$ASSETS/rampsim/make_abundances.py"        # reused, unchanged
PCRSIM="$ASSETS/rampsim/pcr_simulator.py"           # reused, unchanged (the amplifier)
ASSIGN="$SCRIPT_DIR/assign_founders.py"             # new (stage 2)
BUILD_TRUTH="$SCRIPT_DIR/build_truth.py"            # new (stage 5)
MAKE_OBS="$SCRIPT_DIR/make_obs_family.py"           # new (stage 5, optional)
CHECK_ACC="$SCRIPT_DIR/check_accuracy.py"           # new (post-pbsim accuracy gate)

PROBES="${PROBES:-$ASSETS/rampsim/SHIC30_probes.fasta}"
VIRAL="${VIRAL:-$ASSETS/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta}"
HOST_GZ="${HOST_GZ:-$ASSETS/resources/downloaded_ref_files/Sus_Scrofa_ref_genome.fna.gz}"
STRAIN_DB="${STRAIN_DB:-$ASSETS/resources/test/strain_db.tsv}"

for f in "$RAMPSIM" "$MKABUND" "$PCRSIM" "$PROBES" "$VIRAL" "$HOST_GZ" "$STRAIN_DB"; do
    [[ -e "$f" ]] || { echo "ERROR: missing input: $f" >&2
                       echo "  Set ASSETS=/path/to/TELSVirus (currently '$ASSETS'), or point at" >&2
                       echo "  the individual file with PROBES=/VIRAL=/HOST_GZ=/STRAIN_DB=." >&2
                       exit 1; }
done

# ----- Outputs -----
OUT_BASE="${OUT_BASE:-$WORKSPACE/data/Synth_rampsim_v2}"
mkdir -p "$OUT_BASE"
THREADS="${THREADS:-8}"
SEED="${SEED:-42}"

# RAmpSim fragment sizing. dedup_benchmark_pipeline.md §6: do NOT leave the 8 kb
# default on small viral genomes -- it manufactures coordinate collisions via
# clamping. flen/genome_size is the deliberate knob for the unresolvable-collision
# floor. 700 keeps the floor low for multi-kb viral genomes.
FLEN=700
LOGNORM_SD=0.4
NFRAG=100000
SPLIT=0.7
TEMP=60.0

# ----- Step 1: decompress host -----
HOST="$OUT_BASE/host.fna"
[[ -f "$HOST" ]] || { echo "Decompressing host..."; gunzip -c "$HOST_GZ" > "$HOST"; }

# ----- Step 2: combined reference panel (viral + host) -----
COMBINED="$OUT_BASE/refs_combined.fa"
[[ -f "$COMBINED" ]] || cat "$VIRAL" "$HOST" > "$COMBINED"

# ----- Step 3: abundances + seqids (virus-level, log-skewed, host background) -----
python3 "$MKABUND" \
    --strain-db "$STRAIN_DB" \
    --viral-fasta "$VIRAL" \
    --host-fasta "$HOST_GZ" \
    --out-abundances "$OUT_BASE/abundances.txt" \
    --out-seqids "$OUT_BASE/seqids.txt" \
    --out-present-accessions "$OUT_BASE/present_accessions.txt" \
    --host-name "Sus scrofa" \
    --seed "$SEED"

# ----- Step 4: probe multiplicity (negative binomial / gamma-Poisson) -----
# Per-probe copy number is a COUNT, and overdispersed sequencing counts are
# canonically modeled as negative binomial (the gamma-Poisson mixture) -- the
# standard for capture/RNA-seq count data (edgeR: Robinson et al. 2010, Bioinf.
# 26:139-140; DESeq2: Love et al. 2014, Genome Biol. 15:550). This replaces the
# earlier Pareto draw, whose power-law form and [1,50] clamp were not supported
# for capture-coverage unevenness.
#
# Mechanistic reading: each probe has a latent capture efficiency lambda ~
# Gamma(shape=r, scale=mu/r); its realized copy number is Poisson(lambda). The
# Gamma spreads efficiency across probes (GC/Tm/hybridization variability); the
# Poisson is the sampling. Marginally this is NB(mean=mu, dispersion r), with
# variance mu + mu^2/r (smaller r => heavier tail). We model the OVERDISPERSED
# EXTRA copies and add the obligatory 1, so every probe has multiplicity >= 1 and
# no artificial upper clamp is needed (the NB tail is light enough on its own).
PROBES_FA="$PROBES" python3 - "$OUT_BASE/probe_mult.tsv" "$SEED" <<'EOF'
import os, sys
import numpy as np
out_path, seed = sys.argv[1], int(sys.argv[2])
MULT_MEAN = 1.5   # mean of the EXTRA copies beyond the obligatory 1
MULT_DISP = 0.4   # NB size r; smaller = more overdispersed / heavier tail
rng = np.random.default_rng(seed)
pids = []
with open(os.environ["PROBES_FA"]) as f:
    for line in f:
        if line.startswith(">"):
            pids.append(line[1:].strip().split()[0])
lam = rng.gamma(shape=MULT_DISP, scale=MULT_MEAN / MULT_DISP, size=len(pids))
mult = 1 + rng.poisson(lam)  # gamma-Poisson => negative binomial, floored at 1
with open(out_path, "w") as o:
    for pid, m in zip(pids, mult):
        o.write(f"{pid}\t{int(m)}\n")
print(f"probe_mult: {len(pids)} probes "
      f"(NB mean={1+MULT_MEAN:.2f}, max={int(mult.max())}, "
      f"share m==1: {100*np.mean(mult==1):.0f}%)")
EOF

# ----- Step 5: align probes to VIRAL refs only; keep primaries on present viruses -----
SAM="$OUT_BASE/probe_alignments.sam"
echo "Aligning probes to viral references..."
UNSORTED_SAM="${SAM%.sam}.unsorted.sam"
if ! minimap2 -a --MD --secondary=no -k 15 -w 10 -t "$THREADS" \
        "$VIRAL" "$PROBES" > "$UNSORTED_SAM" 2> "$OUT_BASE/minimap2.err"; then
    echo "ERROR: minimap2 failed; see $OUT_BASE/minimap2.err" >&2
    tail -20 "$OUT_BASE/minimap2.err" >&2
    exit 1
fi
SORTED_SAM="${SAM%.sam}.sorted.sam"
if ! samtools view -h -F 4 "$UNSORTED_SAM" \
        | samtools sort -@ "$THREADS" -o "$SORTED_SAM"; then
    echo "ERROR: samtools view/sort failed" >&2
    exit 1
fi
awk -F'\t' 'NR==FNR{keep[$1]=1; next} /^@/{print; next} ($3 in keep)' \
    "$OUT_BASE/present_accessions.txt" "$SORTED_SAM" > "$SAM"
rm -f "$UNSORTED_SAM" "$SORTED_SAM"
n_mapped=$(grep -vc '^@' "$SAM")
echo "  $n_mapped probe alignments on present viruses"
if (( n_mapped == 0 )); then
    echo "ERROR: no probe alignments on present viruses; RAmpSim has nothing to enrich." >&2
    exit 1
fi

# ----- Step 6: RAmpSim -> fragments.fa -----
FRAGS="$OUT_BASE/fragments.fa"
echo "Running RAmpSim..."
"$RAMPSIM" \
    --ref-path "$COMBINED" \
    --sam-path "$SAM" \
    --out-path "$FRAGS" \
    --abundances "$OUT_BASE/abundances.txt" \
    --seqids "$OUT_BASE/seqids.txt" \
    --mult-file "$OUT_BASE/probe_mult.tsv" \
    --temperature "$TEMP" \
    --nfrag "$NFRAG" \
    --split "$SPLIT" \
    --flen "$FLEN" \
    --lognorm-sd "$LOGNORM_SD" \
    --hits-path "$OUT_BASE/hits.txt"
n_frags=$(grep -c '^>' "$FRAGS")
echo "  RAmpSim wrote $n_frags fragments"

# ----- Step 7 (NEW): stamp stable founder ids; emit founders.tsv -----
FOUNDERS_FA="$OUT_BASE/founders.fa"
FOUNDERS_TSV="$OUT_BASE/founders.tsv"
python3 "$ASSIGN" \
    --fragments "$FRAGS" \
    --out-fasta "$FOUNDERS_FA" \
    --out-tsv "$FOUNDERS_TSV"
n_founders=$(grep -c '^>' "$FOUNDERS_FA")
if (( n_founders != n_frags )); then
    echo "ERROR: founder count ($n_founders) != fragment count ($n_frags)." >&2
    exit 1
fi
echo "  stamped $n_founders founders"

# ----- Step 8: PCR amplification (EXISTING Galton-Watson sim, fed founders.fa) -----
# Output read headers are >F{i}_read{k}: the founder id is the prefix and will
# survive into pbsim's MAF as the template name.
PCR_READS="$OUT_BASE/pcr_reads.fa"
NREADS=1000000
python3 "$PCRSIM" \
    --input "$FOUNDERS_FA" \
    --output "$PCR_READS" \
    --num-cycles 10 \
    --probability 0.9 \
    --pcr-error-rate 1e-4 \
    --num-reads "$NREADS" \
    --seed "$SEED"
echo "  PCR simulator wrote $(grep -c '^>' "$PCR_READS") reads"

# ----- Step 9: PBSIM3 over PCR products (one read per template), KEEP the MAF -----
# Use the ERROR-HMM method, not qshmm. The qshmm method derives errors from a
# quality-score model whose intrinsic accuracy caps ~0.95-0.97, so --accuracy-mean
# was silently ignored at the high end (0.99 realized ~0.95, indistinguishable
# from 0.95). errhmm honors --accuracy-mean across the achievable range. The error
# model defines the sub/ins/del composition, so --difference-ratio is dropped.
# NOTE: ERRHMM-ONT-HQ still tops out ~0.977 median; a target of 0.99 is physically
# unreachable and the accuracy gate below will flag it (lower the top of the sweep
# or accept the ceiling -- do not mislabel).
ERRHMM_MODEL="$CONDA_PREFIX/data/ERRHMM-ONT-HQ.model"
ACC_TOL=0.02          # accuracy gate: fail if realized median is >tol below target
ACCS=(0.90 0.95 0.99) # requested accuracy levels (dir names: acc090/acc095/acc099)
[[ -e "$ERRHMM_MODEL" ]] || { echo "ERROR: missing pbsim model: $ERRHMM_MODEL" >&2; exit 1; }
ACC_FAIL=0

for acc in "${ACCS[@]}"; do
    tag=$(echo "$acc" | tr -d '.')
    dir="$OUT_BASE/acc${tag}"
    mkdir -p "$dir"
    echo "PBSIM3 (errhmm) acc=${acc}..."
    pbsim --strategy templ --method errhmm \
          --errhmm "$ERRHMM_MODEL" \
          --template "$PCR_READS" \
          --accuracy-mean "$acc" \
          --seed "$SEED" \
          --prefix "$dir/dedup" 2>&1 | tail -3

    # ----- Step 9b (NEW): accuracy gate -- fail loudly if reads miss the target -----
    if ! python3 "$CHECK_ACC" \
            --maf "$dir"/dedup*.maf "$dir"/dedup*.maf.gz \
            --target "$acc" --tol "$ACC_TOL" --label "acc${tag}" \
            --out "$dir/realized_accuracy.tsv"; then
        ACC_FAIL=1
    fi

    # ----- Step 10 (NEW): build the ground-truth table for THIS accuracy level -----
    # pbsim restarts read ids (S_1, S_2, ...) per invocation, so build truth per dir.
    python3 "$BUILD_TRUTH" \
        --maf "$dir"/dedup*.maf "$dir"/dedup*.maf.gz \
        --founders "$FOUNDERS_TSV" \
        --out-truth "$dir/truth.tsv" \
        --out-pcr "$dir/pcr.tsv"

    # Optional second label: observational families + coincidental-collision floor.
    python3 "$MAKE_OBS" \
        --truth "$dir/truth.tsv" \
        --out "$dir/truth.with_obs.tsv" \
        --eps 25
done

echo
echo "Done. Outputs in $OUT_BASE"
echo "  founders:      $FOUNDERS_FA  /  $FOUNDERS_TSV"
echo "  PCR products:  $PCR_READS"
echo "  per-acc:       $OUT_BASE/acc{090,095,099}/{dedup*.fastq, truth.tsv, truth.with_obs.tsv, pcr.tsv}"
echo
echo "Provenance ground truth: truth.tsv column 'dup_family' (== founder_id)."
echo "Observational floor:     see make_obs_family stderr + 'obs_family' in truth.with_obs.tsv."
echo "Realized read accuracy:  $OUT_BASE/acc*/realized_accuracy.tsv"

if (( ACC_FAIL )); then
    # Red only on a terminal; plain text in redirected HPC logs.
    if [[ -t 2 ]]; then RED=$'\033[1;31m'; NC=$'\033[0m'; else RED=""; NC=""; fi
    {
        echo
        echo "${RED}WARNING: one or more accuracy levels did NOT match their target (see the"
        echo "         accuracy-gate banners above and acc*/realized_accuracy.tsv). The reads"
        echo "         are noisier than labeled; downstream dedup expectations may be wrong."
        echo "         Lower the target/model or re-tune thresholds to the realized accuracy.${NC}"
    } >&2
fi
