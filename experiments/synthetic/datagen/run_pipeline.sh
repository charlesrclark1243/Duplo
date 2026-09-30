#!/usr/bin/env bash
# =============================================================================
# rampsim-attempt-2: labeled synthetic dedup-benchmark pipeline.
#
# Implements dedup_benchmark_pipeline.md. The difference from the original v1
# pipeline (TELSVirus-D2C) is that this version PRESERVES PROVENANCE: a stable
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
# REPO is the Duplo repo, WORKSPACE its parent -- the same sibling-directory convention
# run_full_1m.sh uses for its external clones.
REPO="$(cd "$SCRIPT_DIR/../../.." && pwd)"
WORKSPACE="$(dirname "$REPO")"

# CHECK_ONLY=1: verify tools, inputs and RAmpSim, write PROVENANCE.txt, then stop before any
# data is generated. Missing tools are then reported rather than fatal.
CHECK_ONLY="${CHECK_ONLY:-0}"

# ----- Tool availability check -----
missing=()
for tool in minimap2 samtools pbsim python3; do
    command -v "$tool" >/dev/null 2>&1 || missing+=("$tool")
done
if (( ${#missing[@]} > 0 )); then
    echo "ERROR: missing tools: ${missing[*]}" >&2
    echo "  They come from the benchmark conda env (pbsim is the 'pbsim3' package there):" >&2
    echo "      conda env create -f $REPO/experiments/synthetic/environment.yaml   # first time" >&2
    echo "      conda activate ${CONDA_ENV:-duplo-bench}" >&2
    [[ "$CHECK_ONLY" == 1 ]] || exit 1
fi

# ----- RAmpSim -----
# A Rust program, not a conda package. Use a sibling checkout if there is one, otherwise clone
# and build it. RAMPSIM_COMMIT is the upstream commit the archived library (Synth_rampsim_v2)
# was built from; a clone is checked out there, and an existing checkout is compared to it.
# NOTE: RAmpSim seeds its RNG from the OS (rand::rng(), no --seed flag), so fragment sampling
# is not reproducible run to run even at the pinned commit. Treat the archived library as the
# dataset; this pipeline regenerates one that is statistically, not bytewise, the same.
RAMPSIM_DIR="${RAMPSIM_DIR:-$WORKSPACE/RAmpSim}"
RAMPSIM_URL="${RAMPSIM_URL:-https://github.com/az002/RAmpSim.git}"
RAMPSIM_COMMIT="${RAMPSIM_COMMIT:-34545e1a8075c4d7c26fca7230f9b61b03ba5adc}"
RAMPSIM="${RAMPSIM:-$RAMPSIM_DIR/target/release/read_sim}"
if [[ ! -x "$RAMPSIM" ]]; then
    if command -v read_sim >/dev/null 2>&1; then
        RAMPSIM="$(command -v read_sim)"
    else
        if [[ ! -d "$RAMPSIM_DIR" ]]; then
            echo "RAmpSim not found -> cloning $RAMPSIM_URL to $RAMPSIM_DIR @ ${RAMPSIM_COMMIT:0:7}" >&2
            git clone "$RAMPSIM_URL" "$RAMPSIM_DIR" >&2 \
                && git -C "$RAMPSIM_DIR" checkout -q "$RAMPSIM_COMMIT" \
                || { echo "ERROR: RAmpSim clone/checkout failed. Set RAMPSIM=/path/to/read_sim." >&2; exit 1; }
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
RAMPSIM_HEAD="$(git -C "$(dirname "$(dirname "$(dirname "$RAMPSIM")")")" rev-parse HEAD 2>/dev/null || echo unknown)"
[[ "$RAMPSIM_HEAD" == "$RAMPSIM_COMMIT" ]] \
    || echo "WARNING: RAmpSim at $RAMPSIM is from commit ${RAMPSIM_HEAD:0:7}, not the pinned ${RAMPSIM_COMMIT:0:7}." >&2

# ----- Scripts (all in this directory) -----
MKABUND="$SCRIPT_DIR/make_abundances.py"            # abundance model (reused unchanged from TELSVirus)
PCRSIM="$SCRIPT_DIR/pcr_simulator.py"               # Galton-Watson PCR amplifier (reused unchanged)
ASSIGN="$SCRIPT_DIR/assign_founders.py"             # stage 2: stamp founder ids
BUILD_TRUTH="$SCRIPT_DIR/build_truth.py"            # stage 5: truth table from the pbsim MAF
MAKE_OBS="$SCRIPT_DIR/make_obs_family.py"           # stage 5, optional: observational families
CHECK_ACC="$SCRIPT_DIR/check_accuracy.py"           # post-pbsim accuracy gate

# ----- Inputs (all in inputs/, verified against inputs/MANIFEST.md5) -----
# Only the strain table is in git. The viral panel (160 MB) and the host genome (781 MB) are
# fetched by fetch_inputs.sh. The SHIC30 probe set is PROPRIETARY and never distributed: copy
# it into inputs/ yourself (gitignored) or point PROBES= at it. Every input, probes included,
# is still checked against the manifest, because a different file here silently changes what
# "the synthetic dataset" is.
INPUTS="${INPUTS:-$SCRIPT_DIR/inputs}"
PROBES="${PROBES:-$INPUTS/SHIC30_probes.fasta}"                                   # 19,136 x 120 bp baits (proprietary)
STRAIN_DB="${STRAIN_DB:-$INPUTS/strain_db.tsv}"                                   # accession -> virus/strain
VIRAL="${VIRAL:-$INPUTS/allvirusgenomes_poly-a_removed_hand_edit.fasta}"          # TELSVirus viral panel
HOST_GZ="${HOST_GZ:-$INPUTS/GCF_000003025.6_Sscrofa11.1_genomic.fna.gz}"          # Sus scrofa Sscrofa11.1 (NCBI RefSeq)

for f in "$RAMPSIM" "$MKABUND" "$PCRSIM" "$ASSIGN" "$BUILD_TRUTH" "$MAKE_OBS" "$CHECK_ACC" \
         "$PROBES" "$STRAIN_DB" "$VIRAL" "$HOST_GZ"; do
    [[ -e "$f" ]] || { echo "ERROR: missing input: $f" >&2
                       if [[ "$f" == "$PROBES" ]]; then
                           echo "  The SHIC30 probe set is proprietary and not distributed with this repo." >&2
                           echo "  Copy it to $INPUTS/SHIC30_probes.fasta, or set PROBES=/path/to/it." >&2
                       else
                           echo "  The viral panel and host genome are not in git:" >&2
                           echo "      bash $SCRIPT_DIR/fetch_inputs.sh" >&2
                           echo "  or point at a copy with VIRAL=/HOST_GZ=." >&2
                       fi
                       exit 1; }
done
if [[ "${SKIP_INPUT_CHECK:-0}" != 1 ]]; then
    echo "Verifying inputs against $INPUTS/MANIFEST.md5 ..."
    while read -r want name; do
        case "$name" in
            SHIC30_probes.fasta) f="$PROBES" ;;   strain_db.tsv)     f="$STRAIN_DB" ;;
            allvirusgenomes_*)   f="$VIRAL" ;;    GCF_000003025.6_*) f="$HOST_GZ" ;;
            *) continue ;;
        esac
        got="$(md5sum < "$f" | cut -d' ' -f1)"
        [[ "$got" == "$want" ]] || {
            echo "ERROR: $f" >&2
            echo "  md5 $got, expected $want ($name): not the file the archived library was built from." >&2
            echo "  Re-run fetch_inputs.sh, or SKIP_INPUT_CHECK=1 to generate from a different input on purpose." >&2
            exit 1; }
    done < "$INPUTS/MANIFEST.md5"
    echo "  inputs verified"
fi

# ----- Outputs -----
OUT_BASE="${OUT_BASE:-$WORKSPACE/data/Synth_rampsim_v2}"
# The default is the ARCHIVED library every benchmark, the ANI matrix and the gradient cells were
# built from, and RAmpSim is unseeded -- overwriting it cannot be undone. Refuse unless asked.
if [[ -e "$OUT_BASE/founders.fa" && "${FORCE:-0}" != 1 && "$CHECK_ONLY" != 1 ]]; then
    echo "ERROR: $OUT_BASE already holds a generated library (founders.fa)." >&2
    echo "  Set OUT_BASE=/new/dir to generate a new one, or FORCE=1 to overwrite it." >&2
    exit 1
fi
mkdir -p "$OUT_BASE"
THREADS="${THREADS:-8}"
SEED="${SEED:-42}"

# RAmpSim fragment sizing. dedup_benchmark_pipeline.md §6: do NOT leave the 8 kb
# default on small viral genomes -- it manufactures coordinate collisions via
# clamping. flen/genome_size is the deliberate knob for the unresolvable-collision
# floor. 700 keeps the floor low for multi-kb viral genomes.
FLEN=700
LOGNORM_SD=0.4
NFRAG="${NFRAG:-100000}"   # override only for a smoke test; the archived library used 100000
SPLIT=0.7
TEMP=60.0
NREADS="${NREADS:-1000000}"  # PCR products drawn across all founders (= reads per accuracy level)
ACCS=(0.90 0.95 0.99) # requested pbsim accuracy levels (dir names: acc090/acc095/acc099)

# ----- Provenance record: what produced this library -----
# Written before anything runs so a partial run is still attributable. Tool versions, the
# RAmpSim commit, input checksums and every simulation parameter, in one place.
{
    echo "generated:        $(date -Iseconds) on $(hostname)"
    echo "run_pipeline.sh:  Duplo $(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo '?') " \
         "$(git -C "$REPO" diff --quiet -- "$SCRIPT_DIR" 2>/dev/null && echo clean || echo '(datagen has uncommitted changes)')"
    echo "rampsim:          $RAMPSIM  commit ${RAMPSIM_HEAD}  (pinned ${RAMPSIM_COMMIT})"
    echo "                  NOTE: RAmpSim draws its RNG seed from the OS; fragment sampling is not reproducible."
    for t in minimap2 samtools; do
        printf "%-18s%s\n" "$t:" "$(command -v $t >/dev/null && $t --version 2>&1 | head -1 || echo MISSING)"
    done
    # pbsim has no --version flag; the conda package record carries it.
    _pb="$(ls "${CONDA_PREFIX:-/nonexistent}"/conda-meta/pbsim3-*.json 2>/dev/null | head -1)"
    printf "%-18s%s\n" "pbsim:" "$(command -v pbsim >/dev/null || echo MISSING)${_pb:+$(basename "$_pb" .json)}"
    printf "%-18s%s\n" "python:" "$(python3 -c 'import sys,numpy,Bio; print(f"{sys.version.split()[0]}  numpy {numpy.__version__}  biopython {Bio.__version__}")' 2>&1)"
    echo "seed:             $SEED   (make_abundances, probe multiplicity, pcr_simulator, pbsim)"
    echo "rampsim params:   flen=$FLEN lognorm_sd=$LOGNORM_SD nfrag=$NFRAG split=$SPLIT temperature=$TEMP"
    echo "probe mult:       1 + Poisson(Gamma(shape=0.4, scale=1.5/0.4))   (negative binomial, floored at 1)"
    echo "pcr:              num_cycles=10 probability=0.9 error_rate=1e-4 num_reads=$NREADS"
    echo "pbsim:            --strategy templ --method errhmm --errhmm ERRHMM-ONT-HQ.model  accuracy-mean: ${ACCS[*]}"
    echo "inputs (md5):"
    sed 's/^/                  /' "$INPUTS/MANIFEST.md5"
} > "$OUT_BASE/PROVENANCE.txt"
echo "Wrote $OUT_BASE/PROVENANCE.txt"
if [[ "$CHECK_ONLY" == 1 ]]; then
    cat "$OUT_BASE/PROVENANCE.txt"
    (( ${#missing[@]} > 0 )) && { echo "CHECK_ONLY: missing tools: ${missing[*]}" >&2; exit 1; }
    echo "CHECK_ONLY=1: all prerequisites present; not generating."; exit 0
fi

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
