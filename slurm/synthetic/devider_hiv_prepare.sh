#!/bin/bash
#SBATCH --job-name=synth_hiv7_prepare
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Seven-strain HIV validation (Results; Methods; Supplementary Tables S32-S33), step 1 of 3: the PCR
# libraries of one seed and each arm's input to RVHaplo. See experiments/synthetic/devider_hiv/README.md
# for the design. Needs $DATA_DIR/devider_hiv7/ from `benchmark.py init` (the seven genomes and the
# alignment reference) and RAmpSim ($RAMPSIM, default $WORKSPACE/RAmpSim/target/release/read_sim).
# For one seed: RAmpSim fragments (20,000 founders), the PCR simulator (10 cycles, efficiency 0.9,
# 200,000 reads), PBSIM3 at 90/95/99% accuracy, truth tables, strand mixing; then per library Duplo
# at the moderate setting, and Picard MarkDuplicates against OR483991.1 (its kept reads).
# Output: results/devider_hiv7/pcr_s<seed>/ and results/devider_hiv7/pcr_acc<acc>_s<seed>/.
#   sbatch --array=0-2 slurm/synthetic/devider_hiv_prepare.sh        # seeds 2026, 2027, 2028
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED=$((2026 + ${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-2}))
ROOT=$DUPLO_REPO/results/devider_hiv7
REF=$DATA_DIR/devider_hiv7/reference.fasta
HELPER=$SYN/devider_hiv/benchmark.py
T=${SLURM_CPUS_PER_TASK:-8}
[ -s "$REF" ] || die "missing $REF: run 'python $HELPER init' first"
activate "$BENCH_ENV"
log "prepare seed $SEED"
python "$HELPER" fragments --seed "$SEED"
D=$ROOT/pcr_s$SEED
if [ ! -s "$D/pcr_reads.fa" ]; then
    python "$SYN/datagen/pcr_simulator.py" --input "$D/founders.fa" --output "$D/pcr_reads.fa.tmp" \
        --num-cycles 10 --probability 0.9 --pcr-error-rate 1e-4 --num-reads 200000 --seed "$SEED"
    mv "$D/pcr_reads.fa.tmp" "$D/pcr_reads.fa"
fi
for pair in '090 0.90' '095 0.95' '099 0.99'; do
    read -r TAG ACC <<< "$pair"
    C=pcr_acc${TAG}_s${SEED}; R=$ROOT/$C; mkdir -p "$R"
    [ -f "$R/reads.complete" ] && continue
    TMP=$R/pbsim_${SLURM_JOB_ID:-local}; mkdir -p "$TMP"
    pbsim --strategy templ --method errhmm --errhmm "$CONDA_PREFIX/data/ERRHMM-ONT-HQ.model" \
        --template "$D/pcr_reads.fa" --accuracy-mean "$ACC" --seed "$SEED" --prefix "$TMP/reads" \
        > "$TMP/pbsim.log" 2>&1
    # PBSIM3 3.0.5 in template mode writes <prefix>.fq.gz and <prefix>.maf.gz; other builds write plain
    # .fastq/.maf. Accept either.
    mapfile -t FQS < <(find "$TMP" -maxdepth 1 \( -name '*.fastq' -o -name '*.fq' -o -name '*.fastq.gz' -o -name '*.fq.gz' \))
    [ "${#FQS[@]}" -eq 1 ] || die "expected one PBSIM FASTQ, found ${#FQS[@]}: ${FQS[*]:-none}"
    case "${FQS[0]}" in
        *.gz) [ "${FQS[0]}" = "$TMP/reads.fq.gz" ] || cp "${FQS[0]}" "$TMP/reads.fq.gz" ;;
        *)    gzip -c "${FQS[0]}" > "$TMP/reads.fq.gz" ;;
    esac
    python "$SYN/datagen/check_accuracy.py" --maf "$TMP/*.maf" "$TMP/*.maf.gz" --target "$ACC" --tol 0.02 \
        --label "$C" --out "$R/realized_accuracy.tsv"
    python "$SYN/datagen/build_truth.py" --maf "$TMP/*.maf" "$TMP/*.maf.gz" --founders "$D/founders.tsv" \
        --out-truth "$R/truth.tsv" --out-pcr "$R/pcr.tsv"
    python "$SYN/mix_strands.py" --in "$TMP/reads.fq.gz" --out "$R/reads.fq.gz.tmp" --seed "$SEED"
    mv "$R/reads.fq.gz.tmp" "$R/reads.fq.gz"
    gzip -t "$R/reads.fq.gz"
    touch "$R/reads.complete"
done
python "$HELPER" pcr_truth --seed "$SEED"
cd "$DUPLO_REPO"
for TAG in 090 095 099; do
    C=pcr_acc${TAG}_s${SEED}; R=$ROOT/$C
    [ -f "$R/preparation.complete" ] && continue
    mkdir -p "$R/input/sample" "$R/coord"
    ln -sfn "$R/reads.fq.gz" "$R/input/sample/reads.fq.gz"
    cp "$REF" "$R/coord/reference.fasta"        # a per-library copy, so indexes are not built concurrently
    activate "$DUPLO_ENV"
    snakemake --profile workflow/profiles/local --cores "$T" --config \
        reads="$R/input" output="$R/duplo/" run_id="$C" \
        barcodes="$DUPLO_REPO/resources/test/RapidBarcode.fasta" crop_len=37 \
        length_tol=0.05 seq_jaccard_threshold=0.10 seq_edit_frac=0.30 endpoint_ani_threshold=0.70 \
        --nolock "$R/duplo/$C/sample_clusters.json" "$R/duplo/$C/sample_dedup.fastq.gz" \
        > "$R/duplo.log" 2>&1 || die "Duplo $C failed (see $R/duplo.log)"
    activate "$BENCH_ENV"
    THREADS=$T MARKDUP_TOOLS=picard bash "$SYN/markdup.sh" "$R/reads.fq.gz" "$R/coord/sample" "$R/coord/reference.fasta" all
    seqkit grep -v -f "$R/coord/sample.picard_dups.txt" "$R/reads.fq.gz" -o "$R/picard_kept.tmp.fq.gz"
    mv "$R/picard_kept.tmp.fq.gz" "$R/picard_kept.fq.gz"
    gzip -t "$R/picard_kept.fq.gz" "$R/duplo/$C/sample_dedup.fastq.gz"
    sha256sum "$R/reads.fq.gz" "$R/picard_kept.fq.gz" "$R/duplo/$C/sample_dedup.fastq.gz" > "$R/read_inputs.sha256"
    touch "$R/preparation.complete"
done
log "seed $SEED prepared"
