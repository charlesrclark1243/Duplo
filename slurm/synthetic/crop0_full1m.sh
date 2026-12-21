#!/bin/bash
#SBATCH --job-name=crop0_full1m
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=160gb
#SBATCH --tmp=150G
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Crop ablation on the main benchmark: Duplo alone on one held-out library (1M reads x 3
# accuracies) at the loose, moderate and strict settings of settings.tsv, exactly as Step 2 of
# run_full_1m.sh except crop_len=0 (needs the trimmer of commit 9dc995f). Libraries not in $DATA_DIR are
# extracted from $ARCHIVE_DIR to node-local disk. Duplo's intermediates stay on node-local disk; kept:
#   results/heldout/s<seed>/crop0/full_1m_duplo/fullbench_<setting>/<acc>_{clusters.json,trimmed.log,duplo.log}
#   results/heldout/s<seed>/crop0/full_1m/<setting>/SCORES.{tsv,txt}   (Duplo rows, score_full_1m.py)
# CROP0_OUT and SETTINGS (default "moderate loose strict") redirect the outputs and limit the settings.
#   sbatch slurm/synthetic/crop0_full1m.sh 2026      # also 2027, 2028
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
source "$SYN/settings.sh"
SEED="${1:?usage: sbatch slurm/synthetic/crop0_full1m.sh <seed>}"
T=${SLURM_CPUS_PER_TASK:-32}
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/crop0_full1m_s$SEED
OUT=${CROP0_OUT:-$(res "$SEED")/crop0}          # CROP0_OUT: write elsewhere (binary_check.sh)
ACCS=(acc090 acc095 acc099)
NOT_DUPLO=picard,samtools,fastdup,telsvirus,pbmarkdup,seqkit,cdhitdup,dupaway,fastx,clumpify,triededup
mkdir -p "$W" "$OUT"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
log "seed $SEED on $(hostname); Duplo $(git rev-parse --short HEAD) ($(git branch --show-current)); work $W"
LIB=$(lib "$SEED")
if [ ! -s "$LIB/acc090/dedup.fq.gz" ]; then
    A=${ARCHIVE_DIR:+$ARCHIVE_DIR/data/Synth_heldout_s$SEED.tar.gz}
    [ -n "$A" ] && [ -s "$A" ] || die "no library at $LIB (or set ARCHIVE_DIR to extract <ARCHIVE_DIR>/data/Synth_heldout_s$SEED.tar.gz)"
    log "extracting $A"
    tar -C "$W" -I pigz -xf "$A" || tar -C "$W" -xzf "$A" || die "extract failed"
    LIB=$W/Synth_heldout_s$SEED
fi
for acc in "${ACCS[@]}"; do
    [ -s "$LIB/$acc/dedup.fq.gz" ] && [ -s "$LIB/$acc/truth.tsv" ] || die "missing $LIB/$acc"
    mkdir -p "$W/reads/$acc"; ln -sf "$LIB/$acc/dedup.fq.gz" "$W/reads/$acc/dedup.fq.gz"
done
activate "$BENCH_ENV"
rc=0
for s in ${SETTINGS:-moderate loose strict}; do
    load_setting "$s" || die "unknown setting $s"
    RUN_ID=fullbench_$s; D=$W/duplo/$RUN_ID; K=$OUT/full_1m_duplo/$RUN_ID
    mkdir -p "$K" "$OUT/full_1m/$s"
    for acc in "${ACCS[@]}"; do
        log "Duplo $s $acc (crop_len=0 length_tol=$LENGTH_TOL jaccard=$SEQ_JACCARD seq_edit_frac=$SEQ_EDIT_FRAC endpoint_ani=$ENDPOINT_ANI)"
        t0=$(date +%s)
        snakemake --profile workflow/profiles/hpc --cores "$T" --config \
            reads="$W/reads" output="$W/duplo/" run_id="$RUN_ID" \
            barcodes="$DUPLO_REPO/resources/test/RapidBarcode.fasta" crop_len=0 \
            length_tol="$LENGTH_TOL" seq_jaccard_threshold="$SEQ_JACCARD" \
            seq_edit_frac="$SEQ_EDIT_FRAC" endpoint_ani_threshold="$ENDPOINT_ANI" \
            --nolock "$D/${acc}_clusters.json" > "$K/${acc}_duplo.log" 2>&1 \
            || { log "Duplo $s $acc FAILED (see $K/${acc}_duplo.log)"; rc=1; continue; }
        echo -e "$s\t$acc\t$(( $(date +%s) - t0 ))" >> "$K/duplo_seconds.tsv"
        grep -m1 -i 'crop' "$D/${acc}_trimmed.log" || true
        cp "$D/${acc}_clusters.json" "$D/${acc}_trimmed.log" "$K/" || { rc=1; log "copy back failed"; }
    done
    log "scoring $s"
    mkdir -p "$W/none"
    python3 "$SYN/score_full_1m.py" --dataset "$LIB" --markdup-dir "$W/none" --duplo-dir "$D" \
        --exclude "$NOT_DUPLO" --tsv "$OUT/full_1m/$s/SCORES.tsv" > "$OUT/full_1m/$s/SCORES.txt" 2>&1 \
        || { log "scoring $s FAILED"; rc=1; }
    cat "$OUT/full_1m/$s/SCORES.txt"
    rm -rf "${D:?}"
done
rm -rf "${W:?}"
log "exit $rc"
exit $rc
