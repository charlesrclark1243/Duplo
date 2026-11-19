#!/bin/bash
#SBATCH --job-name=tune_baselines
#SBATCH --account=boucher
#SBATCH --qos=boucher
#SBATCH --partition=hpg-default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --tmp=60G
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Per-accuracy tuning of the fast reference-free baselines on development data
# (experiments/synthetic/TUNING_PLAN.md): CD-HIT-DUP -e {0..4}, Fastq-dupaway --compare-seq {tight, loose},
# BBTools Clumpify subs {0,1,2,3,4,6}, at each accuracy tier. Commands, IUPAC->N input normalisation and
# adapters are those of run_full_1m.sh Step 4; evaluated on the viral reads with tune_score.py
# (Clumpify: removed reads only, objective readwise F1).
# Output: results/tuning/s<seed>/baselines/<acc>_<tool>_<value>.tsv
#   sbatch slurm/synthetic/tune_baselines.sh 4242
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: sbatch slurm/synthetic/tune_baselines.sh <seed>}"
TH=${SLURM_CPUS_PER_TASK:-16}
LIB=${DEV_LIB:-$DATA_DIR/Synth_dev_s$SEED};  # DEV_LIB overrides, e.g. the seed-42 library $DATA_DIR/Synth_rampsim_v2
OUT=$DUPLO_REPO/results/tuning/s$SEED/baselines; mkdir -p "$OUT"
ADAPT=$SYN/baselines/adapters.py
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/tune_bl_$SEED; mkdir -p "$W"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
log "baselines s$SEED on $(hostname); plan md5 $(md5sum < "$SYN/TUNING_PLAN.md" | cut -c1-12)"
rc=0
score() {   # acc tool value prefix
    local acc=$1 tool=$2 val=$3 p=$4 cl=""
    [ -s "${p}_clusters.json" ] && cl="--clusters ${p}_clusters.json"
    python3 "$SYN/tune_score.py" --truth "$LIB/$acc/truth.tsv" --kind baseline --dups "${p}_dups.txt" $cl \
        --dataset "s$SEED" --accuracy "$acc" --tool "$tool" --params "$val" --out "$OUT/${acc}_${tool}_${val#*=}.tsv" \
        || { log "scoring $acc $tool $val FAILED"; rc=1; }
}
for acc in acc090 acc095 acc099; do
    FQ=$W/${acc}_norm.fastq
    zcat "$LIB/$acc/dedup.fq.gz" | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$FQ"
    for e in 0 1 2 3 4; do
        p=$W/${acc}_cdhitdup_e$e
        cd-hit-dup -i "$FQ" -o "$p.out.fq" -e "$e" > "$p.log" 2>&1 \
            && python3 "$ADAPT" --tool cdhitdup --reads "$FQ" --native "$p.out.fq.clstr" --out-prefix "$p" \
            && score "$acc" CD-HIT-DUP "e=$e" "$p" || { log "$acc cd-hit-dup -e $e FAILED"; rc=1; }
    done
    for m in tight loose; do
        p=$W/${acc}_dupaway_$m
        fastq-dupaway -i "$FQ" -o "$p.out.fq" --format fastq --compare-seq "$m" > "$p.log" 2>&1 \
            && python3 "$ADAPT" --tool dupaway --reads "$FQ" --survivors "$p.out.fq" --out-prefix "$p" \
            && score "$acc" Fastq-dupaway "compare=$m" "$p" || { log "$acc dupaway $m FAILED"; rc=1; }
    done
    for s in 0 1 2 3 4 6; do
        p=$W/${acc}_clumpify_s$s
        clumpify.sh -Xmx16g in="$FQ" out="$p.marked.fq" markduplicates=t subs="$s" threads="$TH" > "$p.log" 2>&1 \
            && python3 "$ADAPT" --tool clumpify --reads "$FQ" --marked "$p.marked.fq" --out-prefix "$p" \
            && score "$acc" Clumpify "subs=$s" "$p" || { log "$acc clumpify subs=$s FAILED"; rc=1; }
    done
    rm -f "$FQ" "$W"/${acc}_*.out.fq "$W"/${acc}_*.marked.fq
done
rm -rf "${W:?}"
log "exit $rc"
exit $rc
