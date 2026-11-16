#!/bin/bash
#SBATCH --job-name=crop0_gradient
#SBATCH --account=boucher
#SBATCH --qos=boucher-b
#SBATCH --partition=hpg-default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128gb
#SBATCH --tmp=100G
#SBATCH --time=4-00:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Crop ablation on the parent-similarity gradient: Duplo alone on every cell of one gradient
# (chain = gradient.sh, Figure 3; chain_ext = gradient_ext.sh, the extension to mean + 7 sd), every
# accuracy, at the loose, moderate and strict settings, with each cell's own Duplo config
# (configs/<setting>/sweep_<label>_<acc>.yaml, run as run_batches.py runs it) and crop_len=0 the only
# change. The cells are read from $DATA_DIR, or extracted from $ARCHIVE_DIR to node-local disk; the published Duplo
# outputs in results/rampsim_synth/ are not touched. Scored with score_gradient.py against the
# same cells. Kept:
#   results/heldout/s2026/crop0/<gradient>/sweep_<setting>_<label>/<acc>_{clusters.json,dup_reads.fastq.gz,trimmed.log}
#   results/heldout/s2026/crop0/<gradient>/gradient_scores_<setting>_crop0.tsv  (Duplo rows, plus the other tools' archived rows)
#   sbatch slurm/synthetic/crop0_gradient.sh chain        # also chain_ext
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
G="${1:?usage: sbatch slurm/synthetic/crop0_gradient.sh chain|chain_ext}"
case "$G" in chain) NAME=gradient ;; chain_ext) NAME=gradient_ext ;; *) die "unknown gradient $G" ;; esac
T=${SLURM_CPUS_PER_TASK:-32}; PER=8; PAR=$(( T / PER )); [ "$PAR" -ge 1 ] || PAR=1
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/crop0_$G
OUT=$(res 2026)/crop0/$NAME
mkdir -p "$W" "$OUT"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
log "$G on $(hostname); Duplo $(git rev-parse --short HEAD) ($(git branch --show-current)); $PAR runs x $PER cores; work $W"
CH=$DATA_DIR/Synth_heldout_s2026_$G
if [ ! -d "$CH/configs" ]; then
    A=${ARCHIVE_DIR:+$ARCHIVE_DIR/data/Synth_heldout_s2026_$G.tar.gz}
    [ -n "$A" ] && [ -s "$A" ] || die "no cells at $CH (or set ARCHIVE_DIR to extract <ARCHIVE_DIR>/data/Synth_heldout_s2026_$G.tar.gz)"
    tar -C "$W" -I pigz -xf "$A" || tar -C "$W" -xzf "$A" || die "extract failed"
    CH=$W/Synth_heldout_s2026_$G
fi
activate "$BENCH_ENV"

run_one() {   # <config yaml> : one cell x accuracy x setting
    local y=$1 b s lbl acc rid d k
    b=$(basename "$y" .yaml); s=$(basename "$(dirname "$y")")
    acc=${b##*_}; lbl=${b#sweep_}; lbl=${lbl%_*}; rid=sweep_${s}_${lbl}
    d=$W/duplo/$rid; k=$OUT/$rid; mkdir -p "$k"
    if snakemake --configfile "$y" --cores "$PER" --config crop_len=0 output="$W/duplo/" \
           reads="$CH/$lbl/reads" run_id="$rid" --nolock \
           "$d/${acc}_clusters.json" "$d/${acc}_dup_reads.fastq.gz" > "$k/${acc}_duplo.log" 2>&1 \
       && cp "$d/${acc}_clusters.json" "$d/${acc}_dup_reads.fastq.gz" "$d/${acc}_trimmed.log" "$k/"; then
        echo "ok $rid $acc"
    else
        echo "FAILED $rid $acc"
    fi
}
export -f run_one log; export W CH OUT PER

rc=0
for s in moderate loose strict; do
    mapfile -t Y < <(ls "$CH/configs/$s"/sweep_ch_*_acc0??.yaml)
    log "$s: ${#Y[@]} Duplo runs"
    printf '%s\n' "${Y[@]}" | xargs -P "$PAR" -I{} bash -c 'run_one "$@"' _ {} > "$OUT/runs_$s.txt"
    log "$s: $(grep -c '^ok' "$OUT/runs_$s.txt") ok, $(grep -c '^FAILED' "$OUT/runs_$s.txt") failed"
    grep -q '^FAILED' "$OUT/runs_$s.txt" && rc=1
    F=$W/fakerepo_$s; mkdir -p "$F/results" "$W/noblat"; ln -sfn "$W/duplo" "$F/results/rampsim_synth"
    python3 "$SYN/score_gradient.py" --out-root "$CH" --repo "$F" --blat-results "$W/noblat" --setting "$s" \
        --out "$OUT/gradient_scores_${s}_crop0.tsv" > "$OUT/score_${s}.log" 2>&1 || { log "scoring $s FAILED"; rc=1; }
done
grep -h -m1 -i 'crop' "$OUT"/sweep_moderate_*/acc090_trimmed.log | sort | uniq -c
rm -rf "${W:?}"
log "exit $rc"
exit $rc
