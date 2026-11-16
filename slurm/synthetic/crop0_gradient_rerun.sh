#!/bin/bash
#SBATCH --job-name=crop0_gradient_rerun
#SBATCH --account=boucher
#SBATCH --qos=boucher-b
#SBATCH --partition=hpg-default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64gb
#SBATCH --tmp=100G
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Reruns only the FAILED runs of crop0_gradient.sh (results/heldout/s2026/crop0/<gradient>/runs_<setting>.txt),
# one at a time, then rescores each setting that had a failure. crop0_gradient.sh runs 4 Duplo runs at once,
# and the accuracies of one cell share <output>/<run_id>/snakemake_logs/, so one run's log_cleanup.sh can
# delete a file another run is about to remove ("rm: cannot remove ... No such file or directory"), failing
# it after its outputs were written (2026-11-10: 6 of 1,233 runs on chain, 5 of 531 on chain_ext).
# Each run is the same command as crop0_gradient.sh's run_one, with the same 8 cores per run. Scoring is the
# same score_gradient.py call, reading Duplo's outputs from the kept copies in the gradient's result folder.
# The previous score tables are kept as gradient_scores_<setting>_crop0.before_rerun.tsv.
#   sbatch slurm/synthetic/crop0_gradient_rerun.sh chain chain_ext
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
[ $# -ge 1 ] || die "usage: sbatch slurm/synthetic/crop0_gradient_rerun.sh chain|chain_ext ..."
PER=8
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
log "on $(hostname); Duplo $(git rev-parse --short HEAD) ($(git branch --show-current))"
rc=0
for G in "$@"; do
    case "$G" in chain) NAME=gradient ;; chain_ext) NAME=gradient_ext ;; *) die "unknown gradient $G" ;; esac
    W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/crop0_rerun_$G
    OUT=$(res 2026)/crop0/$NAME
    [ -d "$OUT" ] || die "no $OUT"
    mkdir -p "$W"
    CH=$DATA_DIR/Synth_heldout_s2026_$G
    if [ ! -d "$CH/configs" ]; then
        A=${ARCHIVE_DIR:+$ARCHIVE_DIR/data/Synth_heldout_s2026_$G.tar.gz}
        [ -n "$A" ] && [ -s "$A" ] || die "no cells at $CH (or set ARCHIVE_DIR)"
        tar -C "$W" -I pigz -xf "$A" || tar -C "$W" -xzf "$A" || die "extract failed"
        CH=$W/Synth_heldout_s2026_$G
    fi
    for s in moderate loose strict; do
        R=$OUT/runs_$s.txt
        mapfile -t F < <(grep '^FAILED ' "$R")
        [ "${#F[@]}" -gt 0 ] || { log "$G $s: no failed runs"; continue; }
        log "$G $s: rerunning ${#F[@]} failed runs"
        for line in "${F[@]}"; do
            read -r _ rid acc <<<"$line"
            lbl=${rid#sweep_${s}_}
            y=$CH/configs/$s/sweep_${lbl}_${acc}.yaml
            d=$W/duplo/$rid; k=$OUT/$rid; mkdir -p "$k"
            [ -s "$y" ] || { log "no config $y"; rc=1; continue; }
            if snakemake --configfile "$y" --cores "$PER" --config crop_len=0 output="$W/duplo/" \
                   reads="$CH/$lbl/reads" run_id="$rid" --nolock \
                   "$d/${acc}_clusters.json" "$d/${acc}_dup_reads.fastq.gz" > "$k/${acc}_duplo.log" 2>&1 \
               && cp "$d/${acc}_clusters.json" "$d/${acc}_dup_reads.fastq.gz" "$d/${acc}_trimmed.log" "$k/"; then
                sed -i "s|^FAILED $rid $acc\$|ok $rid $acc|" "$R"
                log "ok $rid $acc"
            else
                log "FAILED again: $rid $acc (see $k/${acc}_duplo.log)"; rc=1
            fi
        done
        log "$G $s: $(grep -c '^ok' "$R") ok, $(grep -c '^FAILED' "$R") failed"
        cp -p "$OUT/gradient_scores_${s}_crop0.tsv" "$OUT/gradient_scores_${s}_crop0.before_rerun.tsv" 2>/dev/null
        Fk=$W/fakerepo_$s; mkdir -p "$Fk/results" "$W/noblat"; ln -sfn "$OUT" "$Fk/results/rampsim_synth"
        python3 "$SYN/score_gradient.py" --out-root "$CH" --repo "$Fk" --blat-results "$W/noblat" --setting "$s" \
            --out "$OUT/gradient_scores_${s}_crop0.tsv" > "$OUT/score_${s}.log" 2>&1 \
            || { log "scoring $G $s FAILED"; rc=1; }
    done
    rm -rf "${W:?}"
done
log "exit $rc"
exit $rc
