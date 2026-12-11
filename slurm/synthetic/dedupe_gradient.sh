#!/bin/bash
#SBATCH --job-name=dedupe_gradient
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# BBTools Dedupe (dedupe.sh) at its defaults, groups from mergenames=t (adapters.py --tool dedupe; see dedupe_bench.sh),
# on the 196 DNA-fragment similarity subsets at each of the three sequencing accuracies (added 2026-12-10).
# Output: results/dedupe_sh/<gradient|gradient_ext>/{gradient_scores_moderate_dedupe.tsv (score_gradient.py columns;
#         levels read, pair, b3, dup; unlinked absorbed reads count as duplicate calls), check.tsv}
#   ARCHIVE_DIR=<dir> sbatch slurm/synthetic/dedupe_gradient.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
[ -n "${ARCHIVE_DIR:-}" ] || die "ARCHIVE_DIR is not set"
activate "$BENCH_ENV"
export SYN=$DUPLO_REPO/experiments/synthetic
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/dedupe_grad_$$; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
cell() {   # root label acc : dedupe.sh at its defaults on one subset
    local root=$1 lbl=$2 acc=$3 d w
    d=$root/$lbl; w=$d/_dd_$acc; mkdir -p "$w"
    zcat "$d/reads/$acc/reads.fq.gz" | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$w/norm.fastq"
    if dedupe.sh -Xmx2g in="$w/norm.fastq" out="$w/out.fq" outd="$w/dupes.fq" mergenames=t threads=1 > "$w/log" 2>&1 \
        && python3 "$SYN/baselines/adapters.py" --tool dedupe --reads "$w/norm.fastq" --marked "$w/out.fq" \
            --dupes "$w/dupes.fq" --out-prefix "$d/${acc}_dd" > "$w/adapt" 2>&1; then st=ok; else st=FAILED; fi
    printf '%s\t%s\t%s\t%s\t%s\n' "$lbl" "$acc" default "$(wc -l < "$d/${acc}_dd_dups.txt" 2>/dev/null)" "$st"
    rm -rf "$w"
}
export -f cell
rc=0
for G in chain chain_ext; do
    case $G in chain) NAME=gradient ;; chain_ext) NAME=gradient_ext ;; esac
    OUT=results/dedupe_sh/$NAME; mkdir -p "$OUT"
    R=$W/Synth_heldout_s2026_$G
    tar -C "$W" -xzf "$ARCHIVE_DIR/data/Synth_heldout_s2026_$G.tar.gz" --wildcards \
        '*/grid.tsv' '*/reads.fq.gz' '*.truth.tsv' || die "extract $G failed"
    printf 'label\taccuracy\tsetting\tabsorbed\tstatus\n' > "$OUT/check.tsv"
    tail -n +2 "$R/grid.tsv" | cut -f1 | while read -r l; do for a in acc090 acc095 acc099; do echo "$l $a"; done; done \
        | xargs -P "${SLURM_CPUS_PER_TASK:-8}" -L1 bash -c 'cell "$0" "$1" "$2"' "$R" >> "$OUT/check.tsv"
    log "$NAME: $(tail -n +2 "$OUT/check.tsv" | cut -f5 | sort | uniq -c | tr '\n' ';')"
    for s in moderate; do
        python3 - "$SYN" "$R" $s "$OUT/gradient_scores_${s}_dedupe.tsv" <<'PY' || { log "$NAME $s scoring FAILED"; rc=1; }
import os, sys
sys.path.insert(0, sys.argv[1])
from score_gradient import ACCS, b3_level, clusters_json, dup_class_level, load_truth, marked_txt, pair_level, read_level
root, st, out = sys.argv[2:]
with open(out, "w") as o:
    o.write("label\tx\ty\tseed\tachieved\tsim_mean\taccuracy\ttool\tlevel\tprecision\trecall\tf1\tsetting\n")
    for ln in list(open(f"{root}/grid.tsv"))[1:]:
        lbl, x, y, k, seed, ach, smin, smean, smax = ln.rstrip("\n").split("\t")
        for acc in ACCS:
            fam, size = load_truth(f"{root}/{lbl}/truth/{acc}.truth.tsv")
            b = f"{root}/{lbl}/{acc}_dd"
            cl = clusters_json(b + "_clusters.json") if os.path.exists(b + "_clusters.json") else []
            ul = [l.strip() for l in open(b + "_unlinked.txt") if l.strip()] if os.path.exists(b + "_unlinked.txt") else []
            for lvl, v in (("read", read_level(marked_txt(b + "_dups.txt"), fam, size)), ("pair", pair_level(cl, fam, size)),
                           ("b3", b3_level(cl, fam, size)), ("dup", dup_class_level(cl + [[u, "\0"] for u in ul], fam, size))):
                o.write("\t".join([lbl, x, y, seed, ach, smean, acc, "Dedupe", lvl] + [f"{z:.4f}" for z in v] + [st]) + "\n")
PY
    done
    grep -q FAILED "$OUT/check.tsv" && rc=1
    rm -rf "${R:?}"
done
log "done (rc=$rc)"; exit $rc
