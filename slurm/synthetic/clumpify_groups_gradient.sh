#!/bin/bash
#SBATCH --job-name=clumpify_gradient
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Clumpify with its own groups (see clumpify_groups.sh) on the 196 DNA-fragment similarity subsets at each of the
# three sequencing accuracies, at its moderate, loose and strict settings (added 2026-12-07). Reads and the earlier
# Clumpify outputs, which the marked reads must equal, come from the archived subset directories.
# Output: results/clumpify_groups/<gradient|gradient_ext>/{gradient_scores_<setting>_clumpify.tsv (score_gradient.py
#         columns; levels read, pair, b3, dup), check.tsv}
#   ARCHIVE_DIR=<dir> sbatch slurm/synthetic/clumpify_groups_gradient.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
[ -n "${ARCHIVE_DIR:-}" ] || die "ARCHIVE_DIR is not set"
activate "$BENCH_ENV"
export SYN=$DUPLO_REPO/experiments/synthetic
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/clumpify_grad_$$; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
cell() {   # root label acc : runs the three settings of one subset
    local root=$1 lbl=$2 acc=$3 d w s subs same
    d=$root/$lbl; w=$d/_cg_$acc; mkdir -p "$w"
    zcat "$d/reads/$acc/reads.fq.gz" | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$w/norm.fastq"
    for s in moderate loose strict; do
        case $s in loose) subs=4 ;; moderate) subs=2 ;; strict) subs=0 ;; esac
        if clumpify.sh -Xmx2g in="$w/norm.fastq" out="$w/marked.fq" markduplicates=t subs=$subs threads=1 printduplicates=t \
                > "$w/pairs.fa" 2> "$w/$s.log" \
            && python3 "$SYN/baselines/adapters.py" --tool clumpify --reads "$w/norm.fastq" --marked "$w/marked.fq" \
                --pairs "$w/pairs.fa" --out-prefix "$d/${acc}_cg_$s" > "$w/$s.adapt" 2>&1; then
            same=$(cmp -s <(sort "$d/${acc}_clumpify_${s}_dups.txt") <(sort "$d/${acc}_cg_${s}_dups.txt") && echo same || echo DIFF)
        else same=FAILED; fi
        printf '%s\t%s\t%s\t%s\t%s\n' "$lbl" "$acc" "$s" "$(wc -l < "$d/${acc}_cg_${s}_dups.txt" 2>/dev/null)" "$same"
        rm -f "$w/marked.fq" "$w/pairs.fa"
    done
    rm -f "$w/norm.fastq"
}
export -f cell
rc=0
for G in chain chain_ext; do
    case $G in chain) NAME=gradient ;; chain_ext) NAME=gradient_ext ;; esac
    OUT=results/clumpify_groups/$NAME; mkdir -p "$OUT"
    R=$W/Synth_heldout_s2026_$G
    tar -C "$W" -xzf "$ARCHIVE_DIR/data/Synth_heldout_s2026_$G.tar.gz" --wildcards \
        '*/grid.tsv' '*/reads.fq.gz' '*.truth.tsv' '*_clumpify_*_dups.txt' || die "extract $G failed"
    printf 'label\taccuracy\tsetting\tmarked\tmatch_earlier\n' > "$OUT/check.tsv"
    tail -n +2 "$R/grid.tsv" | cut -f1 | while read -r l; do for a in acc090 acc095 acc099; do echo "$l $a"; done; done \
        | xargs -P "${SLURM_CPUS_PER_TASK:-8}" -L1 bash -c 'cell "$0" "$1" "$2"' "$R" >> "$OUT/check.tsv"
    log "$NAME: $(tail -n +2 "$OUT/check.tsv" | cut -f5 | sort | uniq -c | tr '\n' ';')"
    for s in moderate loose strict; do
        python3 - "$SYN" "$R" $s "$OUT/gradient_scores_${s}_clumpify.tsv" <<'PY' || { log "$NAME $s scoring FAILED"; rc=1; }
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
            b = f"{root}/{lbl}/{acc}_cg_{st}"
            cl = clusters_json(b + "_clusters.json")
            for lvl, v in (("read", read_level(marked_txt(b + "_dups.txt"), fam, size)), ("pair", pair_level(cl, fam, size)),
                           ("b3", b3_level(cl, fam, size)), ("dup", dup_class_level(cl, fam, size))):
                o.write("\t".join([lbl, x, y, seed, ach, smean, acc, "Clumpify", lvl] + [f"{z:.4f}" for z in v] + [st]) + "\n")
PY
    done
    grep -qE "DIFF|FAILED" "$OUT/check.tsv" && rc=1
    rm -rf "${R:?}"
done
log "done (rc=$rc)"; exit $rc
