#!/bin/bash
#SBATCH --job-name=clumpify_groups
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=40gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Clumpify on the simulated datasets with its own groups recovered, so that it can be scored for duplicate
# classification and pairwise classification (added 2026-12-07). Commands and settings of the main benchmark
# (markduplicates=t; subs 4/2/0 = loose/moderate/strict; Supplementary Note S4 uses the default) plus printduplicates=t, a
# Clumpify option that prints both reads of every match it makes, and threads=1 so matches cannot interleave.
# experiments/synthetic/baselines/adapters.py --pairs turns the matches into groups and checks them; the reads
# marked as duplicates must equal those of the earlier runs (…_clumpify_dups.txt), or the row says DIFF.
#   enrich-viral-1/2/3 (seeds 2026/2027/2028): moderate, loose, strict; enrich-viral-4/5/6: moderate
# Output: results/clumpify_groups/{forward,mixed}_s<seed>/<setting>/acc*_clumpify_{clusters.json,dups.txt},
#         results/clumpify_groups/SCORES.tsv. Nothing published is overwritten.
#   sbatch slurm/synthetic/clumpify_groups.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
SYN=experiments/synthetic
OUT=results/clumpify_groups; W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/clumpify_groups_$$
mkdir -p "$OUT" "$W"; trap 'rm -rf "$W"' EXIT
ONLY="${ONLY:-}"    # e.g. ONLY=mixed_s2026/acc099 for a test of one dataset
rc=0
printf 'dataset\tsetting\taccuracy\tscope\tpair_P\tpair_R\tpair_F1\tdup_P\tdup_R\tdup_F1\tmarked\tmatch_earlier\n' > "$OUT/SCORES.tsv.new"
for kind in forward mixed; do for seed in 2026 2027 2028; do
    ds=${kind}_s$seed
    if [ $kind = forward ]; then LIB=$DATA_DIR/Synth_heldout_s$seed; SETS="moderate loose strict"; else LIB=results/mixed_strands/s$seed/dataset; SETS=moderate; fi
    for acc in acc090 acc095 acc099; do
        [ -z "$ONLY" ] || [ "$ONLY" = "$ds/$acc" ] || continue
        FQ=$W/$acc.fastq
        zcat "$LIB/$acc/dedup.fq.gz" | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$FQ" || { log "$ds $acc: no reads"; rc=1; continue; }
        for s in $SETS; do
            case $s in loose) subs=4 ;; moderate) subs=2 ;; strict) subs=0 ;; esac
            if [ $kind = forward ]; then OLD=results/heldout/s$seed/full_1m/$s/baselines/${acc}_clumpify_dups.txt
            else OLD=results/mixed_strands/s$seed/exact_matching/moderate/baselines/${acc}_clumpify_dups.txt; fi
            D=$OUT/$ds/$s; mkdir -p "$D"
            clumpify.sh -Xmx16g in="$FQ" out="$W/marked.fq" markduplicates=t subs=$subs threads=1 printduplicates=t \
                > "$W/pairs.fa" 2> "$D/${acc}_clumpify.log" \
              && python3 $SYN/baselines/adapters.py --tool clumpify --reads "$FQ" --marked "$W/marked.fq" \
                --pairs "$W/pairs.fa" --out-prefix "$D/${acc}_clumpify" \
              || { log "$ds $s $acc FAILED (see $D/${acc}_clumpify.log)"; rc=1; rm -f "$W/marked.fq"; continue; }
            same=$(cmp -s <(sort "$OLD") <(sort "$D/${acc}_clumpify_dups.txt") && echo same || echo DIFF)
            log "$ds $s $acc: $(wc -l < "$D/${acc}_clumpify_dups.txt") marked, earlier $(wc -l < "$OLD"): $same"
            python3 - "$SYN" "$LIB/$acc/truth.tsv" "$D/${acc}_clumpify_clusters.json" $ds $s $acc "$(wc -l < "$D/${acc}_clumpify_dups.txt")" $same >> "$OUT/SCORES.tsv.new" <<'PY' || { log "$ds $s $acc scoring FAILED"; rc=1; }
import sys
sys.path.insert(0, sys.argv[1])
from score_full_1m import SCOPES, clusters_json, dup_class_level, load_truth, pair_level, sizes
fam, ft = load_truth(sys.argv[2]); cl = clusters_json(sys.argv[3]); ds, s, acc, n, same = sys.argv[4:]
for scope, pred in SCOPES:
    keep = lambda r: pred(ft, r)
    size = sizes(fam, keep)
    v = pair_level(cl, fam, size, keep) + dup_class_level(cl, fam, size, keep)
    print(ds, s, acc, scope, *("NA" if x != x else f"{x:.6f}" for x in v), n, same, sep="\t")
PY
            rm -f "$W/marked.fq" "$W/pairs.fa"
        done
        rm -f "$FQ"
    done
done; done
mv "$OUT/SCORES.tsv.new" "$OUT/SCORES${ONLY:+_test}.tsv"
log "done (rc=$rc)"; exit $rc
