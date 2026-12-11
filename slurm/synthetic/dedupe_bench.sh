#!/bin/bash
#SBATCH --job-name=dedupe_bench
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# BBTools dedupe.sh on the simulated datasets (added 2026-12-10), scored for duplicate and pairwise classification.
# Deduplication mode (absorb exact matches and containments, both strands) with mergenames=t, so each kept read names
# every read it absorbed (adapters.py --tool dedupe). One dataset and accuracy per run; settings by name:
#   default   dedupe.sh defaults (exact matches and containments)
#   <name>    extra arguments from CFG_<name> (e.g. CFG_e50k15="e=50 k=15 nam=4 mid=90")
#   DS=forward_s2026 ACC=acc099 CFGS="default e50k15" CFG_e50k15="e=50 k=15 nam=4" sbatch ... dedupe_bench.sh
# Output: results/dedupe_sh/<DS>/<cfg>/<acc>_dedupe_{clusters.json,dups.txt}, .log, .time; scores appended to
#         results/dedupe_sh/SCORES.tsv (dataset setting accuracy scope pair_P/R/F1 dup_P/R/F1 removed wall_s maxrss_kb)
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
SYN=$DUPLO_REPO/experiments/synthetic
: "${DS:?}" "${ACC:?}" "${CFGS:?}"
kind=${DS%%_*}; seed=${DS##*_s}
if [ "$kind" = forward ]; then LIB=$DATA_DIR/Synth_heldout_s$seed; else LIB=$DUPLO_REPO/results/mixed_strands/s$seed/dataset; fi
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/dedupe_$$; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
FQ=$W/$ACC.fastq
zcat "$LIB/$ACC/dedup.fq.gz" | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$FQ" || die "no reads"
T=${SLURM_CPUS_PER_TASK:-16}; MEM=$(( ${SLURM_MEM_PER_NODE:-120000} * 85 / 100 / 1024 ))g
OUT=results/dedupe_sh; S=$OUT/SCORES.tsv
[ -s "$S" ] || printf 'dataset\tsetting\targs\taccuracy\tscope\tpair_P\tpair_R\tpair_F1\tdup_P\tdup_R\tdup_F1\tremoved\twall_s\tmaxrss_kb\n' > "$S"
for c in $CFGS; do
    v=CFG_$c; extra=${!v:-}; [ "$c" = default ] && extra=""
    D=$OUT/$DS/$c; mkdir -p "$D"
    log "$DS $ACC $c: dedupe.sh $extra"
    /usr/bin/time -f "%e %M" -o "$D/$ACC.time" timeout "${DEDUPE_TIMEOUT:-2d}" dedupe.sh -Xmx$MEM in="$FQ" out="$W/out.fq" outd="$W/dupes.fq" \
        mergenames=t threads=$T $extra > "$D/$ACC.log" 2>&1 \
      && python3 $SYN/baselines/adapters.py --tool dedupe --reads "$FQ" --marked "$W/out.fq" --dupes "$W/dupes.fq" --out-prefix "$D/${ACC}_dedupe" \
      || { log "$DS $ACC $c FAILED or timed out (see $D/$ACC.log)"; rm -f "$W/out.fq" "$W/dupes.fq"; continue; }
    read wall rss < "$D/$ACC.time"
    python3 - "$SYN" "$LIB/$ACC/truth.tsv" "$D/${ACC}_dedupe_clusters.json" "$DS" "$c" "$extra" "$ACC" "$(wc -l < "$D/${ACC}_dedupe_dups.txt")" "$wall" "$rss" >> "$S" <<'PY'
import sys
sys.path.insert(0, sys.argv[1])
import os
from score_full_1m import SCOPES, clusters_json, dup_class_level, load_truth, pair_level, sizes
fam, ft = load_truth(sys.argv[2]); cl = clusters_json(sys.argv[3]) or []
ds, c, extra, acc, n, wall, rss = sys.argv[4:]
ul = sys.argv[3].replace("_clusters.json", "_unlinked.txt")
unlinked = [l.strip() for l in open(ul) if l.strip()] if os.path.exists(ul) else []
for scope, pred in SCOPES:
    keep = lambda r: pred(ft, r)
    size = sizes(fam, keep)
    # duplicate calls: every read in a group of two or more, plus removed reads whose absorber was not recorded
    v = pair_level(cl, fam, size, keep) + dup_class_level(cl + [[u, "\0"] for u in unlinked], fam, size, keep)
    print(ds, c, extra or "defaults", acc, scope, *("NA" if x != x else f"{x:.6f}" for x in v), n, wall, rss, sep="\t")
PY
    log "$DS $ACC $c: $(wc -l < "$D/${ACC}_dedupe_dups.txt") absorbed, $(cat "$D/${ACC}_dedupe_unlinked.txt" 2>/dev/null | wc -l) unlinked, ${wall}s"
    rm -f "$W/out.fq" "$W/dupes.fq"
done
log done
