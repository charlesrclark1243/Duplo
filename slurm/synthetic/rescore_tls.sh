#!/bin/bash
#SBATCH --job-name=rescore_tls
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Rescore TELSVirus (TLS-BLAT) after the loader fix of 2026-12-13 (score_full_1m.clusters_json_telsvirus):
# TELSVirus's clusters.json is {kept read: [its BLAT matches]}, and the scorers had read only the lists,
# leaving every kept read out of its group. Nothing is rerun: TELSVirus's existing outputs are rescored and
# its rows replace the old ones; every other method's rows are kept byte for byte (their loader did not
# change). Each file is first copied to <file>.before_tlsfix (once). Per seed (default 2026 2027 2028):
#   results/heldout/s<seed>/dupclass/SCORES_dupclass_complete.tsv      TLS-BLAT rows (Figure 2, Tables S1-S3, S10)
#   results/heldout/s<seed>/crop0/full_1m/moderate/SCORES_tls.{tsv,txt}  rescored whole (Duplo rows unchanged;
#                                                                        pair columns of Tables S1-S3)
#   results/mixed_strands/s<seed>/crop0/SCORES_dupclass.tsv            TLS-BLAT rows (Table S10, both strands)
# The similarity subsets (Note S2, Figure S3) are rescored by dupclass_gradient.sh, whose scorer has the
# same fix. Then: build_main_benchmark_table.py --dupclass, plot_main_benchmark.py, make_supplement_tables.py.
#   sbatch slurm/synthetic/rescore_tls.sh [seed ...]
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"
grep -q "def clusters_json_telsvirus" "$SYN/score_full_1m.py" || die "score_full_1m.py lacks the TELSVirus loader fix"
log "on $(hostname); Duplo $(git rev-parse --short HEAD); scorers md5 $(cat "$SYN"/score_full_1m.py "$SYN"/score_dup_class.py | md5sum | cut -c1-12)"
W=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/rescore_tls_$$; mkdir -p "$W"
backup() { [ -e "$1.before_tlsfix" ] || cp -p "$1" "$1.before_tlsfix"; }
splice() {   # <published tsv> <TLS-only tsv>: replace the published file's TLS-BLAT rows by the new ones
    python3 - "$1" "$2" <<'EOF' || die "splice failed: $1"
import sys
old, new = sys.argv[1:]
o = open(old).read().splitlines(); n = open(new).read().splitlines()
assert o[0] == n[0], f"header mismatch: {old}"
m = o[0].split("\t").index("method")
tls_new = [l for l in n[1:] if l.split("\t")[m] == "TLS-BLAT"]
tls_old = [l for l in o[1:] if l.split("\t")[m] == "TLS-BLAT"]
assert tls_new and len(tls_new) == len(tls_old), f"{old}: {len(tls_old)} old vs {len(tls_new)} new TLS-BLAT rows"
it = iter(tls_new)
out = [o[0]] + [next(it) if l.split("\t")[m] == "TLS-BLAT" else l for l in o[1:]]
open(old, "w").write("\n".join(out) + "\n")
print(f"{old}: {len(tls_new)} TLS-BLAT rows replaced")
EOF
}
rc=0
for SEED in "${@:-2026 2027 2028}"; do
  for S in $SEED; do
    R=$(res "$S"); LIB=$(lib "$S")
    [ -s "$LIB/acc090/truth.tsv" ] || die "no dataset $LIB"
    # 1. duplicate classification, complete reference (TLS-BLAT is reference-free: one row set)
    F=$R/dupclass/SCORES_dupclass_complete.tsv; backup "$F"
    python3 "$SYN/score_dup_class.py" --dataset "$LIB" --blat-dir "$R/crop0/full_1m_blat/fullbench_moderate" \
        --tsv "$W/dupclass_tls_$S.tsv" || { log "s$S dupclass FAILED"; rc=1; continue; }
    splice "$F" "$W/dupclass_tls_$S.tsv"
    # 2. crop-0 SCORES_tls (the command of crop0_full1m_tls.sh, scoring only)
    mkdir -p "$W/none"; F=$R/crop0/full_1m/moderate/SCORES_tls.tsv; backup "$F"; backup "${F%.tsv}.txt"
    python3 "$SYN/score_full_1m.py" --dataset "$LIB" --markdup-dir "$W/none" \
        --duplo-dir "$R/crop0/full_1m_duplo/fullbench_moderate" --blat-dir "$R/crop0/full_1m_blat/fullbench_moderate" \
        --exclude picard,samtools,fastdup,pbmarkdup,seqkit,cdhitdup,dupaway,fastx,clumpify,triededup \
        --tsv "$F" > "${F%.tsv}.txt" 2>&1 || { log "s$S SCORES_tls FAILED"; rc=1; }
    # 3. strand-mixed reads (mixed_strands_seed.sh's TLS-BLAT run)
    M=$DUPLO_REPO/results/mixed_strands/s$S; F=$M/crop0/SCORES_dupclass.tsv
    B=$TELSVIRUS_REPO/results/strand_mixed_blat/mixed_strands_s${S}_crop0
    if [ -s "$F" ] && [ -d "$B" ]; then
        backup "$F"
        python3 "$SYN/score_dup_class.py" --dataset "$M/dataset" --blat-dir "$B" --tsv "$W/mixed_tls_$S.tsv" \
            && splice "$F" "$W/mixed_tls_$S.tsv" || { log "s$S mixed strands FAILED"; rc=1; }
    else
        log "s$S: no strand-mixed scores or TELSVirus run; skipped"
    fi
  done
done
rm -rf "${W:?}"
log "exit $rc"
exit $rc
