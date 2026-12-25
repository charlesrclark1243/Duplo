#!/bin/bash
#SBATCH --job-name=binary_check
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=160gb
#SBATCH --tmp=150G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Do the binaries now in cpp/bin reproduce the published simulated runs? Reruns Duplo at the default
# (moderate) setting with crop_len=0 on one held-out dataset, exactly as crop0_full1m.sh, into
# results/binary_check/s<seed>/ (the published outputs are not touched), then compares each accuracy's
# partition with the published one (results/heldout/s<seed>/crop0/full_1m_duplo/fullbench_moderate/):
# byte-identical clusters.json, else the same partition of read ids (cluster ids may be numbered
# differently), else the number of reads placed differently. The scores are compared the same way.
# Written for the switch from the paper's -march=native binaries to the portable release build.
# Output: results/binary_check/s<seed>/{SUMMARY.txt,binaries.sha256} and the rerun's clusters and scores.
#   sbatch slurm/synthetic/binary_check.sh 2026
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:-2026}"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
PUB=$(res "$SEED")/crop0
CHK=$DUPLO_REPO/results/binary_check/s$SEED
mkdir -p "$CHK"
{ echo "# $(date -Is) Duplo $(git describe --tags --always --dirty) on $(hostname)"; sha256sum cpp/bin/*; } > "$CHK/binaries.sha256"
log "rerun into $CHK (binaries: $CHK/binaries.sha256)"
CROP0_OUT=$CHK SETTINGS=moderate bash slurm/synthetic/crop0_full1m.sh "$SEED" || die "rerun failed"

activate "$BENCH_ENV"
python3 - "$PUB" "$CHK" <<'EOF' | tee "$CHK/SUMMARY.txt"
import filecmp, json, sys
pub, chk = sys.argv[1:]
ok = True
def partition(path):
    d = json.load(open(path))
    groups = [frozenset(v) for k, v in d.items() if k != "-1"]
    singles = frozenset(d.get("-1", []))
    return set(groups), singles
for acc in ("acc090", "acc095", "acc099"):
    a = f"{pub}/full_1m_duplo/fullbench_moderate/{acc}_clusters.json"
    b = f"{chk}/full_1m_duplo/fullbench_moderate/{acc}_clusters.json"
    if filecmp.cmp(a, b, shallow=False):
        print(f"{acc}: clusters.json byte-identical")
        continue
    (ga, sa), (gb, sb) = partition(a), partition(b)
    if ga == gb and sa == sb:
        print(f"{acc}: same partition (file differs only in cluster numbering or order)")
        continue
    ok = False
    moved = {r for g in ga ^ gb for r in g} | (sa ^ sb)
    print(f"{acc}: DIFFERENT partition: {len(ga ^ gb)} groups differ, {len(moved)} reads placed differently "
          f"(published {len(ga)} groups / {len(sa)} singletons; rerun {len(gb)} / {len(sb)})")
same = filecmp.cmp(f"{pub}/full_1m/moderate/SCORES.tsv", f"{chk}/full_1m/moderate/SCORES.tsv", shallow=False)
print("SCORES.tsv:", "identical" if same else "DIFFERENT (diff the two files)")
print("RESULT:", "PASS" if ok and same else "FAIL")
EOF
