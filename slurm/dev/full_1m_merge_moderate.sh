#!/bin/bash
#SBATCH --job-name=dev_full_1m_merge_moderate
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=1:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Builds results/full_1m/moderate/SCORES.tsv (+ SCORES.txt) from the three per-job tables that
# full_1m_step1.sh, full_1m_base.sh and full_1m_seq.sh write. loose/strict are merged by
# full_1m_dupaway.sh. Rows are put in the scorer's canonical order (accuracy, scope, method), and
# the scorer warns about any method that ended up with no rows.
#   sbatch slurm/dev/full_1m_merge_moderate.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
D=results/full_1m/moderate
for f in SCORES_STEP1.tsv SCORES_BASE.tsv SCORES_SEQ.tsv; do
    [ -s "$D/$f" ] || { echo "ERROR: $D/$f missing or empty" >&2; exit 1; }
done

cd experiments/synthetic
python3 - "$OLDPWD/$D" <<'EOF' | tee "$OLDPWD/$D/SCORES.txt"
import sys
import score_full_1m as sf
d = sys.argv[1]
rows = []
for f in ("SCORES_STEP1.tsv", "SCORES_BASE.tsv", "SCORES_SEQ.tsv"):
    rows += sf.rows_from_tsv(f"{d}/{f}")
# every row is "new" and none is carried over: this only orders them and names missing methods
rows = sf.merge_rows([], rows, set())
with open(f"{d}/SCORES.tsv", "w") as fh:
    fh.write("accuracy\tscope\tmethod\tpair_P\tpair_R\tpair_F1\tread_P\tread_R\tread_F1\n")
    for acc, scope, meth, pl, rl in rows:
        p = "NA\tNA\tNA" if pl is None else f"{pl[0]:.6f}\t{pl[1]:.6f}\t{pl[2]:.6f}"
        r = "NA\tNA\tNA" if rl is None else f"{rl[0]:.6f}\t{rl[1]:.6f}\t{rl[2]:.6f}"
        fh.write(f"{acc}\t{scope}\t{meth}\t{p}\t{r}\n")
sf.print_table(rows, sorted({r[0] for r in rows}))
EOF
exit ${PIPESTATUS[0]}
