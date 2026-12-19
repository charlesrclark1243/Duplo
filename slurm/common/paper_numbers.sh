#!/bin/bash
#SBATCH --job-name=paper_numbers
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32gb
#SBATCH --time=04:00:00
#SBATCH --account=boucher
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Recomputes the numbers quoted in the paper that are not produced by any other script -- the ones
# that were originally worked out at the command line. Each subcommand of
# experiments/common/paper_numbers.py reads the committed results and prints the figures as the
# paper states them; see that script's docstrings for which sentence each one backs.
# Runs every subcommand by default, each into its own file, and reports which ones had no input.
# Written 2026-12-18.
# Output: ${OUT:-results/review_checks/paper_numbers}/{<subcommand>.txt,summary.txt}
#   sbatch slurm/common/paper_numbers.sh
#   bash slurm/common/paper_numbers.sh serum-spearman prrsv-refset   # interactively, a subset
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
O=${OUT:-results/review_checks/paper_numbers}
mkdir -p "$O" logs
activate "$BENCH_ENV"
PN=experiments/common/paper_numbers.py
[ -s "$PN" ] || die "missing $PN"

ALL=(serum-spearman catchall-bins prrsv-refset fig4-outliers table-s9 search-cost
     telsvirus-names gradient-viral-share ablation-group-counts note-s10-composition
     telsvirus-table2)
: > "$O/summary.txt"
if [ $# -gt 0 ]; then SUBS=("$@"); else SUBS=("${ALL[@]}"); fi
for sc in "${SUBS[@]}"; do
    log "=== $sc"
    if python3 "$PN" "$sc" > "$O/$sc.txt" 2>&1; then
        if grep -q 'NO INPUT' "$O/$sc.txt"; then
            printf '%-24s MISSING INPUT  %s\n' "$sc" "$(grep -m1 -o 'NO INPUT.*' "$O/$sc.txt")"
        else
            printf '%-24s ok\n' "$sc"
        fi
    else
        printf '%-24s FAILED         %s\n' "$sc" "$(tail -1 "$O/$sc.txt")"
    fi >> "$O/summary.txt"
    cat "$O/$sc.txt"
done
echo; echo "=== summary"; cat "$O/summary.txt"
