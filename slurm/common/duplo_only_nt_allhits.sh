#!/bin/bash
#SBATCH --job-name=duplo_only_nt_allhits
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32gb
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Reads only Duplo deduplicates in the oral samples (Table 3; Methods), step 5 of 5: every viral core_nt
# hit of the panel-disjoint clusters (duplo_only_nt_blast.sh) on whole-genome records outside the panel,
# with the genome fraction each genome gets (experiments/common/duplo_only_nt_allhits.py). The taxonomy
# is the taxdump of the BLAST database itself ($BLASTDB), so names and ranks match the searched core_nt.
# Output: results/duplo_only/oral/nt_blast/allhits/{ranked_allhits,per_genome_allhits}.tsv, summary.txt.
#   sbatch slurm/common/duplo_only_nt_allhits.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
BLASTDB="${BLASTDB:-/data/reference/blast/202604}"   # as duplo_only_nt_blast.sh: core_nt and its taxdump, April 2026
for f in nodes.dmp names.dmp merged.dmp; do [ -s "$BLASTDB/$f" ] || die "no $BLASTDB/$f (set BLASTDB)"; done
PANEL=$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta
[ -s "$PANEL" ] || die "no $PANEL"
OUT=results/duplo_only/oral/nt_blast/allhits
mkdir -p "$OUT"
activate "$BENCH_ENV"
python experiments/common/duplo_only_nt_allhits.py --taxdump "$BLASTDB" --panel-fasta "$PANEL" --out "$OUT" \
    | tee "$OUT/summary.txt"
log "done -> $OUT"
