#!/bin/bash
#SBATCH --job-name=duplo_only_prepare
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64gb
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Reads only Duplo deduplicates in the oral samples (Table 3; Methods), steps 1-2 of 5. Needs Duplo's
# oral outputs (oral/duplo.sh) and Picard's panel alignments (oral/rel_abundances.sh).
#   1. experiments/common/duplo_only_dedup.py: every read Duplo removes, classed by whether Picard
#      MarkDuplicates / SAMtools markdup could also remove it -> results/duplo_only/oral/per_sample.tsv
#   2. experiments/common/duplo_only_panel_blast.py extract: the consensus of every Duplo cluster with no
#      read aligned to the panel -> results/duplo_only/oral/panel_blast/queries/chunk<NNN>.fasta, clusters.tsv
# Then duplo_only_panel_blast.sh (3), duplo_only_nt_blast.sh (4, an array over the chunks) and
# duplo_only_nt_allhits.sh (5).
#   sbatch slurm/common/duplo_only_prepare.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
T=${SLURM_CPUS_PER_TASK:-8}
log "1. Duplo-only reads per sample"
python experiments/common/duplo_only_dedup.py --jobs "$T"
log "2. consensus queries of the clusters with no read aligned to the panel"
python experiments/common/duplo_only_panel_blast.py extract --jobs "$T"
log "query chunks: $(ls results/duplo_only/oral/panel_blast/queries/chunk*.fasta | wc -l) (array size for duplo_only_nt_blast.sh)"
