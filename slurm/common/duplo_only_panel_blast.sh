#!/bin/bash
#SBATCH --job-name=duplo_only_panel_blast
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Panel membership by sequence of the clusters only Duplo deduplicates in the oral samples (advisor,
# 2026-11-05; experiments/common/duplo_only_panel_blast.py): each all-unaligned Duplo cluster's consensus
# is searched against the TELSVirus viral panel with blastn -task dc-megablast (discontiguous seeds, for
# hits that are not near-identical: a porcine astrovirus 4 cluster sits at 82% to the nearest panel
# genome, and minimap2 map-ont did not align its reads), then summarized.
# Run "duplo_only_panel_blast.py extract" first (writes the query chunks), and slurm/oral/species.sh (the species map).
# Output: results/duplo_only/oral/panel_blast/blast/chunk<NNN>.tsv, panel_hits.tsv, summary.txt
#   sbatch slurm/common/duplo_only_panel_blast.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
BLAST_MODULE="${BLAST_MODULE-ncbi_blast/2.17.0}"   # HiPerGator's BLAST+ 2.17.0; set empty when blastn is on PATH
[ -z "$BLAST_MODULE" ] || module load "$BLAST_MODULE" || die "could not load module $BLAST_MODULE"
command -v blastn >/dev/null || die "blastn not found"
O=results/duplo_only/oral/panel_blast
PANEL=$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta
T=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$O/db" "$O/blast"
[ -s "$O/db/panel.nsq" ] || makeblastdb -in "$PANEL" -dbtype nucl -parse_seqids -out "$O/db/panel" -title viral_panel \
    > "$O/db/makeblastdb.log" 2>&1 || die "makeblastdb failed"
for q in "$O"/queries/chunk*.fasta; do
    out=$O/blast/$(basename "$q" .fasta).tsv
    [ -s "$out.done" ] && continue
    blastn -task dc-megablast -query "$q" -db "$O/db/panel" -evalue 1e-5 -max_target_seqs 5 -num_threads "$T" \
        -outfmt "6 qseqid saccver pident length qstart qend sstart send evalue bitscore qlen slen" > "$out.tmp" \
        && mv "$out.tmp" "$out" && date > "$out.done" || die "blastn failed on $q"
    log "$(basename "$q"): $(cut -f1 "$out" | sort -u | wc -l) of $(grep -c '>' "$q") queries with a panel hit"
done
activate "$BENCH_ENV"
python experiments/common/duplo_only_panel_blast.py summarize | tee "$O/summary.txt" || die "summarize failed (run oral/species.sh first: it writes the species map)"
log done
