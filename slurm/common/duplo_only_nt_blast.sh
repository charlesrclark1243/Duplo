#!/bin/bash
#SBATCH --job-name=duplo_only_nt_blast
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=250gb
#SBATCH --time=24:00:00
#SBATCH --array=0-55
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# What are the clusters only Duplo deduplicates in the oral samples, outside the viral panel (advisor,
# 2026-11-05)? The same consensus chunks as duplo_only_panel_blast.sh (one consensus per all-unaligned
# Duplo cluster, results/duplo_only/oral/panel_blast/queries/chunk<NNN>.fasta), searched against all of
# NCBI core_nt (local copy, April 2026) with megablast, with taxonomy, one array task per chunk.
# Then slurm/common/duplo_only_nt_allhits.sh ranks the hits (Table 3).
# Output: results/duplo_only/oral/nt_blast/chunk<NNN>.tsv
#   sbatch slurm/common/duplo_only_nt_blast.sh
#
# Jobs behind the published numbers (recorded 2026-12-19, from the scheduler's accounting records
# before they are purged). Methods describes this search's cost as "the summed wall time of its 56
# jobs, each of up to 10,000 queries on a 32-core node"; those 56 COMPLETED tasks, one node each,
# were run as two arrays:
#   job 49863265, 55 tasks, 32 cores, hpg-default: 509.3 node-hours
#   job 50681842,  1 task,  32 cores, hpg-default:  11.3 node-hours  (the remaining chunk, rerun)
#   total: 56 tasks, 520.6 node-hours
# Note the paper does not state this total anywhere: Methods says the cost is reported, but the only
# node-hour figures in the text (46 and 357) are the 25-dataset consensus-vs-raw comparison of
# slurm/common/raw_member_nt_blast.sh, which is a different search. Flagged 2026-12-19.
# If the oral rerun changes Duplo's groups, this search is redone and these figures are replaced.
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
BLAST_MODULE="${BLAST_MODULE-ncbi_blast/2.17.0}"   # HiPerGator's BLAST+ 2.17.0; set empty when blastn is on PATH
[ -z "$BLAST_MODULE" ] || module load "$BLAST_MODULE" || die "could not load module $BLAST_MODULE"
command -v blastn >/dev/null || die "blastn not found"
export BLASTDB="${BLASTDB:-/data/reference/blast/202604}"   # core_nt and its taxdump, April 2026 (HiPerGator's copy)
Q=results/duplo_only/oral/panel_blast/queries
O=results/duplo_only/oral/nt_blast
mkdir -p "$O"
q=$(printf "%s/chunk%03d.fasta" "$Q" "${SLURM_ARRAY_TASK_ID:-0}")
[ -s "$q" ] || die "no query chunk $q"
out=$O/$(basename "$q" .fasta).tsv
[ -s "$out.done" ] && { log "$out already done"; exit 0; }
log "megablast $(grep -c '>' "$q") consensuses vs core_nt, ${SLURM_CPUS_PER_TASK:-32} threads split by query"
blastn -task megablast -query "$q" -db core_nt -evalue 1e-5 -max_target_seqs 5 -mt_mode 1 -num_threads "${SLURM_CPUS_PER_TASK:-32}" \
    -outfmt "6 qseqid saccver pident length qstart qend sstart send evalue bitscore qlen slen staxid ssciname sskingdom stitle" \
    > "$out.tmp" && mv "$out.tmp" "$out" && date > "$out.done" || die "blastn failed on $q"
log "$(cut -f1 "$out" | sort -u | wc -l) of $(grep -c '>' "$q") consensuses with a core_nt hit"
