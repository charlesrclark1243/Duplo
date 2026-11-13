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
# Then experiments/common/duplo_only_nt_blast.py compares each cluster's best core_nt hit with its best
# panel hit: a panel virus is "in the panel" when its best core_nt hit is a panel genome, and a strain
# outside the panel when a non-panel genome of that virus matches it better.
# Output: results/duplo_only/oral/nt_blast/chunk<NNN>.tsv
#   sbatch -A boucher --qos=boucher-b -p hpg-default slurm/common/duplo_only_nt_blast.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
module load ncbi_blast/2.17.0 || die "no ncbi_blast module"
export BLASTDB=/data/reference/blast/202604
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
