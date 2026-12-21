#!/bin/bash
#SBATCH --job-name=raw_member_nt_blast
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128gb                 # the core_nt search of duplo_only_nt_blast.sh peaked at 92 GB
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Raw-read control for the core_nt search of Duplo's off-panel clusters (main-text Results, viruses absent from the viral database;
# plan: results/duplo_only/oral/raw_blast/PLAN.md). Searches query chunks with exactly the command of
# slurm/common/duplo_only_nt_blast.sh, one array task per chunk:
#   raw member reads (experiments/common/raw_member_queries.py extract), 46 chunks:
#     sbatch --array=0-45 slurm/common/raw_member_nt_blast.sh
#   the same 25 samples' consensus queries, rerun alone for a matched run time, 7 chunks:
#     sbatch --array=0-6 --job-name=consensus_subset_nt_blast \
#       --export=ALL,SET=consensus slurm/common/raw_member_nt_blast.sh
# Output: results/duplo_only/oral/raw_blast/chunk<NNN>.tsv (SET=raw, default) or
#         results/duplo_only/oral/raw_blast/consensus/chunk<NNN>.tsv (SET=consensus)
#
# Jobs behind the published numbers (recorded 2026-12-19, from the scheduler's accounting records
# before they are purged; node-hours are the summed wall time of the COMPLETED array tasks, one
# node each, so node-hours equal summed elapsed time):
#   consensus queries, 7 tasks  -- job 51600984, 32 cores, hpg-default:  46.3 node-hours -> "46"
#   raw member reads, 46 tasks  -- job 51600983, 32 cores, hpg-default: 356.5 node-hours -> "357"
# These are the two figures in Results ("requiring 46 and 357 node-hours, respectively") and the
# ratio quoted in the Discussion. If the oral rerun changes Duplo's groups, these searches are
# redone and both the job IDs and the node-hours here must be replaced with the new run's.
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
module load ncbi_blast/2.17.0 || die "no ncbi_blast module"
export BLASTDB=/data/reference/blast/202604
case "${SET:-raw}" in
    raw)       O=results/duplo_only/oral/raw_blast ;;
    consensus) O=results/duplo_only/oral/raw_blast/consensus ;;
    *)         die "SET must be raw or consensus, not ${SET}" ;;
esac
Q=$O/queries
q=$(printf "%s/chunk%03d.fasta" "$Q" "${SLURM_ARRAY_TASK_ID:-0}")
[ -s "$q" ] || die "no query chunk $q"
out=$O/$(basename "$q" .fasta).tsv
[ -s "$out.done" ] && { log "$out already done"; exit 0; }
log "set ${SET:-raw}: megablast $(grep -c '>' "$q") queries vs core_nt on $(hostname), ${SLURM_CPUS_PER_TASK:-32} threads"
blastn -task megablast -query "$q" -db core_nt -evalue 1e-5 -max_target_seqs 5 -mt_mode 1 -num_threads "${SLURM_CPUS_PER_TASK:-32}" \
    -outfmt "6 qseqid saccver pident length qstart qend sstart send evalue bitscore qlen slen staxid ssciname sskingdom stitle" \
    > "$out.tmp" && mv "$out.tmp" "$out" && date > "$out.done" || die "blastn failed on $q"
log "$(cut -f1 "$out" | sort -u | wc -l) of $(grep -c '>' "$q") queries with a core_nt hit"
