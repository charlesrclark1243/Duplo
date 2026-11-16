#!/bin/bash
#SBATCH --job-name=cluster_identity_tools
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Within-cluster identity of Duplo's clusters, Picard MarkDuplicates' duplicate sets and SAMtools markdup's
# duplicate groups (user, 2026-11-03: "also run these tests on SAMtools"; experiments/common/cluster_identity.py
# --marked-dir). Each sample's panel alignment is marked by both tools here (Picard as run_titrations.sh
# markdup_fastq; SAMtools with -t, so each duplicate names its group's kept read), four samples side by side.
#   full panel: every oral sample with a Duplo clusters.json -> results/cluster_identity/oral_tools/
#   degraded panels: the samples of slurm/haplotypes/oral_degraded.sh, on each panel's alignment
#                    -> results/cluster_identity/oral_degraded/<panel>/
# Each with samples/<sample>/groups.tsv and summary.txt. Every group of every sample is scored (the
# defaults of cluster_identity.py). One argument picks the part: full, degraded, or both (default).
# Several jobs can share the full panel's samples: ORDER=reverse works through the list from its end,
# and each sample is claimed before it is started.
#   sbatch -A boucher --qos=boucher slurm/common/cluster_identity_tools.sh [full|degraded|both]
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
activate "$BENCH_ENV"

one() {   # <sample> <sorted bam> <out dir>
    local s=$1 bam=$2 out=$3/samples/$1 w=$TMPDIR/$1_$RANDOM
    [ -s "$out/groups.tsv" ] && return 0
    # claim the sample (another job may share the list): mkdir is atomic, and a header-only groups.tsv
    # makes a job that checks only for groups.tsv skip it too; remove the folder to rerun a failed sample
    mkdir "$out" 2>/dev/null || return 0
    printf 'sample\tmethod\tall_aligned\tsize\tpairs\teq1\tani\n' > "$out/groups.tsv"
    mkdir -p "$w"
    picard MarkDuplicates -Xmx4g I="$bam" O="$w/$s.picard.bam" M="$w/$s.picard_metrics.txt" >/dev/null 2>&1 \
        && samtools markdup -t "$bam" "$w/$s.samtools.bam" >/dev/null 2>&1 \
        && python experiments/common/cluster_identity.py --samples "$s" --marked-dir "$w" --out "$out" \
            > "$out/log.txt" 2>&1 \
        || echo "FAILED $s ($bam)"
    head -1 "$out/log.txt" 2>/dev/null
    rm -rf "$w"
}
export -f one
export TMPDIR
MODE=${1:-both}
P_JOBS=${SLURM_CPUS_PER_TASK:-4}

if [ "$MODE" != degraded ]; then
O=results/cluster_identity/oral_tools
mkdir -p "$O"
for b in results/experiments/oral/oral_samples/picard/*.sorted.bam; do
    s=$(basename "$b" .sorted.bam)
    [ -s "results/oral_samples/${s}_clusters.json" ] && printf '%s\t%s\t%s\n' "$s" "$b" "$O"
done > "$O/samples.tsv.$$" && mv "$O/samples.tsv.$$" "$O/samples.tsv"
log "full panel: $(wc -l < "$O/samples.tsv") samples"
if [ "${ORDER:-}" = reverse ]; then ORD=tac; else ORD=cat; fi
xargs -P "$P_JOBS" -L 1 bash -c 'one "$0" "$1" "$2"' < <($ORD "$O/samples.tsv" | tr '\t' ' ') >> "$O/marking.log"
grep -c FAILED "$O/marking.log"
python experiments/common/cluster_identity.py --summarize "$O"/samples/*/groups.tsv | tee "$O/summary.txt"
fi
[ "$MODE" = full ] && { log done; exit 0; }

for P in rand50 no_suisvulgaris; do
    OD=results/cluster_identity/oral_degraded/$P
    mkdir -p "$OD"
    for b in results/haplotypes_oral/degraded/$P/SRR*/SRR*.sorted.bam; do
        [ -s "$b" ] && printf '%s %s %s\n' "$(basename "$b" .sorted.bam)" "$b" "$OD"
    done | xargs -P "$P_JOBS" -L 1 bash -c 'one "$0" "$1" "$2"' > "$OD/marking.log"
    python experiments/common/cluster_identity.py --summarize "$OD"/samples/*/groups.tsv | tee "$OD/summary.txt"
done
log done
