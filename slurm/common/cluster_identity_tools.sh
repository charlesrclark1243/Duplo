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
# defaults of cluster_identity.py). One argument picks the part: full (default since 2026-12-18), degraded,
# or both. Supplementary Note S4's oral check (4,356,127 reconstructed groups, each with exactly one read
# MarkDuplicates did not flag; 30,467,097 flagged reads; markdup -t 4,355,913 groups) is the sum of the
# full panel's per-sample marking.log lines, written to <OUT>/totals.txt. OUT moves the full panel's
# output elsewhere and SAMPLES=<id,id,...> limits it to those samples (for reproducibility checks).
# Several jobs can share the full panel's samples: ORDER=reverse works through the list from its end,
# and each sample is claimed before it is started.
#   sbatch slurm/common/cluster_identity_tools.sh [full|degraded|both]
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
MODE=${1:-full}
P_JOBS=${SLURM_CPUS_PER_TASK:-4}

if [ "$MODE" != degraded ]; then
O=${OUT:-results/cluster_identity/oral_tools}
mkdir -p "$O/samples"   # one() claims samples/<sample> with a plain mkdir
for b in results/experiments/oral/oral_samples/picard/*.sorted.bam; do
    s=$(basename "$b" .sorted.bam)
    [ -n "${SAMPLES:-}" ] && [[ ",$SAMPLES," != *",$s,"* ]] && continue
    [ -s "results/oral_samples/${s}_clusters.json" ] && printf '%s\t%s\t%s\n' "$s" "$b" "$O"
done > "$O/samples.tsv.$$" && mv "$O/samples.tsv.$$" "$O/samples.tsv"
log "full panel: $(wc -l < "$O/samples.tsv") samples"
if [ "${ORDER:-}" = reverse ]; then ORD=tac; else ORD=cat; fi
xargs -P "$P_JOBS" -L 1 bash -c 'one "$0" "$1" "$2"' < <($ORD "$O/samples.tsv" | tr '\t' ' ') >> "$O/marking.log"
grep -c FAILED "$O/marking.log"
python experiments/common/cluster_identity.py --summarize "$O"/samples/*/groups.tsv | tee "$O/summary.txt"
# Note S4 totals: one line per sample in marking.log (a sample rerun after a failure appears once)
grep 'Picard flagged' "$O/marking.log" | sort -u -t: -k1,1 | sed -E \
    's/^([^:]+): Picard flagged ([0-9]+); coordinate groups ([0-9]+), ([0-9]+) reads beyond one per group, ([0-9]+) groups without exactly one unflagged read; SAMtools groups ([0-9]+).*/\1\t\2\t\3\t\4\t\5\t\6/' \
    | awk -F'\t' '{n++; f+=$2; g+=$3; b+=$4; bad+=$5; s+=$6} END{printf "samples %d\nPicard flagged %d\nreconstructed groups %d\nreads beyond one per group %d\ngroups without exactly one unflagged read %d\nSAMtools groups %d\n",n,f,g,b,bad,s}' \
    | tee "$O/totals.txt"
fi
[ "$MODE" = full ] && { log done; exit 0; }

for P in rand50 no_suisvulgaris; do
    OD=results/cluster_identity/oral_degraded/$P
    mkdir -p "$OD/samples"
    for b in results/haplotypes_oral/degraded/$P/SRR*/SRR*.sorted.bam; do
        [ -s "$b" ] && printf '%s %s %s\n' "$(basename "$b" .sorted.bam)" "$b" "$OD"
    done | xargs -P "$P_JOBS" -L 1 bash -c 'one "$0" "$1" "$2"' > "$OD/marking.log"
    python experiments/common/cluster_identity.py --summarize "$OD"/samples/*/groups.tsv | tee "$OD/summary.txt"
done
log done
