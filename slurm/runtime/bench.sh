#!/bin/bash
#SBATCH --job-name=runtime_bench
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=200gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Runtime and memory benchmark, step 2 (Methods, Runtime and memory; main-text Figure 6): one tool over
# every subsample in $BENCH_DIR/reads (prep_nested.sh; submit_nested.sh sets BENCH_DIR and BENCH_KS), smallest
# first, with the settings of the serum runs:
#   duplo      Duplo, serum config (config/titrations/apr15.yaml, seq_edit_frac 0.175)
#   telsvirus  TELSVirus through deduplication, its serum config (config/telsvirus/titrations/apr15.yaml)
#   picard / samtools / fastdup  minimap2 -ax map-ont to the PRRSV panel, sort, mark, drop flagged records,
#              back to FASTQ (the commands of run_titrations.sh; alignment is part of their cost)
#   pbmarkdup  pbmarkdup <reads> <out> --clobber -j 32
#   fastdup    FastDup can hang after marking (see run_titrations.sh), so it runs under
#              timeout ${FASTDUP_TIMEOUT:-14400} s and a hang is recorded as a failed size
# Each size is its own srun step (k07 ... k21), so sacct reports its Elapsed and MaxRSS (sampled
# every second); /usr/bin/time and the step cgroup's high-water mark are recorded too.
# Output: results/runtime_bench/<tool>/ (time.tsv, sacct.tsv).
#   sbatch --job-name=runtime_bench_duplo slurm/runtime/bench.sh duplo
#   NCBI_EMAIL=you@example.org sbatch --job-name=runtime_bench_telsvirus slurm/runtime/bench.sh telsvirus
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
TOOL="${1:?usage: sbatch slurm/runtime/bench.sh <duplo|telsvirus|picard|samtools|fastdup|pbmarkdup>}"
D=$DUPLO_REPO
B="${BENCH_DIR:-$D/results/runtime_bench}"; case $B in /*) ;; *) B=$D/$B ;; esac
KS="${BENCH_KS:-07 08 09 10 11 12 13 14 15 16 17 18 19 20 21}"
OUT=$B/$TOOL
mkdir -p "$OUT"
T=${SLURM_CPUS_PER_TASK:-32}
TIMES=$OUT/time.tsv
printf 'tool\tk\treads\twall_s\ttime_maxrss_kb\texit\tcgroup_peak_bytes\n' > "$TIMES"
case $TOOL in
    duplo) activate "$DUPLO_ENV" ;;
    telsvirus) [ -n "$NCBI_EMAIL" ] || die "set NCBI_EMAIL"; check_telsvirus_barcodes; activate "$DUPLO_ENV" ;;
    picard|samtools|fastdup|pbmarkdup) activate "$BENCH_ENV" ;;
    *) die "unknown tool $TOOL" ;;
esac
run_one() {  # <k> <reads dir> <reads file>
    local k=$1 rd=$2 fq=$3 wd=$OUT/k$1
    mkdir -p "$wd"
    case $TOOL in
        duplo)
            cd "$D" && snakemake --profile workflow/profiles/hpc/ --configfile config/titrations/apr15.yaml \
                --config reads="$rd" run_id=k$k output="$OUT/" seq_edit_frac=0.175 --cores $T \
                --set-threads similarity_cluster_all=10 merge_loop=10 anchor_similarity_cluster_all=8 anchor_merge_loop=8 ;;
        telsvirus)
            cd "$TELSVIRUS_REPO" && snakemake --profile workflow/profiles/hpc/ \
                --configfile "$D/config/telsvirus/titrations/apr15.yaml" \
                --config reads="$rd" run_id=k$k output="$OUT/" email="$NCBI_EMAIL" --cores $T --until deduplicate \
                --resources blat_slots=1 --set-resources blat_clustered_reads:blat_slots=1 ;;
        picard|samtools|fastdup)
            minimap2 -ax map-ont -R "@RG\tID:k$k\tSM:k$k\tPL:ONT" -t $T "$D/resources/all_prrsv.genomes.fna" "$fq" 2>/dev/null \
                | samtools sort -@ $T -o "$wd/sorted.bam" - && samtools index "$wd/sorted.bam" || return 1
            case $TOOL in
                picard) picard MarkDuplicates I="$wd/sorted.bam" O="$wd/marked.bam" M="$wd/metrics.txt" || return 1 ;;
                fastdup) timeout "${FASTDUP_TIMEOUT:-14400}" "${FASTDUP_BIN:-fastdup}" --input "$wd/sorted.bam" --output "$wd/marked.bam" \
                             --metrics "$wd/metrics.txt" --num-threads $T || return 1 ;;
                *) samtools markdup "$wd/sorted.bam" "$wd/marked.bam" || return 1 ;;
            esac
            samtools view -h -F 0x400 -b "$wd/marked.bam" | samtools fastq - 2>/dev/null | bgzip -@ $T -c > "$wd/dedup.fastq.gz" ;;
        pbmarkdup)
            pbmarkdup "$fq" "$wd/pbmd.fq.gz" --clobber -j $T ;;
    esac
}
cgroup_peak() {  # bytes: memory high-water mark of the enclosing step cgroup (v2 or v1)
    local p d
    p=$(awk -F: '$1=="0"{print $3}' /proc/self/cgroup)
    if [ -n "$p" ]; then
        d=/sys/fs/cgroup$p
        while [ "$d" != /sys/fs/cgroup ] && [[ "$(basename "$d")" != step_* ]]; do d=$(dirname "$d"); done
        [ -r "$d/memory.peak" ] && { cat "$d/memory.peak"; return; }
    fi
    p=$(awk -F: '$2 ~ /(^|,)memory(,|$)/{print $3}' /proc/self/cgroup)
    d=/sys/fs/cgroup/memory$p
    while [ "$d" != /sys/fs/cgroup/memory ] && [[ "$(basename "$d")" != step_* ]]; do d=$(dirname "$d"); done
    [ -r "$d/memory.max_usage_in_bytes" ] && cat "$d/memory.max_usage_in_bytes" || echo NA
}
export -f run_one cgroup_peak; export TOOL OUT T D
log "job ${SLURM_JOB_ID:-local} on $(hostname) tool=$TOOL"
for k in $KS; do
    rd=$B/reads/k$k; fq=$rd/bench/bench.fastq.gz
    [ -s "$fq" ] || { echo "no subsample k$k, skipped"; continue; }
    log "=== $TOOL k$k"
    # --acctg-freq=task=1 samples the step's process-tree RSS every second (the default, 60 s, misses
    # short runs); sacct MaxRSS is the memory figure reported. The cgroup peak includes page cache
    # (an upper bound); /usr/bin/time %M is the largest single process (a lower bound).
    srun --ntasks=1 --cpus-per-task=$T --job-name=k$k --acctg-freq=task=1 \
        /usr/bin/time -f '%e\t%M' -o "$OUT/k$k.time" bash -c "run_one $k $rd $fq; rc=\$?; cgroup_peak > $OUT/k$k.cgpeak; exit \$rc" \
        > "$OUT/k$k.log" 2>&1
    rc=$?
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' $TOOL $k $((2**10#$k)) "$(tail -1 "$OUT/k$k.time")" $rc \
        "$(cat "$OUT/k$k.cgpeak" 2>/dev/null || echo NA)" >> "$TIMES"
done
sleep 5   # let the last step's accounting record land
sacct -j "${SLURM_JOB_ID:?}" --format=JobName%12,Elapsed,ElapsedRaw,MaxRSS,AveRSS,State -P > "$OUT/sacct.tsv"
log "done -> $TIMES, $OUT/sacct.tsv"
