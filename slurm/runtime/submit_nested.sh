#!/bin/bash
# Runtime and memory benchmark, nested design: submits everything (run from the repository root).
#   NCBI_EMAIL=you@example.org bash slurm/runtime/submit_nested.sh
# Per seed (2026, 2027, 2028): prep_nested.sh draws nested subsamples 2^17..2^24 of the 26-library
# pool into results/runtime_bench_nested/s<seed>/reads/. Then one bench.sh job per tool and size
# group (k17-k21 together, k22, k23, k24 alone), each in its own folder s<seed>/g<group>/ whose
# reads/ links to ../reads, because bench.sh rewrites <dir>/<tool>/time.tsv and sacct.tsv per job.
# TELSVirus: its BLAT step writes all-vs-all PSL files that reached 3.1 TB in 5 h at 2^23 (shared
# group quota), so the TELSVirus 2^22 and 2^23 jobs run one at a time in a dependency chain, its
# 2^23 jobs for seeds 2027/2028 run only if seed 2026's 2^23 job succeeds, and 2^24 is not run.
# Job ids go to results/runtime_bench_nested/jobs.tsv.
set -euo pipefail
cd "${DUPLO_REPO:-$(pwd)}"
[ -n "${NCBI_EMAIL:-}" ] || { echo "set NCBI_EMAIL" >&2; exit 1; }
R=results/runtime_bench_nested
SEEDS="${SEEDS:-2026 2027 2028}"
# Account, QOS and e-mail come from SBATCH_ACCOUNT, SBATCH_QOS, SBATCH_MAIL_USER/TYPE (see slurm/env.sh).
# One node type for every job: RUNTIME_PARTITION (the paper's runs: HiPerGator hpg-turin).
COMMON=(${RUNTIME_PARTITION:+-p "$RUNTIME_PARTITION"})
JOBS=$R/jobs.tsv
mkdir -p "$R" logs
[ -e "$JOBS" ] || printf 'jobid\tseed\ttool\tgroup\tdepends\n' > "$JOBS"

declare -A PREP
for s in $SEEDS; do
    mkdir -p "$R/s$s/reads"
    PREP[$s]=$(BENCH_DIR=$R/s$s BENCH_SEED=$s sbatch --parsable ${COMMON[@]+"${COMMON[@]}"} \
        --job-name=rtb_prep_s$s slurm/runtime/prep_nested.sh)
    printf '%s\t%s\tprep\t-\t-\n' "${PREP[$s]}" $s >> "$JOBS"
done

sub() {  # <seed> <tool> <group> <time> <dependency>
    local s=$1 tool=$2 g=$3 t=$4 dep=$5 d=$R/s$1/g$3 ks id
    case $g in 17_21) ks="17 18 19 20 21" ;; *) ks=$g ;; esac
    mkdir -p "$d"; ln -sfn ../reads "$d/reads"
    id=$(BENCH_DIR=$d BENCH_KS="$ks" NCBI_EMAIL=$NCBI_EMAIL sbatch --parsable ${COMMON[@]+"${COMMON[@]}"} \
        --time=$t --dependency=$dep --job-name=rtb_${tool}_s${s}_g$g slurm/runtime/bench.sh $tool)
    printf '%s\t%s\t%s\t%s\t%s\n' $id $s $tool $g $dep >> "$JOBS"
    echo $id
}

# Longest jobs first (submission order breaks priority ties once the prep jobs finish).
for s in $SEEDS; do sub $s duplo 24 4-00:00:00 afterok:${PREP[$s]} >/dev/null; done
T0=$(sub 2026 telsvirus 23 4-00:00:00 afterok:${PREP[2026]})
for s in $SEEDS; do sub $s duplo 23 4-00:00:00 afterok:${PREP[$s]} >/dev/null; done
for s in $SEEDS; do sub $s pbmarkdup 24 4-00:00:00 afterok:${PREP[$s]} >/dev/null; done
for s in $SEEDS; do sub $s duplo 22 3-00:00:00 afterok:${PREP[$s]} >/dev/null; done
for s in $SEEDS; do sub $s pbmarkdup 23 2-00:00:00 afterok:${PREP[$s]} >/dev/null; done
for s in $SEEDS; do
    sub $s duplo 17_21 2-00:00:00 afterok:${PREP[$s]} >/dev/null
    sub $s telsvirus 17_21 2-00:00:00 afterok:${PREP[$s]} >/dev/null
    for tool in picard samtools fastdup; do   # fastdup added 2026-12-03 (slurm/runtime/submit_fastdup.sh)
        sub $s $tool 24 2-00:00:00 afterok:${PREP[$s]} >/dev/null
        sub $s $tool 23 1-00:00:00 afterok:${PREP[$s]} >/dev/null
        sub $s $tool 22 1-00:00:00 afterok:${PREP[$s]} >/dev/null
        sub $s $tool 17_21 1-00:00:00 afterok:${PREP[$s]} >/dev/null
    done
    sub $s pbmarkdup 22 1-00:00:00 afterok:${PREP[$s]} >/dev/null
    sub $s pbmarkdup 17_21 1-00:00:00 afterok:${PREP[$s]} >/dev/null
done

# TELSVirus chain, one large run at a time: k23 s2026 -> k22 s2026 -> k22 s2027 -> k22 s2028
# -> k23 s2027 (also needs k23 s2026 OK) -> k23 s2028 (also needs k23 s2026 OK).
prev=$T0
for s in $SEEDS; do
    prev=$(sub $s telsvirus 22 3-00:00:00 afterany:$prev,afterok:${PREP[$s]})
done
for s in $SEEDS; do
    [ $s = 2026 ] && continue
    prev=$(sub $s telsvirus 23 4-00:00:00 afterany:$prev,afterok:$T0,afterok:${PREP[$s]})
done
echo "submitted $(($(wc -l < "$JOBS") - 1)) jobs; ids in $JOBS"
