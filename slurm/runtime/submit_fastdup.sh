#!/bin/bash
# FastDup in the nested runtime benchmark (added 2026-12-03, after submit_nested.sh had run): one bench.sh job
# per seed and size group, with the settings and time limits of the Picard MarkDuplicates jobs. The subsamples
# already exist (prep_nested.sh), so there is no dependency. Job ids are appended to jobs.tsv.
# submit_nested.sh has included FastDup since 2026-12-03: do not run this after it.
#   bash slurm/runtime/submit_fastdup.sh        (from the repository root)
set -euo pipefail
cd "${DUPLO_REPO:-$(pwd)}"
R=results/runtime_bench_nested
# Account, QOS and e-mail come from SBATCH_ACCOUNT, SBATCH_QOS, SBATCH_MAIL_USER/TYPE (see slurm/env.sh).
# One node type for every job: RUNTIME_PARTITION (the paper's runs: HiPerGator hpg-turin).
COMMON=(${RUNTIME_PARTITION:+-p "$RUNTIME_PARTITION"})
for s in ${SEEDS:-2026 2027 2028}; do
    for g in 24 23 22 17_21; do
        case $g in 17_21) ks="17 18 19 20 21"; t=1-00:00:00 ;; 24) ks=$g; t=2-00:00:00 ;; *) ks=$g; t=1-00:00:00 ;; esac
        d=$R/s$s/g$g; mkdir -p "$d"; ln -sfn ../reads "$d/reads"
        for k in $ks; do [ -s "$R/s$s/reads/k$k/bench/bench.fastq.gz" ] || { echo "missing subsample s$s k$k" >&2; exit 1; }; done
        id=$(BENCH_DIR=$d BENCH_KS="$ks" sbatch --parsable ${COMMON[@]+"${COMMON[@]}"} --time=$t \
            --job-name=rtb_fastdup_s${s}_g$g slurm/runtime/bench.sh fastdup)
        printf '%s\t%s\tfastdup\t%s\t-\n' $id $s $g >> $R/jobs.tsv
        echo "s$s g$g -> $id"
    done
done
