#!/bin/bash
#SBATCH --job-name=dev_full_1m_fastuniq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# FastUniq on the full 1M synthetic dataset (moderate only: it has no tunable parameter -- its
# options are input/output/naming only).
#
# Two constraints, both handled explicitly rather than silently:
#   * paired-end only: the SAME file is given as both mates, so "duplicate pair" reduces exactly
#     to "duplicate read".
#   * reads of at most 1998 bp (tested: 1998 passes, 1999 aborts the whole run): longer reads
#     (~0.3% here) are withheld from FastUniq and counted as KEPT, i.e. not deduplicated -- the
#     same treatment TELSVirus gives reads over 5 kb.
# Like every other baseline, it runs on the IUPAC->N normalised reads.
#   sbatch slurm/dev/full_1m_fastuniq.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
DATASET=$DATA_DIR/Synth_rampsim_v2
OUT=results/full_1m/moderate/baselines
W=$OUT/work_fastuniq
MAXLEN=1998
mkdir -p "$W"

run_acc() {
    local acc=$1 d="$W/$acc"
    mkdir -p "$d"
    zcat "$DATASET/$acc/dedup.fq.gz" | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$d/norm.fastq"
    # split by length: FastUniq gets <= MAXLEN; longer reads bypass it and are kept
    awk -v L=$MAXLEN -v s="$d/short.fastq" -v l="$d/long.fastq" \
        '{ r[NR%4]=$0 } NR%4==0 { out = (length(r[2]) <= L) ? s : l;
                                  print r[1] "\n" r[2] "\n" r[3] "\n" $0 > out }' "$d/norm.fastq"
    touch "$d/long.fastq"
    echo "$acc: $(( $(wc -l < "$d/short.fastq") / 4 )) reads to FastUniq, $(( $(wc -l < "$d/long.fastq") / 4 )) longer than $MAXLEN bp kept as-is"
    printf "%s\n%s\n" "$d/short.fastq" "$d/short.fastq" > "$d/list.txt"
    fastuniq -i "$d/list.txt" -t q -o "$d/fu_1.fastq" -p "$d/fu_2.fastq" -c 0 > "$d/fastuniq.log" 2>&1 \
        || { echo "$acc: FastUniq FAILED (see $d/fastuniq.log)"; return 1; }
    cat "$d/fu_1.fastq" "$d/long.fastq" > "$d/survivors.fastq"
    python3 experiments/synthetic/baselines/adapters.py --tool fastuniq --reads "$d/norm.fastq" \
        --survivors "$d/survivors.fastq" --out-prefix "$OUT/${acc}_fastuniq"
}

rc=0
for acc in acc090 acc095 acc099; do run_acc $acc & done
for j in $(jobs -p); do wait $j || rc=1; done
[ $rc -eq 0 ] || { echo "FastUniq failed on at least one accuracy"; exit 1; }

# Merge FastUniq's rows into the moderate SCORES_BASE.tsv (every other tool excluded, so its
# rows are kept), then rebuild the moderate SCORES.tsv.
python experiments/synthetic/score_full_1m.py \
  --dataset $DATASET \
  --markdup-dir none --duplo-dir none \
  --baselines-dir $OUT \
  --exclude picard,samtools,fastdup,duplo,telsvirus,pbmarkdup,seqkit,cdhitdup,dupaway,fastx,clumpify,triededup \
  --tsv results/full_1m/moderate/SCORES_BASE.tsv > /dev/null || exit 1
( cd results/full_1m/moderate && { head -1 SCORES_SEQ.tsv; tail -qn +2 SCORES_STEP1.tsv SCORES_BASE.tsv SCORES_SEQ.tsv; } > SCORES.tsv )
wc -l results/full_1m/moderate/SCORES_BASE.tsv results/full_1m/moderate/SCORES.tsv
awk -F'\t' '$3=="FastUniq" && $2=="overall"' results/full_1m/moderate/SCORES_BASE.tsv
