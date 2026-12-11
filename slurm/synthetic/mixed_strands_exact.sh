#!/bin/bash
#SBATCH --job-name=mixed_exact
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=160gb
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# The six exact-matching methods (FASTX Collapser, CD-HIT-DUP, seqkit rmdup, BBTools Clumpify, TrieDedup,
# fastq-dupaway) on the mixed-orientation datasets enrich-viral-4/5/6 (added 2026-12-05), with the commands and
# settings of the main benchmark: run_full_1m.sh --profile hpc --setting moderate --baselines-only, as
# slurm/synthetic/full1m.sh ran them on the forward-strand datasets. pbmarkdup was already run on these reads by
# mixed_strands_seed.sh. Their clusters.json files are linked into the seed's baselines/ next to pbmarkdup's,
# and the mixed-orientation scores are recomputed (previous files kept as *.before_exact.tsv).
# Output: results/mixed_strands/s<seed>/exact_matching/ (run), crop0/SCORES.tsv, crop0/SCORES_dupclass.tsv
#   sbatch slurm/synthetic/mixed_strands_exact.sh 2027
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
SEED="${1:?usage: mixed_strands_exact.sh <seed>}"
activate "$BENCH_ENV"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
M=$DUPLO_REPO/results/mixed_strands/s$SEED; OUT=$M/crop0; E=$M/exact_matching
RUN_ID=mixed_strands_s${SEED}_crop0; BLAT_DIR=$TELSVIRUS_REPO/results/strand_mixed_blat/$RUN_ID
[ -d "$BLAT_DIR" ] || die "no TELSVirus run $BLAT_DIR"
for a in acc090 acc095 acc099; do [ -s "$M/dataset/$a/dedup.fq.gz" ] && [ -s "$M/dataset/$a/truth.tsv" ] || die "no $M/dataset/$a"; done
log "seed $SEED on $(hostname): exact-matching methods on $M/dataset"
# run_full_1m.sh writes to $OUTDIR/<setting>/; its own last step (merging scores into an existing SCORES.tsv)
# exits 1 here by design, since there is none: scoring is done below. SCORE_ONLY=1 skips the (24 h) run.
[ "${SCORE_ONLY:-0}" = 1 ] || DATASET=$M/dataset OUTDIR=$E bash "$SYN/run_full_1m.sh" --profile hpc --setting moderate --baselines-only --exclude pbmarkdup \
    > "$M/exact_matching.log" 2>&1 || log "run_full_1m.sh exited $? (see $M/exact_matching.log)"
n=0
for f in "$E"/moderate/baselines/*_{fastx,cdhitdup,seqkit,clumpify,triededup,dupaway}_*; do
    [ -e "$f" ] || continue; ln -sf "$(readlink -f "$f")" "$M/baselines/$(basename "$f")"; n=$((n+1))
done
log "linked $n exact-matching output files into $M/baselines"
[ "$n" -gt 0 ] || die "no exact-matching outputs in $E/moderate/baselines"
for f in SCORES.tsv SCORES_dupclass.tsv; do [ -e "$OUT/${f%.tsv}.before_exact.tsv" ] || cp -p "$OUT/$f" "$OUT/${f%.tsv}.before_exact.tsv"; done
python3 "$SYN/score_full_1m.py" --dataset "$M/dataset" --markdup-dir "$M/markdup" \
    --duplo-dir "$OUT/duplo/mixed" --blat-dir "$BLAT_DIR" --baselines-dir "$M/baselines" \
    --tsv "$OUT/SCORES.tsv" > "$OUT/SCORES.txt" || log "score_full_1m.py failed"
python3 "$SYN/score_dup_class.py" --dataset "$M/dataset" --duplo-dir "$OUT/duplo/mixed" \
    --blat-dir "$BLAT_DIR" --baselines-dir "$M/baselines" --bam-dir "$M/markdup" \
    --tsv "$OUT/SCORES_dupclass.tsv" || die "duplicate classification scoring failed"
log "done"
