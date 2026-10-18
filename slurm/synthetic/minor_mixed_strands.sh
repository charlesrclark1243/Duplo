#!/bin/bash
#SBATCH --job-name=synth_minor_mixed_strands
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Minor haplotypes on reads from both strands, coordinate-based side (Supplementary Note S11): the
# minor-haplotype reads all lie on the forward strand, so a grouping by 5' position and strand has
# only one strand's start positions on the 9.2 kb genome and merges about half of all molecules.
# This reruns the coordinate-based grouping on reads of which a seeded random half is
# reverse-complemented (names and truth unchanged): alignment to the major haplotype, Picard,
# score_minor and score_alleles exactly as run_condition.sh does. Run minor_haplotypes.sh first.
# Output: results/minor_haplotypes/mixed_strands/runs/<condition>/summary.tsv.
#   sbatch --array=0-27%3 slurm/synthetic/minor_mixed_strands.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
source "$DUPLO_REPO/slurm/synthetic/common.sh"
activate "$BENCH_ENV"
HERE=$SYN/minor_haplotypes
ROOT=$DUPLO_REPO/results/minor_haplotypes
mapfile -t CONDS < <(ls "$ROOT/runs" | sort)
COND=${CONDS[${SLURM_ARRAY_TASK_ID:?run as an array: --array=0-27%3}]}
D=$ROOT/data/$COND
RUN=$ROOT/mixed_strands/runs/$COND
T=${SLURM_CPUS_PER_TASK:-4}
[ -s "$RUN/summary.tsv" ] && { log "$COND: already done"; exit 0; }
mkdir -p "$RUN/reads" "$RUN/coord"
DIV=${COND#div}; DIV=${DIV%%_*}
PCT=${COND##*_minor}; FRAC=$(python3 -c "print($PCT/100)")
REF=$D/fragments.fa.ref.fa
cd "$DUPLO_REPO"
rm -f "${RUN:?}/summary.tsv.part"
for tag in acc090 acc095 acc099; do
    fq=$RUN/reads/$tag.fq.gz
    [ -s "$fq" ] || python3 "$SYN/mix_strands.py" --in "$D/$tag/dedup.fq.gz" --out "$fq" --seed 2026
    [ -s "$RUN/coord/$tag.sorted.bam.bai" ] || THREADS=$T bash "$SYN/markdup.sh" "$fq" "$RUN/coord/$tag" "$REF" align
    [ -s "$RUN/coord/$tag.picard_dups.txt" ] || THREADS=$T bash "$SYN/markdup.sh" - "$RUN/coord/$tag" "$REF" picard
    label=$(printf '%s\t%s\t%s' "$DIV" "$FRAC" "$tag")
    python3 "$HERE/score_minor.py" --truth "$D/$tag/truth.tsv" --snps "$D/fragments.fa.snps.tsv" \
        --partition coord --input "$RUN/coord/$tag.sorted.bam" --label "$label" \
        --summary "$RUN/summary.tsv.part" --prefix "$RUN/$tag"
    python3 "$HERE/score_alleles.py" --truth "$D/$tag/truth.tsv" --snps "$D/fragments.fa.snps.tsv" \
        --input-bam "$RUN/coord/$tag.sorted.bam" --output-bam "$RUN/coord/$tag.picard.bam" --partition coord \
        --label "$label" --summary "$RUN/summary.tsv.part"
done
mv "$RUN/summary.tsv.part" "$RUN/summary.tsv"
log "$COND done"
