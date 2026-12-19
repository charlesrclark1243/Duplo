#!/bin/bash
#SBATCH --job-name=seqkit_strand_check
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=08:00:00
#SBATCH --partition=hpg-default
#SBATCH --constraint=rome
#SBATCH --account=boucher
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=cclark9@ufl.edu
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Supplementary Note S3, "Other methods": seqkit rmdup is run at its default, which compares a read
# against both strands (-P/--only-positive-strand restricts it to the forward strand). This checks
# that the strand setting changes nothing on these reads: for each of the nine enrich-viral datasets
# it runs "seqkit rmdup -s" and "seqkit rmdup -s -P" on the same input the benchmark used -- the
# IUPAC->N normalised copy made by bl_normalise in experiments/synthetic/run_full_1m.sh -- and
# compares the duplicate counts and the duplicate read sets themselves.
# Reverse-complement matching finding no additional duplicates is expected: RAmpSim emits reads in a
# consistent orientation. The original measurement was made by hand on a 50,000-read subsample
# (4,391 duplicates either way), recorded in the comment above bl_seqkit in run_full_1m.sh; this
# script repeats it on the full datasets.
# Written 2026-12-18.
# Output: ${OUT:-results/review_checks/seqkit_strand_check}/{seqkit_strand_check.tsv,<ds>_<acc>_*.txt}
#   sbatch slurm/synthetic/seqkit_strand_check.sh
#   SEEDS=s2026 ACCS=acc095 sbatch slurm/synthetic/seqkit_strand_check.sh   # one dataset
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
O=${OUT:-results/review_checks/seqkit_strand_check}
W=${TMPDIR:-/tmp}/seqkit_strand_$$
mkdir -p "$O" "$W" logs
activate "$BENCH_ENV"
command -v seqkit >/dev/null || die "seqkit not on PATH in $BENCH_ENV"
SV=$(seqkit version 2>&1 | head -1)
log "$SV"

printf 'dataset\taccuracy\treads\tdup_both_strands\tdup_forward_only\tsame_read_set\tseqkit_version\n' \
    > "$O/seqkit_strand_check.tsv"
for s in ${SEEDS:-s2026 s2027 s2028}; do
    DS=$DATA_DIR/Synth_heldout_$s
    for acc in ${ACCS:-acc090 acc095 acc099}; do
        IN=$DS/$acc/dedup.fq.gz
        [ -s "$IN" ] || { log "SKIP $s $acc: no $IN"; continue; }
        # the same IUPAC->N normalisation every baseline received (bl_normalise)
        FQ=$W/${s}_${acc}_norm.fastq
        zcat "$IN" | awk 'NR%4==2 { gsub(/[^ACGTNacgtn]/, "N") } { print }' > "$FQ" \
            || { log "FAILED to normalise $s $acc"; continue; }
        N=$(( $(wc -l < "$FQ") / 4 ))
        for mode in both fwd; do
            D=$O/${s}_${acc}_${mode}.txt
            # shellcheck disable=SC2086
            seqkit rmdup -j "${SLURM_CPUS_PER_TASK:-8}" -s $( [ "$mode" = fwd ] && echo -P ) \
                -D "$D" -o /dev/null "$FQ" > "$O/${s}_${acc}_${mode}.log" 2>&1 \
                || log "seqkit exited $? on $s $acc ($mode)"
            # seqkit omits -D entirely when nothing is duplicated: a valid zero, not a failure
            [ -f "$D" ] || : > "$D"
        done
        # -D lines are "<count>\t<comma-separated ids>"; compare the id sets, order-insensitively
        ids() { cut -f2- "$1" | tr ',' '\n' | tr -d ' ' | grep -v '^$' | sort -u; }
        CB=$(awk -F'\t' '{n+=$1-1} END{print n+0}' "$O/${s}_${acc}_both.txt")
        CF=$(awk -F'\t' '{n+=$1-1} END{print n+0}' "$O/${s}_${acc}_fwd.txt")
        if diff -q <(ids "$O/${s}_${acc}_both.txt") <(ids "$O/${s}_${acc}_fwd.txt") >/dev/null; then
            SAME=yes
        else
            SAME=NO
        fi
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$s" "$acc" "$N" "$CB" "$CF" "$SAME" "$SV" \
            >> "$O/seqkit_strand_check.tsv"
        rm -f "$FQ"
    done
done
rm -rf "$W"
column -t "$O/seqkit_strand_check.tsv"
awk -F'\t' 'NR>1 && ($4!=$5 || $6!="yes") {bad++} END{
    print (bad ? bad" dataset(s) DIFFER between strand settings" : "every dataset: identical duplicates either way")}' \
    "$O/seqkit_strand_check.tsv"
