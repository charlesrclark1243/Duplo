#!/bin/bash
#SBATCH --job-name=serum_clip_check
#SBATCH --partition=hpg-default
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=0-12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Why serum reads score ~0.74 under 1 - normalized edit distance but ~0.89 under BLAST identity:
# for every dilution point, how much of each read (Duplo's trimmed input) and each Duplo consensus
# minimap2 soft-clips against MN073106.1, and what the clipped ends (>= 50 bp) are: barcode remnant
# (edlib search of the TELSVirus barcode set), chimera (the read has a supplementary PRRSV alignment),
# swine (minimap2 to Sus scrofa), another virus (minimap2 to the viral panel), or unmapped.
# Output: results/serum_clip_check/<apr>_<bc>_{reads,cons}.tsv, *_segments.paf, summary.tsv
#   sbatch -A <account> --qos <qos> --mail-user=<you> slurm/serum/clip_check.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
REF=resources/MN073106.1.fna
HOST=resources/hosts/Sus_Scrofa_ref_genome.fna.gz
VIR=resources/allvirusgenomes_poly-a_removed_hand_edit.fasta
BC=$TELSVIRUS_REPO/resources/test/RapidBarcode.fasta
OUT=results/serum_clip_check
T=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$OUT"
TMP=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/clip.XXXX")
check_telsvirus_barcodes 2>/dev/null || true
grep -q '^>' "$BC" || die "barcode FASTA $BC is not a FASTA (LFS pointer?)"
log "indexing host and viral panel"
minimap2 -x map-ont -t "$T" -d $TMP/host.mmi $HOST 2>/dev/null || die "host index"
minimap2 -x map-ont -t "$T" -d $TMP/vir.mmi $VIR 2>/dev/null || die "viral index"
for apr in apr03 apr07 apr15; do for bc in bc01 bc02 bc03 bc04 bc05 bc06 bc07 bc08 bc09; do
    d=results/titrations/$apr
    [ -s $d/${bc}_trimmed.fastq.gz ] || continue
    log "=== $apr $bc"
    zcat $d/${bc}_dedup.fastq.gz | awk 'NR%4==1{split($1,a," "); k=(a[1]~/_cons[0-9]+$/)} k' > $TMP/cons.fq
    for kind in reads cons; do
        in=$d/${bc}_trimmed.fastq.gz; [ $kind = cons ] && in=$TMP/cons.fq
        minimap2 -ax map-ont --secondary=no -t "$T" $REF $in 2>/dev/null > $TMP/$kind.sam
        python3 experiments/titrations/serum_clip_check.py --sam $TMP/$kind.sam --ref $REF --barcodes $BC \
            --tsv $OUT/${apr}_${bc}_${kind}.tsv --segments $TMP/${kind}_seg.fa --threads "$T" || die "check $apr $bc $kind"
        # classify clipped segments: best hit to swine or to the viral panel (PRRSV accessions included)
        minimap2 -x map-ont --secondary=no -t "$T" $TMP/host.mmi $TMP/${kind}_seg.fa 2>/dev/null | awk -v OFS='\t' '{print $0,"host"}' > $TMP/seg.paf
        minimap2 -x map-ont --secondary=no -t "$T" $TMP/vir.mmi $TMP/${kind}_seg.fa 2>/dev/null | awk -v OFS='\t' '{print $0,"viral"}' >> $TMP/seg.paf
        cut -f1,6,10,11,12,$(( $(head -1 $TMP/seg.paf | awk -F'\t' '{print NF}') )) $TMP/seg.paf > $OUT/${apr}_${bc}_${kind}_segments.paf
        grep -c '^>' $TMP/${kind}_seg.fa > $OUT/${apr}_${bc}_${kind}_nseg.txt
    done
done; done
rm -rf "${TMP:?}"
log "done"
