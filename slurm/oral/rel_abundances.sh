#!/bin/bash
#SBATCH --job-name=oral_rel_abundances
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Every oral arm through the same downstream chain (Methods, Virus detection and viral composition; Table 2): Picard MarkDuplicates,
# SAMtools markdup and pbmarkdup on Duplo's preprocessed reads, then host removal, alignment to the
# full viral panel and per-target statistics for every arm; then each arm's relative-abundance
# profile, by virus through the TELSVirus accession-to-virus table. Results are cached per sample.
# Run after slurm/oral/duplo.sh and slurm/oral/telsvirus.sh. FastDup is in the arm list (slurm/oral/fastdup.sh
# ran it into the existing cache; cached arms are not recomputed).
# Output: results/experiments/oral/ (metrics, targets, oral_abundance_*).
#   sbatch slurm/oral/rel_abundances.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
PANEL=$TELSVIRUS_REPO/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta
SDB=$TELSVIRUS_REPO/resources/test/strain_db.tsv
OUT=results/experiments/oral
./experiments/titrations/run_titrations.sh \
    --duplo-dir results/oral_samples \
    --blat-reads oral_samples="$TELSVIRUS_REPO/results/oral_samples" \
    --host-genome resources/hosts/Sus_Scrofa_ref_genome.fna.gz \
    --viral-genomes "$PANEL" \
    --strain-db "$SDB" \
    --target-stats \
    --outdir $OUT \
    --threads "${SLURM_CPUS_PER_TASK:-16}" \
    --tools duplo,blat,picard,samtools,fastdup,pbmarkdup || die "run_titrations.sh failed"
python3 experiments/common/abundance_profiles.py \
    --results-dir $OUT --strain-db "$SDB" --out-prefix $OUT/oral_abundance \
    --tools pre_dedup,duplo,blat,picard,samtools,fastdup,pbmarkdup
