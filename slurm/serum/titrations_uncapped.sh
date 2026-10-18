#!/bin/bash
#SBATCH --job-name=serum_titrations_uncapped
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16gb
#SBATCH --time=0-12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Genome fraction and mean depth of MN073106.1 without samtools mpileup's depth cap (-d 0), for every
# arm of the serum series (Supplementary Table S11). slurm/serum/titrations.sh scores the same reads
# with the default cap of 8,000; this reruns its target scoring on the reads each arm's provenance
# file names, changing only the cap (panel MN073106.1, soft-clip cutoff 1.00, no host removal).
# A point already scored is skipped, so a rerun only adds what is missing.
# Output: results/experiments/titrations/uncapped/uncapped.tsv (and the per-point depth tracks).
#   sbatch slurm/serum/titrations_uncapped.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
REF=results/experiments/titrations/targets
OUT=results/experiments/titrations/uncapped
for s in apr03 apr07 apr15; do
    mkdir -p "$OUT/$s"
    for arm in ${ARMS:-pre_dedup duplo blat picard samtools pbmarkdup}; do
        for p in "$REF/$s/${arm}"_bc0?.provenance; do
            [ -e "$p" ] || { log "no provenance for $s $arm"; continue; }
            pfx=$(basename "$p" .provenance)
            reads=$(awk -F'\t' '$1=="reads"{print $2}' "$p")
            [ -s "$OUT/$s/${pfx}_depth.tsv" ] && continue
            log "$s $pfx"
            ./experiments/common/viral_targets.sh --reads "$reads" \
                --viral-genomes resources/MN073106.1.fna \
                --strain-db resources/strain_db.tsv \
                --outdir "$OUT/$s" --prefix "$pfx" \
                --threads "${SLURM_CPUS_PER_TASK:-8}" --sftclp-cutoff 1.00 \
                --pileup-max-depth 0 \
                > "$OUT/$s/${pfx}_targets.log" 2>&1 \
                || log "FAILED $s $pfx"
        done
    done
done

# One row per arm and point: mean depth and genome fraction over the 15,072 bp of MN073106.1.
python3 - "$OUT" <<'PY'
import sys, glob, os
out = sys.argv[1]; L = 15072
with open(os.path.join(out, "uncapped.tsv"), "w") as o:
    o.write("Sample\tTitration\tTool\tMeanDepth\tGenomeFrac\n")
    for f in sorted(glob.glob(os.path.join(out, "*", "*_bc0?_depth.tsv"))):
        s = f.split(os.sep)[-2]
        tool, bc = os.path.basename(f)[:-len("_depth.tsv")].rsplit("_", 1)
        tot = cov = 0
        for line in open(f):
            d = int(line.split("\t")[2]); tot += d; cov += d > 0
        o.write(f"{s}\t{bc}\t{tool}\t{tot/L:.4f}\t{100*cov/L:.4f}\n")
PY
log "done -> $OUT/uncapped.tsv ($(($(wc -l < "$OUT/uncapped.tsv") - 1)) rows)"
