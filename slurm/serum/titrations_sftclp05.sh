#!/bin/bash
#SBATCH --job-name=serum_titrations_sftclp05
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=32gb
#SBATCH --time=0-08:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Serum-series target stats (main-text Figure 3) rescored at the TELSVirus pipeline's default
# soft-clip cutoff of 0.5 instead of the 1.00 the paper's run used (slurm/serum/titrations.sh). Checks
# what the cutoff does to them (Supplementary Note S9), in particular to the replicate 2 bc09 jackpot (~57% soft-clipped).
# Same reads (each arm's .provenance), panel MN073106.1, cap 8000, no host removal; only the cutoff
# differs. Writes sftclp05_vs_10.tsv: per arm and point, mean depth and genome fraction at both.
#   sbatch slurm/serum/titrations_sftclp05.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
REF=results/experiments/titrations/targets
OUT=results/experiments/titrations/sftclp05_20261011
for s in apr03 apr07 apr15; do
    mkdir -p "$OUT/$s"
    for arm in pre_dedup duplo blat picard samtools; do
        for p in $REF/$s/${arm}_bc0?.provenance; do
            pfx=$(basename "$p" .provenance)
            reads=$(awk -F'\t' '$1=="reads"{print $2}' "$p")
            [ -s "$OUT/$s/${pfx}_depth.tsv" ] && continue
            echo "=== $s $pfx $(date +%T)"
            ./experiments/common/viral_targets.sh --reads "$reads" \
                --viral-genomes resources/MN073106.1.fna \
                --strain-db resources/strain_db.tsv \
                --outdir "$OUT/$s" --prefix "$pfx" \
                --threads "${SLURM_CPUS_PER_TASK:-8}" --sftclp-cutoff 0.5 \
                > "$OUT/$s/${pfx}_targets.log" 2>&1 \
                || echo "FAILED $s $pfx"
        done
    done
done

# Mean depth and genome fraction over the 15,072 bp of MN073106.1, from each run's depth track.
python3 - "$REF" "$OUT" <<'EOF'
import sys, glob, os
ref, out = sys.argv[1:]; L = 15072
def stats(f):
    tot = cov = 0
    for line in open(f):
        d = int(line.split("\t")[2]); tot += d; cov += d > 0
    return tot / L, 100 * cov / L
with open(os.path.join(out, "sftclp05_vs_10.tsv"), "w") as o:
    o.write("titration\tarm\tbarcode\tdepth_10\tgf_10\tdepth_05\tgf_05\n")
    for f in sorted(glob.glob(os.path.join(out, "*", "*_bc0?_depth.tsv"))):
        s = f.split(os.sep)[-2]; pfx = os.path.basename(f)[:-len("_depth.tsv")]
        arm, bc = pfx.rsplit("_", 1)
        d10, g10 = stats(os.path.join(ref, s, os.path.basename(f)))
        d05, g05 = stats(f)
        o.write(f"{s}\t{arm}\t{bc}\t{d10:.2f}\t{g10:.3f}\t{d05:.2f}\t{g05:.3f}\n")
EOF
echo "done $(date)"
