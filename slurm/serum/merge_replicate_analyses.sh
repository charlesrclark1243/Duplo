#!/bin/bash
#SBATCH --job-name=tls_merge_replicate_analyses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Merges the per-replicate TELSVirus results of titrations_replicate.sh (apr03, apr07, apr15) into the
# shared serum tables (experiments/titrations/merge_replicate_analyses.py: read metrics and quality
# filter; the tables are backed up first and only the TELSVirus rows replaced), then builds the combined
# uncapped table, results/experiments/titrations/uncapped_telsvirus_bcfix/telsvirus_uncapped.tsv.
# Run after all three titrations_replicate.sh jobs. See slurm/serum/REPLICATE_ANALYSES.md.
#   sbatch slurm/serum/merge_replicate_analyses.sh
set -euo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO"
activate "$BENCH_ENV"
python3 experiments/titrations/merge_replicate_analyses.py

OUT=results/experiments/titrations/uncapped_telsvirus_bcfix
# One row per point: mean depth and genome fraction over the 15,072 bp of MN073106.1.
python3 - "$OUT" <<'EOF'
import sys, glob, os
out = sys.argv[1]; L = 15072
with open(os.path.join(out, "telsvirus_uncapped.tsv"), "w") as o:
    o.write("Sample\tTitration\tMeanDepth\tGenomeFrac\n")
    for f in sorted(glob.glob(os.path.join(out, "*", "blat_bc*_depth.tsv"))):
        s = f.split(os.sep)[-2]; bc = os.path.basename(f).split("_")[1]
        tot = cov = 0
        for line in open(f):
            d = int(line.split("\t")[2]); tot += d; cov += d > 0
        o.write(f"{s}\t{bc}\t{tot/L:.4f}\t{100*cov/L:.4f}\n")
EOF
echo done
