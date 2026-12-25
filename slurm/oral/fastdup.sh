#!/bin/bash
#SBATCH --job-name=oral_fastdup
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# FastDup on the 144 oral fluid samples, added to existing oral results so that they, like the simulated and
# serum ones, include all three reference-based methods. Nothing else is rerun:
#   1. backs up the oral result tables to results/experiments/oral/before_fastdup_20261202/
#   2. links Picard MarkDuplicates' sorted BAMs (minimap2 -ax map-ont with @RG, the alignment markdup_fastq
#      would build) into the fastdup work directory, so FastDup marks exactly the alignment Picard marked
#   3. slurm/oral/rel_abundances.sh (now with fastdup): every other arm is cached per sample and only
#      merged again; fastdup is marked, then host removal, viral alignment, target statistics
#   4. slurm/oral/species.sh with the existing species table (offline): Table 2 rows and Table S11
#   5. checks that every non-FastDup row of the rebuilt tables equals its backup
#   sbatch slurm/oral/fastdup.sh
set -uo pipefail
source "${DUPLO_REPO:-${SLURM_SUBMIT_DIR:-.}}/slurm/env.sh"
cd "$DUPLO_REPO" || die "cannot cd to $DUPLO_REPO"
ORAL=results/experiments/oral
BK=$ORAL/before_fastdup_20261202
log "on $(hostname); Duplo $(git rev-parse --short HEAD)"

# 1. backups (the small tables only; per-sample alignments are cached and unchanged)
if [ ! -d "$BK" ]; then
    mkdir -p "$BK/species"
    find "$ORAL" -maxdepth 1 -type f -exec cp -p {} "$BK/" \; || die "backup failed"
    find "$ORAL/oral_samples" -maxdepth 1 -type f -name 'on_target_*.tsv' -exec cp -p {} "$BK/" \;
    rsync -a --exclude 'detection_support/oral_cov*_accession.tsv' "$ORAL/species/" "$BK/species/" || die "backup failed"
fi

# 2. Picard's alignments for FastDup
P=$ORAL/oral_samples/picard; F=$ORAL/oral_samples/fastdup
mkdir -p "$F"
n=0
for b in "$P"/*.sorted.bam; do
    s=$(basename "$b" .sorted.bam)
    [ -e "$F/$s.sorted.bam" ] || ln -s "$(readlink -f "$b")" "$F/$s.sorted.bam"
    [ -e "$F/$s.sorted.bam.bai" ] || [ ! -e "$b.bai" ] || ln -s "$(readlink -f "$b.bai")" "$F/$s.sorted.bam.bai"
    n=$((n + 1))
done
[ "$n" -eq 144 ] || die "expected 144 Picard BAMs, found $n"
activate "$BENCH_ENV"
command -v "$FASTDUP_BIN" >/dev/null || die "FastDup not found: $FASTDUP_BIN"
log "FastDup: $FASTDUP_BIN"

# 3-4
SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-32} bash slurm/oral/rel_abundances.sh || die "rel_abundances.sh failed"
SPECIES_DB=$ORAL/species_map/strain_db.species.tsv bash slurm/oral/species.sh || die "species.sh failed"

# 5. other arms unchanged?
python3 - "$BK" "$ORAL" <<'PY'
import csv, sys, os
bk, oral = sys.argv[1:]
def rows(p, key):
    with open(p) as f:
        return {tuple(r[k] for k in r if k): r for r in csv.DictReader(f, delimiter="\t") if r.get(key, "").lower() != "fastdup"}
bad = 0
for name, key in [("titrations.tsv", "Tool"), ("metrics_long.tsv", "Tool")]:
    a, b = rows(f"{bk}/{name}", key), rows(f"{oral}/{name}", key)
    same = set(a) == set(b)
    print(f"{name}: non-FastDup rows identical: {same} ({len(a)} before, {len(b)} after)"); bad += not same
for name in ["oral_detection_vs_removal_table.tsv", "detection_support/detection_support.tsv"]:
    a, b = f"{bk}/species/{name}", f"{oral}/species/{name}"
    if os.path.exists(a) and os.path.exists(b):
        old = [l for l in open(a)]; new = [l for l in open(b) if "fastdup" not in l.lower() and "FastDup" not in l]
        print(f"species/{name}: lines without FastDup identical to backup: {sorted(old) == sorted(new)}")
sys.exit(1 if bad else 0)
PY
[ $? -eq 0 ] || log "WARNING: a non-FastDup row changed; compare with $BK"
log done
