#!/usr/bin/env python3
"""Pick ONE reference per virus: the one whose reads align to it with the highest identity.

Rule:
    1. keep references whose breadth of coverage is strictly above --min-breadth (default 80%)
       and that have at least --min-reads aligned reads (default 100)
    2. group the survivors by virus name (strain db)
    3. per virus, take the highest mean identity
    4. break ties on correctly-aligned bases (aligned bases x identity), then read count

Why identity rather than TELSVirus's max breadth. Breadth only discriminates when references
COMPETE for reads, as they do in TELSVirus's single panel-wide alignment. Here every reference
has its own alignment, so breadth saturates: on apr03/bc01, 952 of 962 PRRSV references clear
80% and many reach 100%, and max-breadth picked JQ073567.1 -- 2,498 reads, 16th of 952 by
identity. Identity measures how well the reads fit each reference directly, independent of how
reads happen to be shared out, and on that sample identity, read count and correctly-aligned
bases all independently agreed on MN073108.1.

Why a tiebreak at all. Near-identical strains tie on identity: MN073108.1 and MN073103.1 are
both 86.43% on apr03/bc01. Correctly-aligned bases separates them (19.33 vs 19.29 Mb) using
measured fit rather than a coin.

Why --min-reads. Identity is a mean over reads, so a reference with a handful of reads can post
a high identity by chance. The breadth floor already rules most of these out on full-length
genomes, but not on short segmented references, where a few reads can cover 80%. Set
--min-reads 1 to disable.

Consequence to state in any methods section: a virus with no reference passing both floors gets
no target, and co-infecting strains of the same virus collapse to a single reference.

Input is a run_rvhaplo_perref.sh output directory: it reads bam/<acc>.bam and bam/<acc>.count.
Needs samtools on PATH (the rvhaplo env has it).

Usage:
    select_by_identity.py --outdir DIR --strain-db db.tsv [--out targets.txt] [--table t.tsv]
"""
import argparse
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True, help="run_rvhaplo_perref.sh output directory")
    ap.add_argument("--strain-db", required=True, help="accession<TAB>virus table")
    ap.add_argument("--min-breadth", type=float, default=80.0,
                    help="keep references with breadth strictly above this percent (default 80)")
    ap.add_argument("--min-reads", type=int, default=100,
                    help="keep references with at least this many reads (default 100)")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--out", help="targets file, one accession per line "
                                  "(default: <outdir>/panel/identity_targets.txt)")
    ap.add_argument("--table", help="per-reference metrics table "
                                    "(default: <outdir>/panel/identity_candidates.tsv)")
    return ap.parse_args()


def load_strains(path):
    db = {}
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 2:
                db[f[0]] = f[1].strip()
                db[f[0].split(".")[0]] = f[1].strip()   # tolerate version-less keys
    return db


def metrics(bam):
    """(breadth %, identity %, aligned bases) from one single-reference BAM, or None."""
    cov = subprocess.run(["samtools", "coverage", "-H", bam],
                         capture_output=True, text=True).stdout.split("\n")[0].split("\t")
    if len(cov) < 6:
        return None
    breadth = float(cov[5])
    err = mapped = None
    stats = subprocess.run(["samtools", "stats", bam], capture_output=True, text=True).stdout
    for ln in stats.splitlines():
        if not ln.startswith("SN\t"):
            continue
        f = ln.split("\t")
        if f[1] == "error rate:":
            err = float(f[2])
        elif f[1] == "bases mapped (cigar):":
            mapped = int(f[2])
    if err is None or mapped is None:
        return None
    # samtools' error rate is sum(NM) / bases mapped (cigar); NM is edit distance, so this
    # counts substitutions AND indel bases -- consistent across references, which is all a
    # ranking needs.
    return breadth, 100.0 * (1.0 - err), mapped


def main():
    a = parse_args()
    if not shutil.which("samtools"):
        sys.exit("error: samtools not on PATH (conda activate rvhaplo)")
    bamdir = os.path.join(a.outdir, "bam")
    if not os.path.isdir(bamdir):
        sys.exit(f"error: {bamdir} not found -- is this a run_rvhaplo_perref.sh output dir?")
    out = a.out or os.path.join(a.outdir, "panel", "identity_targets.txt")
    table = a.table or os.path.join(a.outdir, "panel", "identity_candidates.tsv")
    strains = load_strains(a.strain_db)
    virus = lambda acc: strains.get(acc) or strains.get(acc.split(".")[0]) or "unassigned"

    # Candidates: references with enough reads. Read counts come from the .count files the
    # aligner already wrote, so the 40k+ empty BAMs are never opened.
    cands = []
    for fn in os.listdir(bamdir):
        if not fn.endswith(".count"):
            continue
        acc = fn[:-6]
        try:
            n = int(open(os.path.join(bamdir, fn)).read().strip())
        except (ValueError, OSError):
            continue
        if n >= a.min_reads and os.path.exists(os.path.join(bamdir, acc + ".bam")):
            cands.append((acc, n))
    print(f"references with >= {a.min_reads} reads: {len(cands)}", file=sys.stderr)

    with ThreadPoolExecutor(a.threads) as ex:
        res = list(ex.map(lambda c: (c, metrics(os.path.join(bamdir, c[0] + ".bam"))), cands))

    rows = []
    for (acc, n), m in res:
        if m is None:
            print(f"  warning: could not score {acc}", file=sys.stderr)
            continue
        breadth, ident, mapped = m
        rows.append(dict(acc=acc, virus=virus(acc), reads=n, breadth=breadth,
                         identity=ident, correct=mapped * ident / 100.0))

    by_virus = defaultdict(list)
    for r in rows:
        if r["breadth"] > a.min_breadth:
            by_virus[r["virus"]].append(r)
    key = lambda r: (r["identity"], r["correct"], r["reads"])
    picks = {v: max(rs, key=key) for v, rs in by_virus.items()}
    picked = {r["acc"] for r in picks.values()}

    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(table, "w") as fh:
        fh.write("Accession\tVirus\tReads\tBreadth\tIdentity\tCorrectBases\tPassesFloors\tSelected\n")
        for r in sorted(rows, key=lambda r: (r["virus"], -r["identity"])):
            fh.write(f"{r['acc']}\t{r['virus']}\t{r['reads']}\t{r['breadth']:.3f}\t"
                     f"{r['identity']:.4f}\t{r['correct']:.0f}\t"
                     f"{int(r['breadth'] > a.min_breadth)}\t{int(r['acc'] in picked)}\n")
    with open(out, "w") as fh:
        for v in sorted(picks):
            fh.write(picks[v]["acc"] + "\n")

    dropped = sorted({r["virus"] for r in rows} - set(picks))
    print(f"\nselected {len(picks)} reference(s), one per virus "
          f"(breadth > {a.min_breadth:g}%, >= {a.min_reads} reads, max identity):", file=sys.stderr)
    for v in sorted(picks, key=lambda v: -picks[v]["reads"]):
        r = picks[v]; field = by_virus[v]
        runner = sorted(field, key=key, reverse=True)[1] if len(field) > 1 else None
        margin = f"   next {runner['acc']} {runner['identity']:.2f}%" if runner else ""
        print(f"  {r['acc']:<14} {v[:40]:<40} ident {r['identity']:.2f}%  breadth "
              f"{r['breadth']:.1f}%  reads {r['reads']:>6}  of {len(field)}{margin}", file=sys.stderr)
    for v in dropped:
        print(f"  (none)         {v[:40]:<40} no reference passed the floors", file=sys.stderr)
    print(f"\nwrote {out}\n      {table}", file=sys.stderr)


if __name__ == "__main__":
    main()
