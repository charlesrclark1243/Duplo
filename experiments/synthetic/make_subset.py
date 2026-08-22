#!/usr/bin/env python3
"""Carve a small, structure-preserving subset out of a RAmpSim accuracy level.

Sampling is by DUPLICATE FAMILY, not by read. Sampling reads independently would destroy the
thing being measured: at a 1% read rate a family of 5 retains two or more members with
probability ~0.001, so essentially every family collapses to a singleton and the subset has
almost no duplicates left to find -- while still producing plausible-looking scores.

Selecting whole families up to a read budget instead keeps the family-size distribution (and
therefore the cluster-size distribution the endpoint filter responds to) close to the full
dataset, which is what makes tuning on the subset transferable.

Writes, under --outdir:
    reads/{acc}/reads.fq.gz     one sample dir, as the workflow expects
    dataset/{acc}/truth.tsv     truth restricted to the retained reads

Both are required: scoring derives family sizes from truth.tsv, so an unfiltered truth file
would count removed reads as false negatives and understate recall.
"""
import argparse
import gzip
import os
import random
import sys
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dataset", required=True, help="RAmpSim dir holding {acc}/")
    p.add_argument("--acc", required=True)
    p.add_argument("--reads-name", default="dedup.fq.gz",
                   help="FASTQ filename inside {dataset}/{acc} (default: dedup.fq.gz)")
    p.add_argument("--n-reads", type=int, required=True, help="approximate read budget")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def main():
    a = parse_args()
    truth_in = os.path.join(a.dataset, a.acc, "truth.tsv")
    fq_in = os.path.join(a.dataset, a.acc, a.reads_name)
    for p in (truth_in, fq_in):
        if not os.path.exists(p):
            raise SystemExit(f"missing input: {p}")

    reads_dir = os.path.join(a.outdir, "reads", a.acc)
    truth_dir = os.path.join(a.outdir, "dataset", a.acc)
    fq_out = os.path.join(reads_dir, "reads.fq.gz")
    truth_out = os.path.join(truth_dir, "truth.tsv")
    stamp = os.path.join(a.outdir, ".subset_stamp")
    want = f"{a.acc}\t{a.n_reads}\t{a.seed}\n"
    if os.path.exists(stamp) and open(stamp).read() == want and os.path.exists(fq_out):
        print(f"subset already built ({a.n_reads} reads, seed {a.seed}) - reusing", file=sys.stderr)
        return

    os.makedirs(reads_dir, exist_ok=True)
    os.makedirs(truth_dir, exist_ok=True)

    # ---- group reads by duplicate family -------------------------------------------------
    fam_reads = defaultdict(list)
    header = None
    with open(truth_in) as fh:
        header = fh.readline()
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            fam_reads[c[3]].append(c[0])          # c[3] = dup_family, c[0] = read_id
    print(f"{a.acc}: {sum(len(v) for v in fam_reads.values())} reads in "
          f"{len(fam_reads)} families", file=sys.stderr)

    # ---- take whole families, in a seeded shuffle, until the budget is met ---------------
    fams = sorted(fam_reads)                       # sort first so the shuffle is reproducible
    random.Random(a.seed).shuffle(fams)
    keep, total = set(), 0
    kept_fams = 0
    for f in fams:
        if total >= a.n_reads:
            break
        keep.update(fam_reads[f])
        total += len(fam_reads[f])
        kept_fams += 1
    sizes = [len(fam_reads[f]) for f in fams[:kept_fams]]
    multi = sum(1 for s in sizes if s > 1)
    print(f"selected {kept_fams} families -> {total} reads "
          f"({multi} families with >1 read; largest {max(sizes) if sizes else 0})",
          file=sys.stderr)

    # ---- write the matching truth ---------------------------------------------------------
    n_truth = 0
    with open(truth_in) as fh, open(truth_out, "w") as out:
        fh.readline()
        out.write(header)
        for ln in fh:
            if ln.split("\t", 1)[0] in keep:
                out.write(ln)
                n_truth += 1

    # ---- stream the FASTQ, keeping the selected reads --------------------------------------
    opener = gzip.open if fq_in.endswith(".gz") else open
    n_fq = 0
    with opener(fq_in, "rt") as fh, gzip.open(fq_out, "wt", compresslevel=6) as out:
        while True:
            h = fh.readline()
            if not h:
                break
            s, plus, q = fh.readline(), fh.readline(), fh.readline()
            if h[1:].split()[0] in keep:
                out.write(h); out.write(s); out.write(plus); out.write(q)
                n_fq += 1

    if n_fq != n_truth:
        print(f"WARNING: {n_truth} truth rows but {n_fq} reads written - "
              f"some selected reads were absent from the FASTQ", file=sys.stderr)
    print(f"wrote {n_fq} reads -> {fq_out}", file=sys.stderr)
    print(f"wrote {n_truth} truth rows -> {truth_out}", file=sys.stderr)
    with open(stamp, "w") as fh:
        fh.write(want)


if __name__ == "__main__":
    main()
