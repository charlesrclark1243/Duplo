#!/usr/bin/env python3
"""Per-read identity and distinct fragment ends of one read set aligned to one reference.

Reads a SAM stream (minimap2 -ax map-ont --secondary=no against a single reference) and reports,
over primary mapped alignments only (no secondary, no supplementary):

  identity   per-read "BLAST identity" (Wick, Judd & Holt 2019, Genome Biol 20:129): matching
             bases / alignment columns including insertions and deletions
             = 1 - NM / (M + I + D), from the CIGAR and the NM tag.
  ends       distinct fragment ends: reads are grouped by strand and by alignment start and end
             on the reference, two reads sharing a group when both ends lie within +/-W bp of the
             group's first read (greedy, in sorted order); reported as groups per read for each W.
             PCR copies of one molecule share both ends; independent sheared molecules rarely do.
             This is the principle behind coordinate-based duplicate marking, used here only as an
             independent check -- it is never an input to Duplo.

  minimap2 ... | read_metrics.py --arm duplo --titration apr03 --barcode bc01 --reads-in 295356 \
      --summary out.tsv --hist out_hist.tsv

With --split-consensus, two more rows are written for the same read set: <arm>_cons (reads whose
name ends in _cons<N>, i.e. Duplo's consensus sequences) and <arm>_single (every other read: the
singletons Duplo passes through unchanged and any representative kept when SPOA failed). Their
reads_in comes from --reads-in-cons / --reads-in-single.
"""
import argparse
import os
import re
import statistics
import sys

import pysam

HIST_LO, HIST_STEP, HIST_N = 0.70, 0.005, 60   # identity histogram 0.700-1.000


def distinct_ends(coords, w):
    """coords: list of (strand, start, end). Greedy grouping within +/-w at both ends."""
    groups = 0
    open_by_strand = {}
    for strand, s, e in sorted(coords):
        opened = open_by_strand.setdefault(strand, [])
        # drop groups whose first start is more than w behind (sorted by start, so never needed again)
        while opened and s - opened[0][0] > w:
            opened.pop(0)
        if not any(abs(e - ge) <= w for _, ge in opened):
            opened.append((s, e))
            groups += 1
    return groups


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sam", default="-")
    ap.add_argument("--arm", required=True)
    ap.add_argument("--titration", required=True)
    ap.add_argument("--barcode", required=True)
    ap.add_argument("--reads-in", type=int, required=True, help="reads in the input FASTQ")
    ap.add_argument("--windows", default="0,5,10", help="end tolerances W in bp")
    ap.add_argument("--summary", required=True, help="append one row (header written if new)")
    ap.add_argument("--hist", required=True, help="append identity histogram rows")
    ap.add_argument("--split-consensus", action="store_true",
                    help="also report consensus reads (name ends _cons<N>) and the rest separately")
    ap.add_argument("--reads-in-cons", type=int, default=0)
    ap.add_argument("--reads-in-single", type=int, default=0)
    a = ap.parse_args()

    cons_name = re.compile(r"_cons\d+$")
    data = {a.arm: ([], [])}
    if a.split_consensus:
        data[a.arm + "_cons"] = ([], [])
        data[a.arm + "_single"] = ([], [])
    with pysam.AlignmentFile(a.sam, "r") as sam:
        for r in sam:
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            cols = sum(n for op, n in r.cigartuples if op in (0, 1, 2, 7, 8))   # M I D = X
            if cols == 0 or not r.has_tag("NM"):
                continue
            x = 1.0 - r.get_tag("NM") / cols
            c = (1 if r.is_reverse else 0, r.reference_start, r.reference_end)
            keys = [a.arm]
            if a.split_consensus:
                keys.append(a.arm + ("_cons" if cons_name.search(r.query_name) else "_single"))
            for k in keys:
                data[k][0].append(x)
                data[k][1].append(c)

    reads_in = {a.arm: a.reads_in, a.arm + "_cons": a.reads_in_cons, a.arm + "_single": a.reads_in_single}
    for arm, (ident, coords) in data.items():
        report(a, arm, reads_in[arm], ident, coords)


def report(a, arm, reads_in, ident, coords):
    n = len(ident)
    windows = [int(x) for x in a.windows.split(",")]
    row = {"arm": arm, "titration": a.titration, "barcode": a.barcode,
           "reads_in": reads_in, "reads_aligned": n}
    if n:
        q = statistics.quantiles(ident, n=4) if n > 1 else [ident[0]] * 3
        row.update(identity_median=f"{statistics.median(ident):.5f}", identity_q25=f"{q[0]:.5f}",
                   identity_q75=f"{q[2]:.5f}", identity_mean=f"{statistics.fmean(ident):.5f}")
        for w in windows:
            g = distinct_ends(coords, w)
            row[f"distinct_ends_w{w}"] = g
            row[f"distinct_ends_per_read_w{w}"] = f"{g / n:.5f}"
    else:
        for k in ("identity_median", "identity_q25", "identity_q75", "identity_mean"):
            row[k] = "NA"
        for w in windows:
            row[f"distinct_ends_w{w}"] = 0
            row[f"distinct_ends_per_read_w{w}"] = "NA"

    new = not os.path.exists(a.summary) or os.path.getsize(a.summary) == 0
    with open(a.summary, "a") as fh:
        if new:
            fh.write("\t".join(row) + "\n")
        fh.write("\t".join(str(v) for v in row.values()) + "\n")

    counts = [0] * HIST_N
    below = 0
    for x in ident:
        i = int((x - HIST_LO) / HIST_STEP)
        if i < 0:
            below += 1
        else:
            counts[min(i, HIST_N - 1)] += 1
    newh = not os.path.exists(a.hist) or os.path.getsize(a.hist) == 0
    with open(a.hist, "a") as fh:
        if newh:
            fh.write("arm\ttitration\tbarcode\tbin_low\tcount\n")
        fh.write(f"{arm}\t{a.titration}\t{a.barcode}\tbelow_{HIST_LO}\t{below}\n")
        for i, c in enumerate(counts):
            fh.write(f"{arm}\t{a.titration}\t{a.barcode}\t{HIST_LO + i * HIST_STEP:.3f}\t{c}\n")
    print("\t".join(f"{k}={v}" for k, v in row.items()), file=sys.stderr)


if __name__ == "__main__":
    main()
