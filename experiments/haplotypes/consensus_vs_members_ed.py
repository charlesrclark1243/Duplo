#!/usr/bin/env python3
"""Real-data consensus check with the same identity as the simulated consensus analysis.

Each Duplo consensus is compared with the reads of its own cluster, at one serum dilution point
(main-text Figure 5; Additional file 2: Table S7). Identity is one minus the normalized edit distance
(QAlign, Joshi et al. 2021), as for the simulated data:

    identity = 1 - ED(sequence, best-matching section of the reference) / len(sequence)

ED is computed with edlib in infix (HW) mode: the whole read or consensus must align, the
reference ends are free. Every substitution, insertion, deletion and unaligned end base counts
against the sequence's full length; BLAST identity (matches / alignment columns), used by an earlier
version of this check, ignores soft-clipped ends.

Which sequences are scored is decided by minimap2: only reads and consensus sequences
with a primary alignment to the reference. The primary record's SEQ (reference orientation,
soft clips included) is what edlib aligns, so the orientation comes from minimap2.

Output: one row per cluster (--per-cluster) and summary rows (--summary), read by
experiments/titrations/plot_serum_consensus.py and experiments/common/make_supplement_tables.py.

  consensus_vs_members_ed.py --ref MN073106.1.fna --members-sam m.sam --cons-sam c.sam \
      --clusters bc01_clusters.json --titration apr03 --barcode bc01 \
      --per-cluster out.tsv --summary summary.tsv --threads 16
"""
import argparse
import json
import os
import re
import statistics
from multiprocessing import Pool

import edlib
import pysam

BINS = [("2", 2, 2), ("3-5", 3, 5), ("6-20", 6, 20), (">20", 21, 10**9)]
_REF = None


def _init(ref):
    global _REF
    _REF = ref


def _ident(item):
    name, seq = item
    ed = edlib.align(seq, _REF, mode="HW", task="distance")["editDistance"]
    return name, max(0.0, 1.0 - ed / len(seq))


def read_ref(path):
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip().upper())
    return "".join(seq)


def primary_seqs(path):
    out = []
    with pysam.AlignmentFile(path, "r") as sam:
        for r in sam:
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            s = r.query_sequence
            if s:
                out.append((r.query_name, s.upper()))
    return out


def identities(path, ref, threads):
    seqs = primary_seqs(path)
    with Pool(threads, initializer=_init, initargs=(ref,)) as pool:
        return dict(pool.imap_unordered(_ident, seqs, chunksize=500))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--members-sam", required=True)
    ap.add_argument("--cons-sam", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--titration", required=True)
    ap.add_argument("--barcode", required=True)
    ap.add_argument("--per-cluster", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    ref = read_ref(a.ref)
    mem = identities(a.members_sam, ref, a.threads)
    cons = identities(a.cons_sam, ref, a.threads)
    clusters = json.load(open(a.clusters))
    first = {v[0]: v for k, v in clusters.items() if k != "-1" and isinstance(v, list) and len(v) > 1}
    name = re.compile(r"^(.*)_cons(\d+)$")

    rows = []
    for cname, cid in cons.items():
        m = name.match(cname)
        if not m or m.group(1) not in first:
            continue
        members = first[m.group(1)]
        ids = [mem[x] for x in members if x in mem]
        if not ids:
            continue
        rows.append((cname, len(members), len(ids), cid, statistics.fmean(ids), max(ids)))

    with open(a.per_cluster, "w") as o:
        o.write("titration\tbarcode\tconsensus\tsize\tmembers_aligned\tcons_identity\t"
                "mean_member_identity\tbest_member_identity\n")
        for r in rows:
            o.write(f"{a.titration}\t{a.barcode}\t{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.5f}\t{r[4]:.5f}\t{r[5]:.5f}\n")

    new = not os.path.exists(a.summary) or os.path.getsize(a.summary) == 0
    with open(a.summary, "a") as o:
        if new:
            o.write("titration\tbarcode\tsize_bin\tclusters\tmedian_cons_identity\tmedian_mean_member_identity\t"
                    "median_paired_diff\tfrac_cons_above_mean_member\tfrac_cons_at_least_best_member\n")
        for lab, lo, hi in BINS:
            g = [r for r in rows if lo <= r[1] <= hi]
            if not g:
                o.write(f"{a.titration}\t{a.barcode}\t{lab}\t0\tNA\tNA\tNA\tNA\tNA\n")
                continue
            o.write(f"{a.titration}\t{a.barcode}\t{lab}\t{len(g)}\t"
                    f"{statistics.median(r[3] for r in g):.5f}\t{statistics.median(r[4] for r in g):.5f}\t"
                    f"{statistics.median(r[3] - r[4] for r in g):.5f}\t"
                    f"{sum(r[3] > r[4] for r in g) / len(g):.4f}\t{sum(r[3] >= r[5] for r in g) / len(g):.4f}\n")


if __name__ == "__main__":
    main()
