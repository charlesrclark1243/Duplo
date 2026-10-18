#!/usr/bin/env python3
"""Real-data consensus check: each Duplo consensus against its OWN cluster's reads.

Comparing consensus reads with all raw reads mixes error correction with selection (the reads
Duplo leaves unclustered are the least accurate ones). Here every consensus is paired with the
reads it was built from, both aligned to the same reference, so strain-versus-reference
divergence is shared by both sides and cancels in the difference.

Inputs, for one dilution point:
  --members-sam  trimmed reads (Duplo's input) aligned to the reference
  --cons-sam     Duplo's consensus reads aligned to the same reference
  --clusters     <bc>_clusters.json: cluster id -> member read ids; a consensus is named
                 <first member>_cons<size>, which is how the two are matched.
Identity is "BLAST identity" (matches / alignment columns incl. indels) of primary alignments.

Writes one row per cluster whose consensus and at least one member aligned (--per-cluster), and
appends one summary row per size class (2, 3-5, 6-20, >20) to --summary:
  clusters, median consensus identity, median of the per-cluster mean member identity,
  median paired difference (consensus - mean member), share of clusters where the consensus is
  above the mean member, and share where it is at least as good as the best member.

  consensus_vs_members.py --members-sam m.sam --cons-sam c.sam --clusters bc01_clusters.json \
      --titration apr03 --barcode bc01 --per-cluster out.tsv --summary summary.tsv
"""
import argparse
import json
import os
import re
import statistics

import pysam

BINS = [("2", 2, 2), ("3-5", 3, 5), ("6-20", 6, 20), (">20", 21, 10**9)]


def identities(path):
    out = {}
    with pysam.AlignmentFile(path, "r") as sam:
        for r in sam:
            if r.is_unmapped or r.is_secondary or r.is_supplementary or not r.has_tag("NM"):
                continue
            cols = sum(n for op, n in r.cigartuples if op in (0, 1, 2, 7, 8))
            if cols:
                out[r.query_name] = 1.0 - r.get_tag("NM") / cols
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--members-sam", required=True)
    ap.add_argument("--cons-sam", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--titration", required=True)
    ap.add_argument("--barcode", required=True)
    ap.add_argument("--per-cluster", required=True)
    ap.add_argument("--summary", required=True)
    a = ap.parse_args()

    mem = identities(a.members_sam)
    cons = identities(a.cons_sam)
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
