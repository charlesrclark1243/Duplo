#!/usr/bin/env python3
"""Do consensus sequences of clusters that merged both haplotypes carry both alleles?

score_alleles.py counts output sequences that carry both alleles, but that share also moves with
which reads survive deduplication: the coordinate-based grouping, which builds no consensus, showed
an excess too. This measures merging directly. Every Duplo output sequence is classed by its origin:

  consensus, mixed cluster   members from both haplotypes (truth table seq_id)
  consensus, pure cluster    members from one haplotype
  unclustered read           emitted unchanged (no _consN suffix)

and, among sequences covering two or more substitution sites, the share carrying both alleles is
reported per class. A consensus read is named <member>_cons<N>, which maps it to its cluster.
Rows are appended to --summary in the long format of score_minor.py (metric mixed_by_origin, group
= class; n = sequences covering two or more sites), plus the share of all both-allele sequences that
each class contributes (metric mixed_share_of_total).

  score_mixed_consensus.py --truth truth.tsv --snps fragments.fa.snps.tsv --clusters acc095_clusters.json \
      --output-bam acc095_dedup.sorted.bam --label "1<TAB>0.25<TAB>acc095" --summary summary.tsv
"""
import argparse
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_alleles import site_calls  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--snps", required=True)
    ap.add_argument("--clusters", required=True, help="Duplo <acc>_clusters.json")
    ap.add_argument("--output-bam", required=True, help="Duplo's output aligned to the major haplotype")
    ap.add_argument("--label", required=True, help="divergence<TAB>minor_frac<TAB>acc")
    ap.add_argument("--partition", default="duplo")
    ap.add_argument("--summary", required=True)
    a = ap.parse_args()

    snps = {}
    for ln in list(open(a.snps))[1:]:
        p, maj, mnr = ln.split()
        snps[int(p)] = (maj, mnr)
    hap = {}
    with open(a.truth) as f:
        ix = {k: i for i, k in enumerate(f.readline().rstrip("\n").split("\t"))}
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            hap[c[ix["read_id"]]] = c[ix["seq_id"]]
    cluster_of, kind = {}, {}
    for cid, members in json.load(open(a.clusters)).items():
        haps = {hap.get(m) for m in members} - {None}
        kind[cid] = "consensus_mixed" if len(haps) > 1 else "consensus_pure"
        for m in members:
            cluster_of[m] = cid
    cons = re.compile(r"^(.*)_cons\d+$")

    counts = {k: [0, 0] for k in ("consensus_mixed", "consensus_pure", "unclustered")}  # [both, covering>=2]
    for name, calls in site_calls(a.output_bam, snps):
        if len(calls) < 2:
            continue
        m = cons.match(name)
        cls = kind.get(cluster_of.get(m.group(1)), "consensus_pure") if m else "unclustered"
        counts[cls][1] += 1
        if {"minor", "major"} <= {c for _, c in calls}:
            counts[cls][0] += 1
    total_both = sum(v[0] for v in counts.values())
    new = not os.path.exists(a.summary)
    with open(a.summary, "a") as o:
        if new:
            o.write("divergence\tminor_frac\tacc\tpartition\tmetric\tgroup\tvalue\tn\n")
        for cls, (both, n) in counts.items():
            o.write(f"{a.label}\t{a.partition}\tmixed_by_origin\t{cls}\t{both / n if n else float('nan'):.6g}\t{n}\n")
            o.write(f"{a.label}\t{a.partition}\tmixed_share_of_total\t{cls}\t"
                    f"{both / total_both if total_both else float('nan'):.6g}\t{total_both}\n")
    print(a.label.replace("\t", " "), {k: (round(v[0] / v[1], 4) if v[1] else None, v[1]) for k, v in counts.items()})


if __name__ == "__main__":
    main()
