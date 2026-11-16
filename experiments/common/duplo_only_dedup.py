#!/usr/bin/env python3
"""Does Duplo deduplicate reads that Picard MarkDuplicates and SAMtools markdup cannot (advisor,
2026-11-05, on the oral samples)? For each sample, every read Duplo removes is classed by whether the
coordinate-based tools could also have removed it.

Groups. Duplo: its final clusters of two or more reads ({sample}_clusters.json; cluster -1, the
unclustered reads, skipped). Picard: the reads whose primary alignments to the viral panel share
reference, strand and clipping-adjusted 5' position (cluster_identity.coord_groups, which reproduces
Picard's duplicate sets exactly: cluster_identity.py --marked-dir); SAMtools markdup forms the same
groups on these samples. A read with no primary alignment to the panel cannot be in a Picard group.

Counting. Deduplication keeps one read (or one consensus) per group, so a group of n removes n - 1.
Within one Duplo cluster, the reads fall into "units": one per Picard group the cluster's reads belong
to, and one per read in no Picard group. Picard could reduce the cluster at most to its units, so
  shared                 n - units            removed by both
  duplo_only             units - 1            removed by Duplo only, split into
    unaligned            reads of the cluster with no alignment to the panel
    aligned_other_start  aligned reads in a different Picard group (or none) from the cluster's other
                         aligned reads: copies that start at another position or lie on the other strand
The same is done the other way: picard_only counts what Picard removes that Duplo keeps apart.
Unaligned reads are further classed by the sample's host alignment where it exists
(--host-bam-dir/{s}.host.txt, a list of host read names; optional).
Writes <out>/per_sample.tsv and prints pooled totals.
  duplo_only_dedup.py [--samples all] [--duplo-dir results/oral_samples]
      [--bam-dir results/experiments/oral/oral_samples/picard] [--out results/duplo_only/oral] [--jobs 8]
"""
import argparse
import csv
import glob
import json
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_identity import coord_groups  # noqa: E402

COLS = ["sample", "reads", "aligned", "duplo_removed", "picard_removed", "shared", "duplo_only",
        "duplo_only_unaligned", "duplo_only_aligned_other_start", "picard_only",
        "duplo_clusters", "duplo_clusters_all_unaligned", "duplo_clusters_mixed", "duplo_clusters_all_aligned",
        "reads_in_duplo_clusters_unaligned"]


def one(args):
    s, duplo_dir, bam_dir = args
    d = json.load(open(os.path.join(duplo_dir, f"{s}_clusters.json")))
    clusters = [m for c, m in d.items() if str(c) != "-1" and len(m) >= 2]
    singles = d.get("-1", d.get(-1, []))
    pg, aligned = coord_groups(os.path.join(bam_dir, f"{s}.sorted.bam"))
    gid = {r: i for i, m in enumerate(pg) for r in m}
    did = {r: i for i, m in enumerate(clusters) for r in m}
    reads = sum(len(m) for m in clusters) + len(singles)
    r = dict.fromkeys(COLS, 0)
    r["sample"], r["reads"], r["aligned"] = s, reads, len(aligned)
    for m in clusters:
        n = len(m)
        al = [x for x in m if x in aligned]
        un = n - len(al)
        units_al = {gid.get(x, ("solo", x)) for x in al}
        units = len(units_al) + un
        r["duplo_removed"] += n - 1
        r["shared"] += n - units
        r["duplo_only"] += units - 1
        if units_al:
            r["duplo_only_unaligned"] += un
            r["duplo_only_aligned_other_start"] += len(units_al) - 1
        else:
            r["duplo_only_unaligned"] += un - 1
        r["duplo_clusters"] += 1
        r["reads_in_duplo_clusters_unaligned"] += un
        key = "duplo_clusters_all_unaligned" if not al else ("duplo_clusters_all_aligned" if not un else "duplo_clusters_mixed")
        r[key] += 1
    for m in pg:
        r["picard_removed"] += len(m) - 1
        r["picard_only"] += len({did.get(x, ("solo", x)) for x in m}) - 1
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", default="all")
    ap.add_argument("--duplo-dir", default="results/oral_samples")
    ap.add_argument("--bam-dir", default="results/experiments/oral/oral_samples/picard")
    ap.add_argument("--out", default="results/duplo_only/oral")
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    if a.samples == "all":
        samples = sorted(os.path.basename(b)[:-len(".sorted.bam")] for b in glob.glob(os.path.join(a.bam_dir, "*.sorted.bam"))
                         if os.path.exists(os.path.join(a.duplo_dir, os.path.basename(b)[:-len(".sorted.bam")] + "_clusters.json")))
    else:
        samples = a.samples.split(",")
    os.makedirs(a.out, exist_ok=True)
    with Pool(a.jobs) as p:
        rows = p.map(one, [(s, a.duplo_dir, a.bam_dir) for s in samples])
    with open(os.path.join(a.out, "per_sample.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tot = {k: sum(r[k] for r in rows) for k in COLS[1:]}
    dr, pr = tot["duplo_removed"], tot["picard_removed"]
    print(f"{len(rows)} samples, {tot['reads']:,} reads, {tot['aligned']:,} aligned to the viral panel")
    print(f"Duplo removed  {dr:,}: shared with Picard {tot['shared']:,} ({tot['shared'] / dr:.1%}), Duplo only "
          f"{tot['duplo_only']:,} ({tot['duplo_only'] / dr:.1%})")
    print(f"   Duplo only, reads with no alignment to the panel   {tot['duplo_only_unaligned']:,} ({tot['duplo_only_unaligned'] / dr:.1%})")
    print(f"   Duplo only, aligned at another start or strand    {tot['duplo_only_aligned_other_start']:,} "
          f"({tot['duplo_only_aligned_other_start'] / dr:.1%})")
    print(f"Picard removed {pr:,}: Picard only {tot['picard_only']:,} ({tot['picard_only'] / pr:.1%})")
    print(f"Duplo clusters {tot['duplo_clusters']:,}: all reads unaligned {tot['duplo_clusters_all_unaligned']:,}, "
          f"mixed {tot['duplo_clusters_mixed']:,}, all aligned {tot['duplo_clusters_all_aligned']:,}")
    print(f"Samples where Duplo removes reads Picard cannot reach (unaligned): "
          f"{sum(r['duplo_only_unaligned'] > 0 for r in rows)} of {len(rows)}")


if __name__ == "__main__":
    main()
