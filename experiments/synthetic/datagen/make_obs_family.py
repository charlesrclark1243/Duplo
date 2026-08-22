#!/usr/bin/env python3
"""
Optional second label (dedup_benchmark_pipeline.md §5): the OBSERVATIONAL family.

Provenance truth (dup_family = founder) says which reads came from the same original
molecule. The observational family says which reads a coordinate+similarity dedup
tool *could* call duplicates: reads whose truth-space coords agree within `eps`.
Where one obs_family spans MULTIPLE founders, those are coincidental co-locations --
independent molecules captured at the same site, indistinguishable from true PCR
duplicates without molecular barcodes. Their frequency is the precision FLOOR for any
UMI-free tool; report it, do not score it as a tool error.

Clustering: single-linkage on (frag_start, frag_end), per seq_id, within `eps` on
BOTH coordinates (union-find; sweep a frag_start window of width eps).

In:  truth.tsv (from build_truth.py)
Out: truth.with_obs.tsv  (truth.tsv + an obs_family column)
     a one-line summary of the coincidental-collision floor on stderr
"""

import argparse
import csv
import sys


class DSU:
    def __init__(self):
        self.parent: dict = {}

    def find(self, x):
        self.parent.setdefault(x, x)
        root = x
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[x] != root:  # path compression
            self.parent[x], x = root, self.parent[x]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True, help="truth.tsv from build_truth.py.")
    ap.add_argument("--out", required=True, help="Output truth.tsv + obs_family column.")
    ap.add_argument("--eps", type=int, default=25,
                    help="Coordinate tolerance in bp for the observational test (default 25).")
    args = ap.parse_args()

    # Collect one coordinate record per founder (all its reads share truth coords).
    # Background fragments have probe='.'; they still have frag coords, so they
    # cluster by (seq_id, coords) exactly like enriched ones.
    founders: dict[str, tuple] = {}      # founder_id -> (seq_id, frag_start, frag_end)
    with open(args.truth) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            founders.setdefault(
                r["founder_id"],
                (r["seq_id"], int(r["frag_start"]), int(r["frag_end"])),
            )

    # Single-linkage per seq_id.
    dsu = DSU()
    by_seq: dict[str, list] = {}
    for fid, (seq_id, fs, fe) in founders.items():
        dsu.find(fid)  # ensure singletons exist
        by_seq.setdefault(seq_id, []).append((fs, fe, fid))

    eps = args.eps
    for items in by_seq.values():
        items.sort()  # by frag_start
        for i in range(len(items)):
            fs_i, fe_i, fid_i = items[i]
            for j in range(i + 1, len(items)):
                fs_j, fe_j, fid_j = items[j]
                if fs_j - fs_i > eps:
                    break  # frag_start window exceeded; no further edges from i
                if abs(fe_j - fe_i) <= eps:
                    dsu.union(fid_i, fid_j)

    # Stable obs_family ids: number clusters by smallest founder index.
    root_members: dict[str, list] = {}
    for fid in founders:
        root_members.setdefault(dsu.find(fid), []).append(fid)
    root_order = sorted(root_members,
                        key=lambda rt: min(int(m[1:]) for m in root_members[rt]))
    obs_id = {rt: f"O{k}" for k, rt in enumerate(root_order)}
    obs_of_founder = {fid: obs_id[dsu.find(fid)] for fid in founders}

    # Floor metrics: clusters / reads spanning >1 founder.
    multi_clusters = sum(1 for m in root_members.values() if len(m) > 1)

    n_reads = 0
    n_collision_reads = 0
    impure = {rt for rt, m in root_members.items() if len(m) > 1}
    with open(args.truth) as f, open(args.out, "w") as out:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        out.write("\t".join(header + ["obs_family"]) + "\n")
        fid_idx = header.index("founder_id")
        for row in reader:
            fid = row[fid_idx]
            out.write("\t".join(row + [obs_of_founder[fid]]) + "\n")
            n_reads += 1
            if dsu.find(fid) in impure:
                n_collision_reads += 1

    floor = (n_collision_reads / n_reads) if n_reads else 0.0
    print(f"make_obs_family: eps={eps}  {len(founders)} founders -> "
          f"{len(root_members)} obs_families ({multi_clusters} span >1 founder).",
          file=sys.stderr)
    print(f"  coincidental-collision floor: {n_collision_reads}/{n_reads} reads "
          f"({floor:.2%}) live in a multi-founder obs_family -- the irreducible "
          f"false-merge ceiling for a UMI-free tool at this eps.", file=sys.stderr)


if __name__ == "__main__":
    main()
