#!/usr/bin/env python3
"""At which stage of Duplo do copies read from opposite strands end up apart?

For each run directory (a Duplo output dir for one sample), reads the clusters after each stage:

  similarity  <sample>_bin_clusters/*_clusters.json   within each length sub-bin
  presplit    <sample>_presplit_clusters.json         after the cross-bin merge, before the endpoint filter
  final       <sample>_clusters.json                  after the endpoint filter

and reports, per stage, the share of duplicate families whose reads all sit in one cluster (kept
whole), and the share of within-family read pairs placed together, separately for families with
copies on both strands ("mixed") and on one strand ("single"). Reads absent from every cluster
count as singletons.

  orient_stage_score.py --families families.tsv --runs DIR [DIR ...] --sample sub
"""
import argparse
import collections
import glob
import json
import os


def load(path):
    c = json.load(open(path))
    groups = c.values() if isinstance(c, dict) else c
    out = []
    for g in groups:
        if isinstance(g, dict):
            g = g.get("members") or g.get("reads") or []
        out.append(list(g))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--families", required=True)
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--sample", default="sub")
    a = ap.parse_args()
    fam, flip = {}, {}
    with open(a.families) as f:
        next(f)
        for ln in f:
            r, k, fl = ln.rstrip("\n").split("\t")
            fam[r], flip[r] = k, fl == "1"
    members = collections.defaultdict(list)
    for r, k in fam.items():
        members[k].append(r)
    kind = {k: "mixed" if len({flip[r] for r in v}) == 2 else "single" for k, v in members.items()}
    print("run\tstage\tfamilies\tkind\tkept_whole\tpairs_together")
    for run in a.runs:
        stages = [("similarity", sorted(glob.glob(os.path.join(run, f"{a.sample}_bin_clusters", "*_clusters.json")))),
                  ("presplit", [os.path.join(run, f"{a.sample}_presplit_clusters.json")]),
                  ("final", [os.path.join(run, f"{a.sample}_clusters.json")])]
        for stage, paths in stages:
            paths = [p for p in paths if os.path.exists(p)]
            if not paths:
                print(f"{os.path.basename(run)}\t{stage}\tmissing\t\t\t")
                continue
            cid, n = {}, 0
            for p in paths:
                for g in load(p):
                    for r in g:
                        cid[r.split()[0]] = n
                    n += 1
            for kd in ("mixed", "single"):
                ks = [k for k in members if kind[k] == kd]
                whole = together = pairs = 0
                for k in ks:
                    ids = [cid.get(r, ("solo", r)) for r in members[k]]
                    whole += len(set(ids)) == 1
                    cnt = collections.Counter(ids)
                    m = len(ids)
                    pairs += m * (m - 1) // 2
                    together += sum(c * (c - 1) // 2 for c in cnt.values())
                print(f"{os.path.basename(run)}\t{stage}\t{len(ks)}\t{kd}\t{whole / len(ks):.3f}\t"
                      f"{together / pairs if pairs else float('nan'):.3f}")


if __name__ == "__main__":
    main()
