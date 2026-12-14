#!/usr/bin/env python3
"""Evaluate one tuning run (experiments/synthetic/TUNING_PLAN.md) on the viral reads of one accuracy tier:
readwise, pairwise, and B-cubed precision / recall / F1, with the functions of score_full_1m.py, so each
tool's grouping and removed set are rebuilt exactly as in the paper's evaluation:

  --kind duplo      groups = clusters_json(--clusters); removed = all but the first member of each group
  --kind telsvirus  groups = cc_partition(clusters_json_telsvirus(--clusters)); removed as for Duplo
  --kind baseline   removed = --dups; groups = clusters_json(--clusters) if given (Clumpify has none)

Writes one header line and one row to --out (one file per run, so array tasks never share a file):
  dataset accuracy tool params read_P read_R read_F1 pair_P pair_R pair_F1 b3_P b3_R b3_F1
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_full_1m import (b3_level, cc_partition, clusters_json, clusters_json_telsvirus, load_truth, marked_from_clusters,  # noqa: E402
                           marked_txt, pair_level, read_level, sizes)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--kind", required=True, choices=["duplo", "telsvirus", "baseline"])
    ap.add_argument("--clusters", default="")
    ap.add_argument("--dups", default="")
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--accuracy", required=True)
    ap.add_argument("--tool", required=True)
    ap.add_argument("--params", required=True, help="e.g. delta=0.20;phi_end=0.75")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    fam, ftype = load_truth(a.truth)
    keep = lambda r: ftype.get(r) == "TELSEQ"   # viral (on-target) reads
    size = sizes(fam, keep)
    load = clusters_json_telsvirus if a.kind == "telsvirus" else clusters_json
    groups = load(a.clusters) if a.clusters else None
    if a.kind == "telsvirus" and groups is not None:
        groups = cc_partition(groups)
    if a.kind == "baseline":
        removed = marked_txt(a.dups)
    else:
        removed = marked_from_clusters(groups) if groups is not None else None
    if removed is None:
        sys.exit(f"no removed set for {a.tool} {a.params} {a.accuracy}")
    nan = (float("nan"),) * 3
    rl = read_level(removed, fam, size, keep)
    pl = pair_level(groups, fam, size, keep) if groups is not None else nan
    bl = b3_level(groups, fam, size, keep) if groups is not None else nan
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as o:
        o.write("dataset\taccuracy\ttool\tparams\tread_P\tread_R\tread_F1\tpair_P\tpair_R\tpair_F1\tb3_P\tb3_R\tb3_F1\n")
        o.write("\t".join([a.dataset, a.accuracy, a.tool, a.params] + [f"{v:.6f}" for v in rl + pl + bl]) + "\n")
    print(f"{a.tool} {a.params} {a.accuracy}: read F1 {rl[2]:.4f}  pair F1 {pl[2]:.4f}  B3 F1 {bl[2]:.4f}")


if __name__ == "__main__":
    main()
