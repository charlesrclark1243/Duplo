#!/usr/bin/env python3
"""Score the partitioner ablations with exactly the metrics of the full-1M benchmark.

For each variant x accuracy x scope (viral / background / overall): pair-level and read-level
precision, recall and F1, imported unchanged from experiments/synthetic/score_full_1m.py so the
ablation numbers are directly comparable with the main tables. Also reports cluster-size
statistics, because the two partitioners differ first of all in how large they let clusters grow:
single linkage can chain, Leiden-CPM can fragment.

The printed table shows each variant's change relative to the baseline. The paper's numbers (Supplementary
Note S7) are the duplicate and pairwise classification of experiments/synthetic/score_ablations_dupclass.py
(slurm/synthetic/rescore_ablations_dupclass.sh), which rescores the same runs.
"""
import argparse
import os
import sys
from statistics import mean

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "synthetic"))
from score_full_1m import (SCOPES, clusters_json, load_truth, marked_from_clusters,  # noqa: E402
                           pair_level, read_level, sizes)


def size_stats(clusters, keep):
    s = [n for n in (sum(1 for x in m if keep(x)) for m in clusters) if n >= 2]
    if not s:
        return 0, 0, 0.0
    return len(s), max(s), mean(s)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--duplo-root", required=True, help="holds <variant>/<acc>_clusters.json")
    ap.add_argument("--variants", default="baseline,seq_leiden,anchor_cc")
    ap.add_argument("--accs", default="acc090,acc095,acc099")
    ap.add_argument("--tsv", required=True)
    args = ap.parse_args()
    variants = args.variants.split(",")
    accs = args.accs.split(",")

    rows = []
    for acc in accs:
        fam, ftype = load_truth(os.path.join(args.dataset, acc, "truth.tsv"))
        loaded = {}
        for v in variants:
            cl = clusters_json(os.path.join(args.duplo_root, v, f"{acc}_clusters.json"))
            if cl is None:
                print(f"WARNING: no clusters for {v} {acc}", file=sys.stderr)
            loaded[v] = cl
        for scope, pred in SCOPES:
            keep = (lambda p: (lambda r: p(ftype, r)))(pred)
            size = sizes(fam, keep)
            for v in variants:
                cl = loaded[v]
                if cl is None:
                    continue
                pl = pair_level(cl, fam, size, keep)
                rl = read_level(marked_from_clusters(cl), fam, size, keep)
                n, mx, mn = size_stats(cl, lambda r: r in fam and keep(r))
                rows.append((acc, scope, v, *pl, *rl, n, mx, mn))

    hdr = ["accuracy", "scope", "variant", "pair_P", "pair_R", "pair_F1",
           "read_P", "read_R", "read_F1", "n_clusters", "max_cluster", "mean_cluster"]
    with open(args.tsv, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join(f"{x:.6f}" if isinstance(x, float) else str(x) for x in r) + "\n")

    # Console table: absolute values for the baseline, deltas for the ablations.
    base = {(r[0], r[1]): r for r in rows if r[2] == "baseline"}
    print(f"\n{'acc':7} {'scope':10} {'variant':11} {'pairP':>7} {'pairR':>7} {'pairF1':>7} "
          f"{'readP':>7} {'readR':>7} {'readF1':>7} {'clusters':>9} {'max':>6} {'mean':>6}")
    for r in rows:
        b = base.get((r[0], r[1]))
        if r[2] == "baseline" or b is None:
            vals = [f"{x:7.3f}" for x in r[3:9]]
        else:
            vals = [f"{x - y:+7.3f}" for x, y in zip(r[3:9], b[3:9])]
        print(f"{r[0]:7} {r[1]:10} {r[2]:11} {' '.join(vals)} {r[9]:9d} {r[10]:6d} {r[11]:6.1f}")
    print("\nBaseline rows are absolute; other variants are the change from the baseline.")


if __name__ == "__main__":
    main()
