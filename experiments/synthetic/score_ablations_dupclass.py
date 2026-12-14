#!/usr/bin/env python3
"""Duplicate and pairwise classification for every variant of one ablation or sensitivity run
(2026-12-14), so Supplementary Notes S4, S7 and S8 use the paper's metrics.

The ablation runs (Duplo-ablations: ablations_crop0, sensitivity_crop0) were scored with
score_full_1m.py, whose read-level columns are the older readwise metric. This rescores the same
outputs; nothing is rerun. <root>/duplo/<variant>/<acc>_clusters.json for every variant found is
scored with the functions score_dup_class.py uses (pair_level, dup_class_level of score_full_1m.py),
loading each accuracy's truth table once.

  score_ablations_dupclass.py --dataset <library with acc0{90,95,99}/truth.tsv> --root <run dir> \
      --tsv out.tsv [--accs acc090 acc095 acc099] [--variants baseline,seq_leiden]
Output columns: accuracy scope variant pair_P pair_R pair_F1 dup_P dup_R dup_F1 n_reads_grouped.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_full_1m import SCOPES, clusters_json, dup_class_level, load_truth, pair_level, sizes  # noqa: E402


def fmt(x):
    return "NA" if x is None or x != x else f"{x:.6f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--root", required=True, help="run directory holding duplo/<variant>/")
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--accs", nargs="+", default=["acc090", "acc095", "acc099"])
    ap.add_argument("--variants", default="", help="comma list; default every directory under <root>/duplo")
    a = ap.parse_args()
    vdir = os.path.join(a.root, "duplo")
    variants = a.variants.split(",") if a.variants else sorted(
        v for v in os.listdir(vdir) if os.path.isdir(os.path.join(vdir, v)))
    rows = []
    for acc in a.accs:
        fam, ftype = load_truth(f"{a.dataset}/{acc}/truth.tsv")
        for v in variants:
            p = os.path.join(vdir, v, f"{acc}_clusters.json")
            if not os.path.exists(p):
                print(f"{acc} {v}: no clusters.json, skipped", file=sys.stderr)
                continue
            cl = clusters_json(p)
            grouped = sum(len(g) for g in cl)
            for scope, pred in SCOPES:
                keep = (lambda q: (lambda r: q(ftype, r)))(pred)
                size = sizes(fam, keep)
                pl = pair_level(cl, fam, size, keep)
                dl = dup_class_level(cl, fam, size, keep)
                rows.append([acc, scope, v] + [fmt(x) for x in pl + dl] + [str(grouped)])
            print(f"{acc} {v} done", file=sys.stderr)
    os.makedirs(os.path.dirname(os.path.abspath(a.tsv)), exist_ok=True)
    with open(a.tsv, "w") as f:
        f.write("accuracy\tscope\tvariant\tpair_P\tpair_R\tpair_F1\tdup_P\tdup_R\tdup_F1\tn_reads_grouped\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    print(f"wrote {a.tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
