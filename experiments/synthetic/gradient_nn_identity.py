#!/usr/bin/env python3
"""Nearest-neighbor identity of each similarity subset (Supplementary Note S2).

The x axis of Supplementary Figure S2 is each subset's mean pairwise parent identity. The
closest relative of each parent is also of interest, since a mixture can hold a few near-identical strains
inside a set that is diverse on average. For every subsample (selected_founders.txt) this reports
the mean pairwise identity (as on the axis), and the mean, median, and minimum over parents of
each parent's highest identity to any other parent of the subsample, plus the share of parents
with a neighbor at least 0.99 identical. One row per subsample, then one summary row per floor.

  gradient_nn_identity.py --chains data/Synth_heldout_s2026_chain,data/Synth_heldout_s2026_chain_ext \
      --out results/heldout/s2026/gradient_nn_identity.tsv
"""
import argparse
import os
from collections import defaultdict

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.environ.get("DATA_DIR", os.path.join(os.path.dirname(REPO), "data"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--chains", required=True, help="comma-separated chain directories with grid.tsv")
    ap.add_argument("--lib", default="s2026")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ani = f"{DATA}/Synth_heldout_{a.lib}_ani"
    ids = [l.strip() for l in open(f"{ani}/founder_ani_matrix.tsv.ids")]
    idx_of = {p: i for i, p in enumerate(ids)}
    M = np.load(f"{ani}/founder_ani_u8.npy", mmap_mode="r")
    rows, per_floor = [], defaultdict(list)
    for chain in a.chains.split(","):
        grid = os.path.join(chain, "grid.tsv")
        if not os.path.exists(grid):
            print(f"skip {chain}: no grid.tsv", flush=True)
            continue
        with open(grid) as f:
            hdr = next(f).rstrip("\n").split("\t")
            for ln in f:
                g = dict(zip(hdr, ln.rstrip("\n").split("\t")))
                sel = os.path.join(chain, g["label"], "selected_founders.txt")
                if not os.path.exists(sel):
                    continue
                ps = list(dict.fromkeys(l.split()[0] for l in open(sel) if l.strip() and not l.startswith("#")))  # file lists each parent twice
                ix = np.array([idx_of[p] for p in ps if p in idx_of])
                if len(ix) < 2:
                    continue
                S = np.asarray(M[np.ix_(ix, ix)], dtype=np.float64) / 255.0
                np.fill_diagonal(S, np.nan)
                nn = np.nanmax(S, axis=1)
                r = (os.path.basename(chain.rstrip("/")), g["label"], float(g["floor_y"]), len(ix),
                     np.nanmean(S), nn.mean(), np.median(nn), nn.min(), float((nn >= 0.99).mean()))
                rows.append(r)
                per_floor[round(r[2], 3)].append(r)
    with open(a.out, "w") as o:
        o.write("chain\tlabel\tfloor\tparents\tmean_pairwise\tnn_mean\tnn_median\tnn_min\tshare_nn_ge_0.99\n")
        for r in sorted(rows, key=lambda x: (x[2], x[1])):
            o.write("\t".join([r[0], r[1], f"{r[2]:.3f}", str(r[3])] + [f"{x:.4f}" for x in r[4:]]) + "\n")
        o.write("# per floor: floor, subsamples, mean of mean_pairwise, mean of nn_mean, mean of nn_median, "
                "mean of share_nn_ge_0.99\n")
        for fl in sorted(per_floor):
            v = per_floor[fl]
            o.write(f"# {fl:.3f}\t{len(v)}\t" + "\t".join(f"{np.mean([x[i] for x in v]):.4f}" for i in (4, 5, 6, 8)) + "\n")
    print(f"wrote {a.out}: {len(rows)} subsamples over {len(per_floor)} floors", flush=True)


if __name__ == "__main__":
    main()
