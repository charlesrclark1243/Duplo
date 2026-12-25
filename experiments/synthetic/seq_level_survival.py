#!/usr/bin/env python3
"""Sequence-level parent survival: does a lost parent molecule also lose its sequence?

rare_parent_survival.py classes every on-target parent as represented or lost. Two parents with
identical sequence are distinct molecules, but losing one of them loses no sequence information
if the other is still represented. Here on-target parents are joined into sequence classes by
pairwise identity (one minus edit distance over the longer length, the uint8 parent identity matrix, rounded to 1/255): identity
>= 0.998 (matrix value 255, identical up to rounding) and, separately, >= 0.99 (value >= 253).
For each class threshold, partition (duplo | coord), library, and accuracy it reports:
  parents, parents lost, classes, classes lost (every member lost), and the share of lost
  parents whose class still has a represented member (sequence kept);
overall and for parents whose nearest more abundant neighbor is >= 0.99 identical.

Reads results/rare_parent/{partition}_{lib}_{acc}_parents.tsv (rare_parent_survival.py).

  seq_level_survival.py --rare results/rare_parent --out results/rare_parent/seq_level.tsv
"""
import argparse
import os
from collections import defaultdict

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.environ.get("DATA_DIR", os.path.join(os.path.dirname(REPO), "data"))
THRESH = [("0.998", 255), ("0.99", 253)]


def classes_for(lib, parents, chunk=256):
    ani = f"{DATA}/Synth_heldout_{lib}_ani"
    ids = [l.strip() for l in open(f"{ani}/founder_ani_matrix.tsv.ids")]
    idx_of = {p: i for i, p in enumerate(ids)}
    M = np.load(f"{ani}/founder_ani_u8.npy", mmap_mode="r")
    tp = [p for p in parents if p in idx_of]
    tidx = np.array([idx_of[p] for p in tp])
    order = np.argsort(tidx)                       # read rows in file order
    out = {}
    for name, u8 in THRESH:
        us, vs = [], []
        for a in range(0, len(tp), chunk):
            rows = order[a:a + chunk]
            R = np.asarray(M[tidx[rows]])[:, tidx]  # chunk x targets
            ii, jj = np.nonzero(R >= u8)
            keep = jj > rows[ii]                    # each pair once
            us.append(rows[ii[keep]].astype(np.int64))
            vs.append(jj[keep].astype(np.int64))
        u = np.concatenate(us) if us else np.zeros(0, np.int64)
        v = np.concatenate(vs) if vs else np.zeros(0, np.int64)
        lab = np.arange(len(tp))                    # connected components by min-label propagation
        while True:
            m = np.minimum(lab[u], lab[v])
            old = lab.copy()
            np.minimum.at(lab, u, m)
            np.minimum.at(lab, v, m)
            while True:                             # pointer jumping
                nl = lab[lab]
                if np.array_equal(nl, lab):
                    break
                lab = nl
            if np.array_equal(lab, old):
                break
        out[name] = {tp[i]: int(lab[i]) for i in range(len(tp))}
        print(f"  {lib} >= {name}: {len(tp)} parents, {len(u)} pairs, {len(set(lab.tolist()))} classes", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rare", default="results/rare_parent")
    ap.add_argument("--libs", default="s2026,s2027,s2028")
    ap.add_argument("--accs", default="acc090,acc095,acc099")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    with open(a.out, "w") as o:
        o.write("threshold\tpartition\tlib\tacc\tsubset\tparents\tlost\tlost_pct\tclasses\tclasses_lost\t"
                "classes_lost_pct\tlost_with_sequence_kept\tlost_with_sequence_kept_pct\n")
        for lib in a.libs.split(","):
            tables = {}
            allp = set()
            for part in ("duplo", "coord"):
                for acc in a.accs.split(","):
                    rows = []
                    with open(f"{a.rare}/{part}_{lib}_{acc}_parents.tsv") as f:
                        next(f)
                        for ln in f:
                            c = ln.rstrip("\n").split("\t")
                            rows.append((c[0], int(c[2]), float(c[3])))   # parent, lost, nn identity
                    tables[(part, acc)] = rows
                    allp.update(r[0] for r in rows)
            cls = classes_for(lib, sorted(allp))
            for name, _ in THRESH:
                cmap = cls[name]
                for (part, acc), rows in tables.items():
                    rows = [r for r in rows if r[0] in cmap]
                    kept_cls = {cmap[p] for p, lost, _ in rows if not lost}
                    for subset, sel in (("all", rows), ("nn>=0.99", [r for r in rows if r[2] >= 0.99])):
                        n = len(sel)
                        lost = [p for p, l, _ in sel if l]
                        members = defaultdict(list)
                        for p, l, _ in sel:
                            members[cmap[p]].append(l)
                        ncl = len(members)
                        cl_lost = sum(1 for v in members.values() if all(v))
                        seq_kept = sum(1 for p in lost if cmap[p] in kept_cls)
                        pct = lambda x, y: f"{100 * x / y:.2f}" if y else "nan"
                        o.write("\t".join(map(str, [name, part, lib, acc, subset, n, len(lost), pct(len(lost), n),
                                                    ncl, cl_lost, pct(cl_lost, ncl), seq_kept,
                                                    pct(seq_kept, len(lost))])) + "\n")
            o.flush()
            print(f"{lib} done", flush=True)


if __name__ == "__main__":
    main()
