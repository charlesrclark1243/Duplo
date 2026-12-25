#!/usr/bin/env python3
"""Does Duplo keep a rare parent molecule that has a highly similar, more abundant neighbor?

For one held-out library, every on-target (TELSEQ) parent with reads in Duplo's output is
classed as
  represented  it has a read of its own in the output (a singleton), or it is the majority (or a
               tied majority) parent of at least one cluster, so some output sequence stands for it;
  absorbed     every one of its reads sits in a cluster dominated by another parent, so its
               sequence survives only inside another molecule's consensus.
Family size f = the parent's reads in the truth table (PCR copies x sampling). For each parent,
its nearest MORE ABUNDANT neighbor is the parent with the highest pairwise ANI among those with a
larger family (uint8 parent-ANI matrix, the paper's pairwise identity), so absorption can be tabulated by
how similar and how much more abundant that neighbor is. For absorbed parents the parent that
absorbed it (the majority of the cluster holding most of its reads) and their ANI are recorded too.

With --partition coord, the same is computed for the coordinate-based tools' grouping (reads that
share reference, clipping-adjusted 5' position and strand in the alignment to the complete
reference, as reconstructed for scoring by score_full_1m.py); reads outside such groups, unaligned
reads included, are kept as themselves.

Writes <out>/<partition>_<lib>_<acc>_parents.tsv (one row per parent) and appends to <out>/summary.tsv:
  overall, by own family size, and by (ANI to nearest more abundant neighbor) x (abundance ratio).

  rare_parent_survival.py --lib s2026 --accs acc090,acc095,acc099 --out results/rare_parent
"""
import argparse
import json
import os
from collections import Counter, defaultdict

import numpy as np

from score_full_1m import clusters_bam

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.environ.get("DATA_DIR", os.path.join(os.path.dirname(REPO), "data"))
RES = os.path.join(REPO, "results", "heldout")
SIZE_BINS = [("1", 1, 1), ("2", 2, 2), ("3-5", 3, 5), ("6-20", 6, 20), (">20", 21, 10**9)]
ANI_BINS = [("<0.80", 0.0, 0.80), ("0.80-0.90", 0.80, 0.90), ("0.90-0.95", 0.90, 0.95),
            ("0.95-0.99", 0.95, 0.99), (">=0.99", 0.99, 1.01)]
RATIO_BINS = [("<=2x", 1.0, 2.0), ("2-10x", 2.0, 10.0), (">10x", 10.0, 1e18)]


def load_truth(path):
    founder, ftype = {}, {}
    with open(path) as f:
        next(f)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            founder[c[0]] = c[1]
            ftype[c[1]] = c[4]
    return founder, ftype


def nearest_more_abundant(M, idx_of, fam, parents, chunk=256):
    """For each parent: (ANI to, family size of) its most similar parent with a larger family."""
    n = M.shape[0]
    fcol = np.zeros(n, dtype=np.int64)
    for p, i in idx_of.items():
        fcol[i] = fam.get(p, 0)
    out = {}
    rows = [(p, idx_of[p]) for p in parents if p in idx_of]
    for a in range(0, len(rows), chunk):
        blk = rows[a:a + chunk]
        ri = np.array([i for _, i in blk])
        R = np.asarray(M[ri])                                   # chunk x n, uint8
        frow = fcol[ri]
        R = np.where(fcol[None, :] > frow[:, None], R, 0)
        R[np.arange(len(ri)), ri] = 0
        j = R.argmax(axis=1)
        best = R[np.arange(len(ri)), j]
        for k, (p, _) in enumerate(blk):
            out[p] = (best[k] / 255.0, int(fcol[j[k]]) if best[k] > 0 else 0)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lib", required=True)
    ap.add_argument("--accs", default="acc090,acc095,acc099")
    ap.add_argument("--setting", default="moderate")
    ap.add_argument("--duplo-subdir", default="", help="subdirectory of results/heldout/<lib>/ holding full_1m_duplo, e.g. crop0/ for the crop-0 runs (default: the original runs)")
    ap.add_argument("--partition", choices=("duplo", "coord"), default="duplo")
    ap.add_argument("--out", required=True)
    ap.add_argument("--limit", type=int, default=0, help="test only: first N on-target parents")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    ani_dir = f"{DATA}/Synth_heldout_{a.lib}_ani"
    ids = [l.strip() for l in open(f"{ani_dir}/founder_ani_matrix.tsv.ids")]
    idx_of = {p: i for i, p in enumerate(ids)}
    M = np.load(f"{ani_dir}/founder_ani_u8.npy", mmap_mode="r")

    summ_path = os.path.join(a.out, "summary.tsv")
    new = not os.path.exists(summ_path)
    summ = open(summ_path, "a")
    if new:
        summ.write("partition\tlib\tacc\ttable\tgroup\tparents\tabsorbed\tabsorbed_pct\n")

    nn = None
    for acc in a.accs.split(","):
        founder, ftype = load_truth(f"{DATA}/Synth_heldout_{a.lib}/{acc}/truth.tsv")
        fam = Counter(founder.values())
        if a.partition == "duplo":
            clusters = json.load(open(f"{RES}/{a.lib}/{a.duplo_subdir}full_1m_duplo/fullbench_{a.setting}/{acc}_clusters.json"))
        else:
            groups = clusters_bam(f"{RES}/{a.lib}/markdup_hostref/{acc}.sorted.bam")
            clusters = {str(i): m for i, m in enumerate(groups)}
            grouped = {r for m in groups for r in m}
            clusters["-1"] = [r for r in founder if r not in grouped]

        present, represented = set(), set()
        reads_in = defaultdict(Counter)        # parent -> cluster id -> its reads there
        majority = {}                          # cluster id -> majority parent(s)
        for cid, members in clusters.items():
            ps = [founder[r] for r in members if r in founder]
            if cid == "-1":
                for p in ps:
                    present.add(p); represented.add(p)
                continue
            cnt = Counter(ps)
            if not cnt:
                continue
            top = max(cnt.values())
            maj = [p for p, v in cnt.items() if v == top]
            majority[cid] = maj
            represented.update(maj)
            for p, v in cnt.items():
                present.add(p); reads_in[p][cid] += v
        targets = sorted(p for p in present if ftype.get(p) == "TELSEQ")
        if a.limit:
            targets = targets[:a.limit]
        if nn is None:                          # family sizes are shared by the three tiers
            nn = nearest_more_abundant(M, idx_of, fam, targets)

        rows = []
        for p in targets:
            ab = p not in represented
            ani_nn, f_nn = nn.get(p, (0.0, 0))
            absorber, ani_abs = "", ""
            if ab:
                cid = reads_in[p].most_common(1)[0][0]
                absorber = majority[cid][0]
                if p in idx_of and absorber in idx_of:
                    ani_abs = f"{M[idx_of[p], idx_of[absorber]] / 255.0:.3f}"
            rows.append((p, fam[p], int(ab), f"{ani_nn:.3f}", f_nn,
                         f"{(f_nn / fam[p]) if fam[p] else 0:.2f}", absorber, ani_abs))
        with open(os.path.join(a.out, f"{a.partition}_{a.lib}_{acc}_parents.tsv"), "w") as o:
            o.write("parent\tfamily_size\tabsorbed\tnn_ani\tnn_family_size\tnn_ratio\tabsorbed_by\tani_to_absorber\n")
            for r in rows:
                o.write("\t".join(map(str, r)) + "\n")

        def emit(table, group, sel):
            n = len(sel); k = sum(r[2] for r in sel)
            summ.write(f"{a.partition}\t{a.lib}\t{acc}\t{table}\t{group}\t{n}\t{k}\t{(100 * k / n) if n else float('nan'):.2f}\n")

        emit("overall", "all", rows)
        for lab, lo, hi in SIZE_BINS:
            emit("own_family_size", lab, [r for r in rows if lo <= r[1] <= hi])
        for alab, alo, ahi in ANI_BINS:
            for rlab, rlo, rhi in RATIO_BINS:
                sel = [r for r in rows if r[4] > 0 and alo <= float(r[3]) < ahi and rlo < float(r[5]) <= rhi]
                emit("nn_ani_x_ratio", f"{alab}|{rlab}", sel)
        print(f"{a.partition} {a.lib} {acc}: {len(rows)} on-target parents, "
              f"{sum(r[2] for r in rows)} absorbed ({100 * sum(r[2] for r in rows) / len(rows):.2f}%)", flush=True)
    summ.close()


if __name__ == "__main__":
    main()
