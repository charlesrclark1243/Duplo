#!/usr/bin/env python3
"""Two-haplotype libraries, scored with the categories of the oral resampling comparison
(experiments/haplotypes/compare_haplotype_sets.py: identical, within 0.1%, within 0.5%; user, 2026-11-03).
Every RVHaplo run under <root>/rvhaplo/<arm>/<library>/ of each --root (finished runs only) is scored in two ways.

Against the truth (one row per run, truth.tsv). Each reconstructed haplotype is aligned within var0 and
within var1 (edlib, infix: the haplotype whole, the genome where it lies), and its distance to the nearer
of the two is the edit distance (substitutions and indels) per base of the haplotype.
  haplotypes                  reconstructed haplotypes
  identical, match_01, match_05  share of them identical to / within 0.1% / within 0.5% of the nearer
                              true haplotype
  var0_*, var1_*              1 if some haplotype spanning at least --min-span of the genome is nearest to
                              that true haplotype at that distance (identical, 0.1%, 0.5%)
  both_*                      var0 and var1 both recovered so
At low divergence, 0.5% can hold for both true haplotypes (var1 differs from var0 at 0.3% of positions
at the lowest divergence): each haplotype counts toward its nearer one only.

Arm against arm (one row per pair, pairs.tsv), exactly as on the oral samples: every haplotype is placed
on var0's coordinates (its alignment, insertions dropped), and each is matched to the nearest haplotype of
the other run by substitutions over the positions both cover (at least 200).
  identical                   the two runs' haplotype sequences are the same (names aside)
  match_01, match_05          share of both runs' haplotypes, pooled, whose nearest is within 0.1% / 0.5%
  major_dist                  median nearest distance of the haplotypes of at least 5% abundance
Pairs: Picard against a random subset of the reads before deduplication at its count, Duplo's output at
its count against that random subset, and Picard against Duplo's output at its count, each on the exact
and on the degraded (deg95) reference; Picard exact against Picard degraded; and the existing pairs of
the main control (Duplo against the reads before deduplication at its count).
Prints the mean of each column by arm and by kind of pair.
  match_haplotypes.py [--root results/minor_haplotypes --root results/minor_haplotypes_degraded]
                      [--out results/minor_haplotypes_degraded]
"""
import argparse
import csv
import glob
import os
import re
import statistics

import edlib

THRESH = (("identical", 0.0), ("01", 0.001), ("05", 0.005))
PAIRS = [("exact: Picard vs random at its count", "picard", "raw_at_picard"),
         ("exact: Duplo subset vs random at Picard's count", "duplo_at_picard", "raw_at_picard"),
         ("exact: Picard vs Duplo subset at its count", "picard", "duplo_at_picard"),
         ("deg95: Picard vs random at its count", "picard_deg95", "raw_at_picard_deg95"),
         ("deg95: Duplo subset vs random at Picard's count", "duplo_at_picard_deg95", "raw_at_picard_deg95"),
         ("deg95: Picard vs Duplo subset at its count", "picard_deg95", "duplo_at_picard_deg95"),
         ("Picard exact vs Picard deg95", "picard", "picard_deg95"),
         ("exact: Duplo vs random at its count", "duplo", "raw_at_duplo")]


def fasta(path):
    out, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line.upper())
    return {k: "".join(v) for k, v in out.items()}


def truth(data):
    var0 = next(iter(fasta(os.path.join(data, "fragments.fa.ref.fa")).values()))
    v1 = list(var0)
    for row in csv.DictReader(open(os.path.join(data, "fragments.fa.snps.tsv")), delimiter="\t"):
        p = int(row["pos"])
        assert var0[p] == row["major"], (data, p)
        v1[p] = row["minor"]
    return var0, "".join(v1)


def place(hap, var0):
    """(row on var0's coordinates, '-' where not covered; span as a share of var0)."""
    r = edlib.align(hap, var0, mode="HW", task="path")
    start, end = r["locations"][0]
    row = ["-"] * len(var0)
    t, q = start, 0
    for n, op in re.findall(r"(\d+)([=XID])", r["cigar"]):
        n = int(n)
        if op in "=X":
            row[t:t + n] = hap[q:q + n]
            t += n; q += n
        elif op == "I":
            q += n
        else:
            t += n
    return "".join(row), (end + 1 - start) / len(var0)


def nearest(A, B):
    out = []
    for ab, q in A:
        best = None
        for _, r in B:
            both = [(x, y) for x, y in zip(q, r) if x != "-" and y != "-"]
            if len(both) >= 200:
                d = sum(x != y for x, y in both) / len(both)
                best = d if best is None or d < best else best
        if best is not None:
            out.append((ab, best))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", action="append")
    ap.add_argument("--min-span", type=float, default=0.8)
    ap.add_argument("--out", default="results/minor_haplotypes_degraded")
    a = ap.parse_args()
    roots = a.root or ["results/minor_haplotypes", "results/minor_haplotypes_degraded"]
    runs = {}   # (library, arm) -> fasta
    for root in roots:
        for d in sorted(glob.glob(os.path.join(root, "rvhaplo", "*", "*_acc0*"))):
            if glob.glob(os.path.join(d, "runs", "*.done")):
                runs[(os.path.basename(d), os.path.basename(os.path.dirname(d)))] = \
                    os.path.join(d, "runs", "var0", "rvhaplo_haplotypes.fasta")
    data_root = os.path.join(roots[0], "data")
    trows, prows, placed = [], [], {}
    for lib in sorted({k[0] for k in runs}):
        cond, acc = lib.rsplit("_", 1)
        var0, var1 = truth(os.path.join(data_root, cond))
        div, minor = cond[3:].split("_minor")
        for arm in sorted(arm for l, arm in runs if l == lib):
            f = runs[(lib, arm)]
            haps = fasta(f) if os.path.exists(f) else {}
            rows, dists = [], []
            for n, h in haps.items():
                ab = re.search(r"abundance_([0-9.eE+-]+)", n)
                row, span = place(h, var0)
                rows.append((float(ab.group(1)) if ab else 0.0, row))
                d0 = edlib.align(h, var0, mode="HW", task="distance")["editDistance"] / len(h)
                d1 = edlib.align(h, var1, mode="HW", task="distance")["editDistance"] / len(h)
                dists.append(("var0" if d0 <= d1 else "var1", min(d0, d1), span))
            placed[(lib, arm)] = rows
            r = dict(divergence=div, minor_pct=minor, acc=acc, arm=arm, haplotypes=len(haps))
            for lab, t in THRESH:
                key = "identical" if lab == "identical" else f"match_{lab}"
                r[key] = round(sum(d <= t for _, d, _ in dists) / len(dists), 3) if dists else ""
            for lab, t in THRESH:
                for v in ("var0", "var1"):
                    r[f"{v}_{lab}"] = int(any(w == v and d <= t and s >= a.min_span for w, d, s in dists))
                r[f"both_{lab}"] = r[f"var0_{lab}"] * r[f"var1_{lab}"]
            trows.append(r)
        for kind, x, y in PAIRS:
            if (lib, x) not in placed or (lib, y) not in placed:
                continue
            X, Y = placed[(lib, x)], placed[(lib, y)]
            same = sorted(fasta(runs[(lib, x)]).values()) == sorted(fasta(runs[(lib, y)]).values()) \
                if os.path.exists(runs[(lib, x)]) and os.path.exists(runs[(lib, y)]) else False
            pool = nearest(X, Y) + nearest(Y, X)
            major = [d for ab, d in pool if ab >= 0.05]
            prows.append(dict(divergence=div, minor_pct=minor, acc=acc, kind=kind, a=x, b=y, identical=int(same),
                              n_a=len(X), n_b=len(Y),
                              match_01=round(sum(d <= 0.001 for _, d in pool) / len(pool), 3) if pool else "",
                              match_05=round(sum(d <= 0.005 for _, d in pool) / len(pool), 3) if pool else "",
                              major_dist=round(statistics.median(major), 5) if major else ""))
    os.makedirs(a.out, exist_ok=True)
    for name, rows in (("truth_matches.tsv", trows), ("pair_matches.tsv", prows)):
        if not rows:
            continue
        with open(os.path.join(a.out, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {a.out}/truth_matches.tsv ({len(trows)} runs), pair_matches.tsv ({len(prows)} pairs)\n")

    def mean(xs):
        xs = [x for x in xs if x != ""]
        return statistics.mean(xs) if xs else float("nan")
    print("Against the truth: share of haplotypes identical / within 0.1% / within 0.5%; true haplotypes recovered")
    print(f"{'arm':24s} {'n':>3s} {'haps':>5s} {'ident':>6s} {'<=0.1%':>7s} {'<=0.5%':>7s} "
          f"{'var1 id':>8s} {'var1 .1':>8s} {'var1 .5':>8s} {'both id':>8s} {'both .1':>8s} {'both .5':>8s}")
    for arm in sorted({r["arm"] for r in trows}):
        g = [r for r in trows if r["arm"] == arm]
        print(f"{arm:24s} {len(g):3d} {mean([r['haplotypes'] for r in g]):5.2f} {mean([r['identical'] for r in g]):6.2f} "
              f"{mean([r['match_01'] for r in g]):7.2f} {mean([r['match_05'] for r in g]):7.2f} "
              + " ".join(f"{mean([r[k] for r in g]):8.2f}" for k in
                         ("var1_identical", "var1_01", "var1_05", "both_identical", "both_01", "both_05")))
    print("\nArm against arm (as on the oral samples)")
    print(f"{'kind':50s} {'n':>3s} {'identical':>9s} {'<=0.1%':>7s} {'<=0.5%':>7s} {'major dist':>11s}")
    for kind, _, _ in PAIRS:
        g = [r for r in prows if r["kind"] == kind]
        if g:
            print(f"{kind:50s} {len(g):3d} {sum(r['identical'] for r in g):4d}/{len(g):<4d} {mean([r['match_01'] for r in g]):7.2f} "
                  f"{mean([r['match_05'] for r in g]):7.2f} {100 * mean([r['major_dist'] for r in g]):10.3f}%")


if __name__ == "__main__":
    main()
