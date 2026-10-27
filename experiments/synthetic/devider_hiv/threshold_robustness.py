#!/usr/bin/env python3
"""Is the 10% recovery threshold of the seven-strain benchmark safe, and do the results depend on it?

benchmark.py score counts a strain as recovered when a reconstructed haplotype covers at least 80% of
OR483991.1 and of the informative SNP sites and differs from the strain at no more than 10% of the
sites it covers (reviewer, 2026-10-24: justify that threshold). Two checks, from the same projection
onto OR483991.1 and the same one-to-one matching as benchmark.py:
  separation   for every pair of the seven strains, the share of informative sites at which they
               differ; a threshold well below the smallest separation cannot match a haplotype to the
               wrong strain
  rescoring    strains recovered per run at maximum site error 0.10 (the declared value), 0.05, and
               0.02, the breadth criteria unchanged

Writes <root>/threshold_robustness.tsv and prints the separation and a per-arm summary.
  threshold_robustness.py [--thresholds 0.10,0.05,0.02]
"""
import argparse
import collections
import csv
import itertools
import os
import re
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from benchmark import DATA, GENOMES, REFERENCE, ROOT, WS, fasta, projected   # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--thresholds", default="0.10,0.05,0.02")
    a = ap.parse_args()
    ths = [float(x) for x in a.thresholds.split(",")]
    ref = fasta(DATA / "reference.fasta")[REFERENCE]
    true = fasta(DATA / "truth.fasta")
    vectors = {g: projected(s, ref)[0] for g, s in true.items()}
    sites = [p for p in range(len(ref)) if all(v.get(p) in "ACGT" if v.get(p) else False for v in vectors.values())
             and len({v[p] for v in vectors.values()}) > 1]
    sep = {(g, h): sum(vectors[g][p] != vectors[h][p] for p in sites) / len(sites)
           for g, h in itertools.combinations(GENOMES, 2)}
    print(f"{len(sites)} informative sites; pairwise strain separation: min {min(sep.values()):.3f}, "
          f"median {np.median(list(sep.values())):.3f}, max {max(sep.values()):.3f}")

    rows = []
    tasks = [ln.split() for ln in (WS / "Jobs/devider_hiv_rvhaplo_tasks.tsv").read_text().splitlines()]
    for c, arm in tasks:
        run = ROOT / c / "rvhaplo" / arm / "runs" / REFERENCE
        f = run / "rvhaplo_haplotypes.fasta"
        haps = fasta(f) if f.exists() else {}
        info = []
        for name, s in haps.items():
            calls = projected(s, ref)[0]
            covered = [p for p in sites if calls.get(p) in ("A", "C", "G", "T")]
            errors = [sum(calls[p] != vectors[g][p] for p in covered) / len(covered) if covered else 1 for g in GENOMES]
            info.append((errors, len(calls) / len(ref) >= .8 and len(covered) / len(sites) >= .8))
        row = dict(condition=c, arm=arm, haplotypes=len(haps))
        for t in ths:
            rec = 0
            if info:
                cost = np.array([[e + (0 if ok and e <= t else 100) for e in errs] for errs, ok in info])
                ii, jj = linear_sum_assignment(cost)
                rec = sum(1 for i, j in zip(ii, jj) if info[i][1] and info[i][0][j] <= t)
            row[f"recovered_{t:.2f}"] = rec
        rows.append(row)
    out = ROOT / "threshold_robustness.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    with open(ROOT / "strain_separation.tsv", "w") as fh:
        fh.write("strain_a\tstrain_b\tsites_differing_frac\n")
        for (g, h), v in sorted(sep.items()):
            fh.write(f"{g}\t{h}\t{v:.4f}\n")
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        for t in ths:
            by[r["arm"]][t].append(r[f"recovered_{t:.2f}"])
    for arm, d in by.items():
        print(arm, "  ".join(f"<= {t:.2f}: mean {np.mean(v):.2f} ({min(v)}-{max(v)})" for t, v in d.items()))
    print("wrote", out)


if __name__ == "__main__":
    main()
