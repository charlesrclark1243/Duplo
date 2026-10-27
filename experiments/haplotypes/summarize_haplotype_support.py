#!/usr/bin/env python3
"""Summarize the serum haplotype checks (haplotype_support.py) and the variable-site comparison of
main-text Figure 7, per arm, over the dilution points with a depth above 25x before deduplication.

  variable sites   points at which an arm reports more variable sites than Duplo, fewer, or the same,
                   from results/haplotypes_fixedref/stability_full.tsv (fixedref_stability.py), over the
                   points both runs finished
  span             at the points with a baseline (the reads before deduplication; no pbmarkdup stand-in
                   since 2026-10-27, user: TELSVirus and pbmarkdup barely deduplicated and are left out of
                   the fixed-reference analysis), the arm's haplotypes, haplotype
                   sequence in genome lengths, median haplotypes covering a covered position, and genome
                   share covered, against the baseline's at the same points
  baseline         haplotypes at least 0.99 identical to a haplotype from the reads before deduplication
                   over their overlap (rows haplotype_support.py compared with pbmarkdup are dropped), minimum
                   identity, and haplotypes whose two halves follow different baseline haplotypes
  linkage          share of a haplotype's allele combinations at consecutive informative sites carried
                   by fewer than two raw reads, pooled and abundance-weighted, and haplotypes with more
                   than half unsupported

Writes <out> (key-value TSV) and prints it.
  summarize_haplotype_support.py --support results/haplotypes_fixedref/haplotype_support.tsv \
      --stability results/haplotypes_fixedref/stability_full.tsv --out results/haplotypes_fixedref/haplotype_support_summary.tsv
"""
import argparse

import numpy as np
import pandas as pd

LOW = {"apr03_bc08", "apr03_bc09", "apr07_bc07"}   # depth 25x or less before deduplication
L = 15072
ARMS = ("duplo", "picard", "samtools", "pre_dedup")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--support", required=True)
    ap.add_argument("--stability", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = []

    s = pd.read_csv(a.stability, sep="\t")
    s["point"] = s.replicate + "_" + s.dilution
    s = s[(s.status.eq("ok") | s.status.str.startswith(("failed", "no_result"))) & ~s.point.isin(LOW)]
    w = s.pivot_table(index="point", columns="arm", values="snv_sites")
    for arm in ARMS:
        if arm == "duplo" or arm not in w:
            continue
        x = w[["duplo", arm]].dropna()
        out += [(f"sites_duplo_more_than_{arm}", int((x.duplo > x[arm]).sum())),
                (f"sites_duplo_fewer_than_{arm}", int((x.duplo < x[arm]).sum())),
                (f"sites_points_{arm}", len(x))]

    t = pd.read_csv(a.support, sep="\t")
    t = t[~t.point.isin(LOW) & t.arm.isin(ARMS)]
    cov = {}
    for (p, arm), g in t.groupby(["point", "arm"]):
        c = np.zeros(L, int)
        for st, en in zip(g.start, g.end):
            c[st:en] += 1
        cov[(p, arm)] = (len(g), (g.end - g.start).sum() / L, float(np.median(c[c > 0])) if (c > 0).any() else 0.0, (c > 0).mean())
    base = {}
    for p in t.point.unique():
        for b in ("pre_dedup",):
            if (p, b) in cov:
                base[p] = b
                break
    out.append(("baseline_points", len(base)))
    out.append(("baseline_points_pre_dedup", sum(v == "pre_dedup" for v in base.values())))
    for arm in ARMS:
        pts = [p for p in base if (p, arm) in cov and base[p] != arm]
        if not pts or arm == "pre_dedup":
            continue
        out += [(f"span_points_{arm}", len(pts)),
                (f"span_haps_{arm}", sum(cov[(p, arm)][0] for p in pts)),
                (f"span_haps_baseline_vs_{arm}", sum(cov[(p, base[p])][0] for p in pts)),
                (f"span_genomes_{arm}", round(sum(cov[(p, arm)][1] for p in pts), 1)),
                (f"span_genomes_baseline_vs_{arm}", round(sum(cov[(p, base[p])][1] for p in pts), 1)),
                (f"span_layers_median_{arm}", float(np.median([cov[(p, arm)][2] for p in pts]))),
                (f"span_layers_median_baseline_vs_{arm}", float(np.median([cov[(p, base[p])][2] for p in pts]))),
                (f"span_covered_median_{arm}", round(float(np.median([cov[(p, arm)][3] for p in pts])), 2)),
                (f"span_covered_median_baseline_vs_{arm}", round(float(np.median([cov[(p, base[p])][3] for p in pts])), 2))]

    b = t[t.best_identity.notna() & t.baseline.eq("pre_dedup") & ~t.arm.eq("pre_dedup")]
    for arm, g in b.groupby("arm"):
        out += [(f"baseline_haps_{arm}", len(g)),
                (f"baseline_ge099_share_{arm}", round((g.best_identity >= 0.99).mean(), 3)),
                (f"baseline_min_identity_{arm}", round(g.best_identity.min(), 3)),
                (f"baseline_half_switch_{arm}", int(g.half_switch.fillna(0).sum()))]

    k = t[t.pairs > 0].copy()
    k["frac"] = k.unsupported_pairs / k.pairs
    for arm, g in k.groupby("arm"):
        out += [(f"linkage_haps_{arm}", len(g)),
                (f"linkage_unsupported_{arm}", round(g.unsupported_pairs.sum() / g.pairs.sum(), 3)),
                (f"linkage_unsupported_weighted_{arm}", round(float(np.average(g.frac, weights=g.abundance.astype(float))), 3)),
                (f"linkage_haps_majority_unsupported_{arm}", int((g.frac > 0.5).sum()))]

    with open(a.out, "w") as f:
        f.write("measure\tvalue\n")
        for key, v in out:
            f.write(f"{key}\t{v}\n")
            print(f"{key}\t{v}")


if __name__ == "__main__":
    main()
