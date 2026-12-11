#!/usr/bin/env python3
"""Haplotype reconstruction against a known answer (main-text figure of Section 2.2.6).

RVHaplo on each arm's full output of two simulated mixtures whose haplotypes are known, drawn in the
style of the serum haplotype figure (plot_haplotypes_vs_predup.py): Duplo and Picard MarkDuplicates
as bars in the colors of main-text Figure 2, the reads before deduplication as a dashed line.
  (A) two-haplotype libraries (minor_rvhaplo.sh, score_rvhaplo.py --min-sites 0.8): libraries, of the
      21 at each minor share (seven divergences x three accuracies), in which RVHaplo returned one
      haplotype assigned to each true haplotype, and no other (correctly assigned: 90% agreement at the
      substitution sites a haplotype covers, and at least 80% of the sites covered, matching the
      seven-strain criterion; user, 2026-10-28; Supplementary Table S33);
  (B) seven-strain mixture (devider_hiv, benchmark.py score): strains recovered, of 7, mean of the
      three libraries at each nominal accuracy, with each library as a dot.
Exact values: Supplementary Tables S32 and S33.

  plot_ground_truth_haplotypes.py --minor results/minor_haplotypes/rvhaplo_truth_minsites80.tsv \
      --hiv7 results/devider_hiv7/rvhaplo_summary.tsv --out <Overleaf clone>/figures/ground_truth_haplotypes
"""
import argparse
import csv
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
BLUE, ORANGE = "#2a78d6", "#eb6834"                                    # as in main-text Figure 2
ARMS = [("duplo", "Duplo", BLUE), ("picard", "Picard MarkDuplicates", ORANGE)]
BASE = "pre_dedup"
W = 0.34


def read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def panel(ax, groups, values, base, ymax, ylabel, title, dots=None):
    ax.grid(axis="y", color=GRID, lw=0.7); ax.set_axisbelow(True)
    for x, g in enumerate(groups):
        for t, (arm, _, color) in enumerate(ARMS):
            xx = x + (t - 0.5) * W
            ax.bar(xx, values[arm][g], width=W, color=color, edgecolor="white", linewidth=0.4, zorder=2)
            if dots:
                ax.scatter([xx] * len(dots[arm][g]), dots[arm][g], s=9, color=INK, zorder=3, linewidths=0)
        ax.hlines(base[g], x - 0.45, x + 0.45, colors=INK, linestyles="--", lw=1.1, zorder=4)
    ax.set_xticks(range(len(groups)))
    ax.set_ylim(0, ymax); ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=9, color=INK, fontweight="bold")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--minor", required=True)
    ap.add_argument("--hiv7", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    # (A) two-haplotype libraries: correctly assigned libraries per minor share
    shares = ["0.25", "0.04", "0.02", "0.01"]
    exact = defaultdict(lambda: defaultdict(int))
    n = defaultdict(int)
    for r in read(a.minor):
        if r["arm"] not in (BASE, "duplo", "picard"):             # depth-control arms are not drawn
            continue
        k = f"{float(r['minor_frac']):g}"
        exact[r["arm"]][k] += int(r["correct"])
        n[(r["arm"], k)] += 1
    assert all(v == 21 for v in n.values()) and len(n) == 12, n

    # (B) seven-strain mixture: strains recovered per nominal accuracy
    accs = ["090", "095", "099"]
    rec = defaultdict(lambda: defaultdict(list))
    for r in read(a.hiv7):
        if not r["condition"].startswith("pcr_"):
            continue
        acc = r["condition"].split("_")[1][3:]
        rec[r["arm"]][acc].append(int(r["recovered_haplotypes"]))
    assert all(len(rec[arm][acc]) == 3 for arm in (BASE, "duplo", "picard") for acc in accs)
    mean = {arm: {acc: sum(v) / len(v) for acc, v in d.items()} for arm, d in rec.items()}

    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.0, 2.9))
    panel(axa, shares, {arm: exact[arm] for arm, _, _ in ARMS}, exact[BASE], 21,
          "Correctly assigned (of 21)", "Two haplotypes")
    axa.set_xticklabels([f"{100 * float(s):g}%" for s in shares])
    axa.set_xlabel("Minor haplotype share")
    panel(axb, accs, mean, mean[BASE], 7, "Strains recovered (of 7)", "Seven strains", dots=rec)
    axb.set_xticklabels([f"{int(s)}%" for s in accs])
    axb.set_xlabel("Nominal sequencing accuracy")
    for ax, letter in ((axa, "A"), (axb, "B")):
        ax.text(-0.16, 1.08, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", color=INK)
    handles = [Patch(facecolor=c, edgecolor="white", label=lab) for _, lab, c in ARMS]
    handles += [Line2D([], [], color=INK, ls="--", lw=1.1, label="Before deduplication"),
                Line2D([], [], ls="none", marker="o", ms=3, color=INK, label="One library (B)")]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=7.5,
               bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=200)
    print("wrote", a.out + ".png")


if __name__ == "__main__":
    main()
