#!/usr/bin/env python3
"""Haplotypes and variable sites after each tool against the reads before deduplication (main-text
figure of the haplotype section).

RVHaplo on the fixed reference MN073106.1, on each tool's full output and on the reads before
deduplication (fixedref_stability.py; Methods, haplotype reconstruction). Two rows, one column per
serum replicate, one group per dilution point:
  (A) haplotypes RVHaplo reconstructed;
  (B) variable (SNV) sites it reported.
Each tool is a bar, in the colors of main-text Figure 2; the value before deduplication is a dashed
line across the group. A cross on the baseline of (A) marks a run that returned no haplotype; a point
whose run has not finished (queued, running, or stopped at the time limit) is left empty. Points with a
depth of 25x or less before deduplication, excluded from the text's comparisons, are shaded as in the
serum figure. Exact values: Supplementary Table S31.

  plot_haplotypes_vs_predup.py --stability results/haplotypes_fixedref/stability_full.tsv \
      --metrics results/experiments/titrations/metrics_long.tsv --out <Overleaf clone>/figures/haplotypes_vs_predup
"""
import argparse
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

INK, INK2, GRID, SHADE = "#0b0b0b", "#52514e", "#e4e3df", "#f4f3ef"
BLUE, ORANGE = "#2a78d6", "#eb6834"                             # as in main-text Figure 2
REPS = [("apr03", "Replicate 1"), ("apr07", "Replicate 2"), ("apr15", "Replicate 3")]
BCS = [f"bc0{i}" for i in range(1, 10)]
# (arm, label, color, hollow); SAMtools is drawn hollow because it nearly coincides with Picard.
# TELSVirus and pbmarkdup are left out: they barely deduplicated, so their outputs are nearly the reads
# before deduplication (user, 2026-10-26).
ARMS = [("duplo", "Duplo", BLUE, False),
        ("picard", "Picard MarkDuplicates", ORANGE, False),
        ("samtools", "SAMtools markdup", ORANGE, True)]
BASE = "pre_dedup"
W = 0.25                                                        # bar width; 3 tools per group
ROWS = [("haplotypes", "Haplotypes"), ("snv_sites", "Variable sites")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stability", required=True)
    ap.add_argument("--metrics", help="serum metrics_long.tsv, for shading low-depth points")
    ap.add_argument("--min-depth", type=float, default=25.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    rows = {}
    for r in csv.DictReader(open(a.stability), delimiter="\t"):
        if r["status"] == "ok" or r["status"].startswith(("failed", "no_result")):  # finished runs
            rows[(r["arm"], r["replicate"], r["dilution"])] = r
    depth = {}
    if a.metrics:
        for r in csv.DictReader(open(a.metrics), delimiter="\t"):
            if r["Tool"] == "pre_dedup":
                depth[(r["Sample"], r["Titration"])] = float(r["MeanDepth"])

    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.4), sharex=True, sharey="row")
    for c, (s, title) in enumerate(REPS):
        for row, (col, ylab) in enumerate(ROWS):
            ax = axes[row][c]
            ax.grid(axis="y", color=GRID, lw=0.7); ax.set_axisbelow(True)
            for b in BCS:
                x = int(b[-1])
                if (s, b) in depth and depth[(s, b)] <= a.min_depth:
                    ax.axvspan(x - 0.5, x + 0.5, color=SHADE, zorder=0, lw=0)
                if depth and (s, b) not in depth:
                    ax.text(x, 0.5, "n/a", transform=ax.get_xaxis_transform(),
                            ha="center", va="center", fontsize=6, color=INK2)
                r = rows.get((BASE, s, b))
                if r is not None:
                    ax.hlines(float(r[col]), x - 0.45, x + 0.45, colors=INK, linestyles="--",
                              lw=1.1, zorder=4)
            for t, (arm, _, color, hollow) in enumerate(ARMS):
                for b in BCS:
                    r = rows.get((arm, s, b))
                    if r is None:
                        continue
                    x = int(b[-1]) + (t - (len(ARMS) - 1) / 2) * W
                    v = float(r[col])
                    if row == 0 and r["status"] != "ok":                    # no haplotype reconstructed
                        ax.plot(x, 0, marker="x", ms=3.5, mew=1.0, color=color, clip_on=False, zorder=3)
                        continue
                    ax.bar(x, v, width=W, color="white" if hollow else color, edgecolor=color if hollow else "white",
                           linewidth=0.8 if hollow else 0.4, zorder=2)
        axes[0][c].set_title(title, fontsize=9, color=INK, fontweight="bold")
        axes[1][c].set_xticks(range(1, 10))
        axes[1][c].set_xticklabels(BCS, rotation=45, fontsize=6.5)
        axes[1][c].set_xlim(0.4, 9.6)
        axes[1][c].set_xlabel("Dilution")
    for row, (_, ylab) in enumerate(ROWS):
        axes[row][0].set_ylabel(ylab)
        axes[row][0].set_ylim(bottom=0)
        axes[row][0].text(-0.30, 1.06, "AB"[row], transform=axes[row][0].transAxes,
                          fontsize=10, fontweight="bold", color=INK)
    handles = [Patch(facecolor="white" if hollow else color, edgecolor=color, label=lab)
               for _, lab, color, hollow in ARMS]
    handles += [Line2D([], [], color=INK, ls="--", lw=1.1, label="Before deduplication"),
                Line2D([], [], ls="none", marker="x", ms=4, mew=1.0, color=INK2, label="No haplotype reconstructed")]
    if depth:
        handles.append(Patch(color=SHADE, label=f"Depth {a.min_depth:g}× or less before deduplication"))
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=7.5,
               bbox_to_anchor=(0.5, -0.005))
    fig.tight_layout(rect=(0.02, 0.15, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=200)
    print("wrote", a.out + ".png")


if __name__ == "__main__":
    main()
