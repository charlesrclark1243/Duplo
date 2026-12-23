#!/usr/bin/env python3
"""Serum dilution series at a glance: the main-text figure that replaces the old Table 2.

Grouped bars, one group per dilution point and one column per replicate series, in the colors of
main-text Figure 3:
  (a) share of the reads aligned to MN073106.1 that each tool removed (Supplementary Table S6);
  (b) mean depth of MN073106.1 before deduplication and after each tool, capped as in the TELSVirus
      pipeline (linear scale, so the gap between tools reads at its true size; user, 2026-10-28);
  (c) genome fraction of MN073106.1 before deduplication and after each tool.
Picard MarkDuplicates, SAMtools markdup and FastDup are drawn side by side (2026-12-01; before, Picard stood for all three).
pbmarkdup is drawn too (2026-12-12; every experiment shows the same methods), although it deduplicated almost nothing
(13 reads at one point), so its bars match the input's. Points with a depth of 25x or less before
deduplication, excluded from the text's comparisons, are shaded. Exact values: Supplementary
Tables S6 and S4 (the latter without the depth cap).

  plot_serum_summary.py --metrics results/experiments/titrations/metrics_long.tsv \
      --reads results/read_metrics_split/read_metrics.tsv results/read_metrics_fastdup/read_metrics.tsv --out <Overleaf clone>/figures/serum_summary
"""
import argparse
import csv
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

INK, INK2, GRID, SHADE, BEFORE = "#0b0b0b", "#52514e", "#e4e3df", "#f4f3ef", "#b9b7b0"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"          # as in main-text Figure 2
GOLD = "#eda100"                                               # pbmarkdup, as in the oral fluid and runtime figures
REPS = [("apr03", "dilutions-1-1 to dilutions-1-9"), ("apr07", "dilutions-2-1 to dilutions-2-9"),
        ("apr15", "dilutions-3-1 to dilutions-3-9")]   # dataset names dilutions-R-D (2026-12-05)
BCS = [f"bc0{i}" for i in range(1, 10)]
# (metrics_long key, read_metrics key, label, color)
# The three reference-based methods share Figure 2's red and are told apart by fill pattern, as Figure 2
# tells them apart by marker shape (co-author review, 2026-12-14): solid, and hatching in opposite directions.
RED = "#e34948"
TOOLS = [("duplo", "duplo", "Duplo", BLUE, None),
         ("picard", "picard", "MarkDuplicates", RED, None),
         ("samtools", "samtools", "markdup", RED, "//////"),
         ("fastdup", "fastdup", "FastDup", RED, "\\\\\\"),
         ("blat", "telsvirus", "TELSVirus", AQUA, None),
         ("pbmarkdup", "pbmarkdup", "pbmarkdup", GOLD, None)]
# Drawn at print width (7 in) so text prints at about 7-8 pt (2026-10-13).
W = 0.15                                                        # bar width; 6 methods per group


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metrics", required=True)
    ap.add_argument("--reads", required=True, nargs="+", help="read_metrics.tsv file(s); later files add arms")
    ap.add_argument("--min-depth", type=float, default=25.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    gf, depth = {}, {}
    for r in csv.DictReader(open(a.metrics), delimiter="\t"):
        k = (r["Tool"], r["Sample"], r["Titration"])
        gf[k], depth[k] = float(r["PinnedGenomeFrac"]), float(r["MeanDepth"])
    aligned = defaultdict(dict)
    for path in a.reads:
        for r in csv.DictReader(open(path), delimiter="\t"):
            aligned[(r["titration"], r["barcode"])][r["arm"]] = int(r["reads_aligned"])

    plt.rcParams.update({"hatch.linewidth": 0.6, "font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, axes = plt.subplots(3, 3, figsize=(7.0, 5.3), sharex="col", sharey="row")
    for c, (s, title) in enumerate(REPS):
        have = [b for b in BCS if ("pre_dedup", s, b) in depth]
        xs = [int(b[-1]) for b in have]
        low = [x for x, b in zip(xs, have) if depth[("pre_dedup", s, b)] <= a.min_depth]
        for row in range(3):
            ax = axes[row][c]
            for xi in low:
                ax.axvspan(xi - 0.5, xi + 0.5, color=SHADE, zorder=0, lw=0)
            ax.grid(axis="y", color=GRID, lw=0.7); ax.set_axisbelow(True)
            for b in BCS:
                if b not in have:
                    ax.text(int(b[-1]), 0.5, "n/a", transform=ax.get_xaxis_transform(),
                            ha="center", va="center", fontsize=6, color=INK2)
        # B: the input's depth as a wide grey bar behind the tools' bars
        axes[1][c].bar(xs, [depth[("pre_dedup", s, b)] for b in have], width=len(TOOLS) * W + 0.06,
                       color=BEFORE, zorder=1)
        axes[2][c].bar(xs, [gf[("pre_dedup", s, b)] for b in have], width=len(TOOLS) * W + 0.06,
                       color=BEFORE, zorder=1)
        for t, (mk, rk, lab, col, hatch) in enumerate(TOOLS):
            x = [xi + (t - (len(TOOLS) - 1) / 2) * W for xi in xs]
            rem = []
            for b in have:
                d = aligned.get((s, b), {}); pre = d.get("pre_dedup", 0); n = d.get(rk)
                rem.append(100 * (1 - n / pre) if pre and n is not None else 0.0)
            kw = dict(width=W, color=col, edgecolor="white", linewidth=0.4, zorder=2, hatch=hatch)
            axes[0][c].bar(x, rem, **kw)
            axes[1][c].bar(x, [depth[(mk, s, b)] for b in have], **kw)
            axes[2][c].bar(x, [gf[(mk, s, b)] for b in have], **kw)
        axes[0][c].set_title(title, fontsize=8.5, color=INK, fontweight="bold")
        axes[2][c].set_xticks(range(1, 10))
        axes[2][c].set_xticklabels([f"dilutions-{c + 1}-{i}" for i in range(1, 10)], rotation=90, fontsize=5.5)
        axes[2][c].set_xlim(0.4, 9.6)
        axes[2][c].set_xlabel("Dataset")
    axes[0][0].set_ylabel("Reads deduplicated (%)")
    axes[1][0].set_ylabel("Mean depth (×)")
    axes[1][0].set_ylim(bottom=0)
    axes[2][0].set_ylabel("Genome coverage (%)")   # Results term (rule R16, 2026-12-13)
    axes[2][0].set_ylim(0, 105)
    for row, letter in enumerate("abc"):          # lowercase, as Genome Biology (2026-12-02)
        axes[row][0].text(-0.36, 1.06, letter, transform=axes[row][0].transAxes,
                          fontsize=10, fontweight="bold", color=INK)
    handles = [Patch(facecolor=col, edgecolor="white", hatch=h, label=lab) for _, _, lab, col, h in TOOLS]
    handles += [Patch(color=BEFORE, label="Before deduplication"),
                Patch(color=SHADE, label=f"Depth {a.min_depth:g}× or less before deduplication")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=7.5,
               bbox_to_anchor=(0.5, -0.005))
    fig.tight_layout(rect=(0.02, 0.11, 1, 1))
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=300)
    print("wrote", a.out + ".png")


if __name__ == "__main__":
    main()
