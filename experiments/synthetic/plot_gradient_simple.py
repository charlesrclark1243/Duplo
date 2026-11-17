#!/usr/bin/env python3
"""Simplified manuscript gradient figure: pair-level F1 only, one panel per sequencing accuracy,
four lines: Duplo, the coordinate-based tools (Picard/SAMtools/FastDup share one pair-level
partition, drawn once from the viral+host rows), TELSVirus, and the best remaining reference-free
tool (pbmarkdup; the exact-match tools stay at or below 0.06). Line = mean over seeds at each band
floor; band = +/- 1 sd over seeds. The full precision/recall/F1 grids at both levels are drawn by
plot_gradient_grids.py --paper and go to the supplement.

Usage: plot_gradient_simple.py --scores gradient_scores_moderate.tsv --out prefix
"""
import argparse
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from plot_gradient_grids import load, curve, ACCS, ACCLAB

# Drawn at print width (7 in) so text prints at about 7.5-8 pt (2026-10-13).
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
# score-file tool -> (colour, marker, linestyle, label); same colours as the main benchmark figure
TOOLS = {
    "Duplo":               ("#2a78d6", "o", "-",  "Duplo"),
    "Picard (viral+host)": ("#eb6834", "s", "--", "Coordinate-based (complete reference)"),
    # drawn only when the scores include it (gradient_scores_moderate_with_srcremoved.tsv)
    "Picard (sources removed)": ("#f4a582", "s", "-.", "Coordinate-based (source genomes removed)"),
    "TLS":                ("#1baf7a", "^", "-.", "TELSVirus"),
    "pbmarkdup":           ("#eda100", "D", ":",  "pbmarkdup"),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", nargs="+", required=True)
    ap.add_argument("--out", default="gradient_pair_f1")
    args = ap.parse_args()
    data, sm = load(args.scores)
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.75), sharey=True)
    for ax, acc in zip(axes, ACCS):
        xof = {fy: np.mean(v) for fy, v in sm[acc].items()}
        for tool, (col, mk, ls, lab) in TOOLS.items():
            xs, ys, sd = curve(data["moderate"]["pair"][acc][tool]["f1"], xof)
            if not len(xs):
                continue
            ax.fill_between(xs, ys - sd, ys + sd, color=col, alpha=0.15, lw=0)
            ax.plot(xs, ys, color=col, marker=mk, ms=3.5, lw=1.6, ls=ls, label=lab,
                    markeredgecolor="white", markeredgewidth=0.6)
        ax.set_title(f"{ACCLAB[acc]} sequencing accuracy", fontsize=8.5, color=INK)
        ax.set_xlabel("Mean pairwise source-read identity")
        ax.set_ylim(-0.02, 1.02)
        ax.grid(color=GRID, lw=0.8)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Pairwise $F_1$-score")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, frameon=False, fontsize=7.5,
               bbox_to_anchor=(0.5, 0))
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(f"{args.out}.{ext}", dpi=300)
        print("wrote", f"{args.out}.{ext}")


if __name__ == "__main__":
    main()
