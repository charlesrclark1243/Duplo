#!/usr/bin/env python3
"""Main benchmark figure: on-target F1 of Duplo against the coordinate-based tools with a complete
reference and with the source sequences removed, plus TELSVirus and the best remaining reference-free
tool (pbmarkdup). Rows = read level and pair level; columns = held-out libraries; bars grouped by
sequencing accuracy.

Usage: plot_main_benchmark.py [--data results/heldout/main_benchmark_ontarget_f1.tsv] [--out prefix]
The data table is built by build_main_benchmark_table.py.
Writes <prefix>.pdf and <prefix>.png.
"""
import argparse, csv, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
ACCS = ["acc090", "acc095", "acc099"]
ACCLAB = ["90%", "95%", "99%"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
# Drawn at print width (7 in) so text prints at about 7.5-8 pt (2026-10-13).
# method -> (label, facecolor, hatch, edgecolor), in bar order
METHODS = [
    ("Duplo",         "Duplo (no reference)",                      BLUE,      None,  "white"),
    ("Coord_full",    "Coordinate-based, complete reference",      ORANGE,    None,  "white"),
    ("Coord_removed", "Coordinate-based, source sequences removed",  "#fbe1d6", "////", ORANGE),
    ("TELSVirus",     "TELSVirus",                                 AQUA,      None,  "white"),
    ("pbmarkdup",     "pbmarkdup",                                 YELLOW,    None,  "white"),
]
ROWS = [("read", "Read level: was the right number of reads removed?"),
        ("pair", "Pair level: were the right reads grouped together?")]


def load(path):
    d = {}
    with open(path) as f:
        rows = csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t")
        for r in rows:
            d[(int(r["library"]), r["method"], r["level"])] = [float(r[a]) for a in ACCS]
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(HERE, "..", "..", "results", "heldout",
                                                   "main_benchmark_ontarget_f1.tsv"))
    ap.add_argument("--out", default="main_benchmark")
    args = ap.parse_args()
    d = load(args.data)
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2, "hatch.linewidth": 0.8})
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.4), sharey="row")
    n, w = len(METHODS), 0.16
    for ri, (level, rowtitle) in enumerate(ROWS):
        for ci, lib in enumerate((1, 2, 3)):
            ax = axes[ri][ci]
            for mi, (key, lab, fc, hatch, ec) in enumerate(METHODS):
                vals = d[(lib, key, level)]
                xs = [g + (mi - (n - 1) / 2) * w for g in range(len(ACCS))]
                ax.bar(xs, vals, width=w, color=fc, hatch=hatch, edgecolor=ec, linewidth=0.8,
                       zorder=3)
            if level == "read":
                u = d[(lib, "Coord_removed", "unaligned")]
                ax.text(0.5, 0.985, f"Sources removed:\n{min(u):.0f}–{max(u):.0f}% unaligned", transform=ax.transAxes, ha="center", va="top",
                        fontsize=7, color=INK2,
                        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=GRID, lw=0.8))
            ax.set_xticks(range(len(ACCS)), ACCLAB)
            ax.set_ylim(0, 1.32 if level == "read" else 1.05)
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
            ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
            ax.spines[["top", "right"]].set_visible(False)
            if ri == 0:
                ax.set_title(f"Library {lib}", fontsize=9, color=INK, fontweight="bold")
            if ri == 1:
                ax.set_xlabel("Sequencing accuracy")
            if ci == 0:
                ax.set_ylabel("$F_1$-score (viral reads)")
        dy = 20 if ri == 0 else 9
        letter = axes[ri][0].annotate("AB"[ri], xy=(0, 1.0), xycoords="axes fraction",
                                      xytext=(-34, dy), textcoords="offset points",
                                      fontsize=10, fontweight="bold", color=INK, ha="left", va="bottom")
        ann = axes[ri][0].annotate(rowtitle, xy=(0, 1.0), xycoords="axes fraction",
                             xytext=(-21, dy), textcoords="offset points",
                             fontsize=8.5, color=INK, ha="left", va="bottom")
        letter.set_in_layout(False)
        ann.set_in_layout(False)   # a long row title must not widen the column spacing
    handles = [Patch(facecolor=fc, hatch=h, edgecolor=(ec if h else fc), label=lab)
               for _, lab, fc, h, ec in METHODS]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8,
               bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.13, 1, 0.95), h_pad=3.8)
    for ext in ("pdf", "png"):
        fig.savefig(f"{args.out}.{ext}", dpi=300)
        print("wrote", f"{args.out}.{ext}")


if __name__ == "__main__":
    main()
