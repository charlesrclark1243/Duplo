#!/usr/bin/env python3
"""Simplified gradient figure (an earlier version of Supplementary Figure S2, which
plot_compound_gradient_consensus.py --panel A now draws with this script's styling): pair-level F1 only, one panel per sequencing accuracy,
four lines: Duplo, the coordinate-based tools (Picard/SAMtools/FastDup share one pair-level
partition, drawn once from the viral+host rows), TELSVirus, and the best remaining reference-free
tool (pbmarkdup; the exact-match tools stay at or below 0.06). Line = mean over seeds at each band
floor; band = +/- 1 sd over seeds. The full precision/recall/F1 grids at both levels are drawn by
plot_gradient_grids.py --paper (not in the paper).

Usage: plot_gradient_simple.py --scores gradient_scores_moderate.tsv --out prefix
"""
import argparse
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from plot_gradient_grids import load, curve, ACCS, ACCLAB

# Drawn at print width (7 in) so text prints at about 7.5-8 pt.
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
# score-file tool -> (color, marker, linestyle, label); same colors as the main benchmark figure
# Each coordinate-based tool drawn separately, same shades as Figure 2; their pairwise
# curves coincide because all three group by the same 5' position and strand. Sources-removed curves are
# drawn only when the scores include them (gradient_scores_moderate_with_srcremoved.tsv).
# One color per tool for band, line and markers. Coordinate-based tools: neighboring hues (red, pink,
# violet) so that where their identical curves overlap they blend to a clean berry tone, all clear of Duplo's
# blue, TELSVirus's aqua and pbmarkdup's yellow. Solid = complete reference, dashed = source genomes removed.
PICARD, SAMTOOLS, FASTDUP = "#e34948", "#e87ba4", "#6250d6"
DASHED = (0, (5, 2.5))
TOOLS = {   # tool -> (color, marker, linestyle, label)
    "Duplo":                      ("#2a78d6", "o", "-",    "Duplo"),
    "TLS":                        ("#1baf7a", "^", "-",    "TELSVirus"),
    "pbmarkdup":                  ("#eda100", "D", "-",    "pbmarkdup"),
    "Picard (viral+host)":        (PICARD,    "s", "-",    "Picard MarkDuplicates, complete reference"),
    "samtools (viral+host)":      (SAMTOOLS,  "v", "-",    "SAMtools markdup, complete reference"),
    "FastDup (viral+host)":       (FASTDUP,   "h", "-",    "FastDup, complete reference"),
    "Picard (sources removed)":   (PICARD,    "s", DASHED, "Picard MarkDuplicates, source genomes removed"),
    "samtools (sources removed)": (SAMTOOLS,  "v", DASHED, "SAMtools markdup, source genomes removed"),
    "FastDup (sources removed)":  (FASTDUP,   "h", DASHED, "FastDup, source genomes removed"),
}
COORD = ("Picard", "samtools", "FastDup")
LINE_ALPHA = {False: 1.0, True: 0.55}   # coordinate-based tools translucent so their overlaps blend
BAND_ALPHA = {False: 0.20, True: 0.12}
LW, MS = 1.5, 3.6


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", nargs="+", required=True)
    ap.add_argument("--out", default="gradient_pair_f1")
    ap.add_argument("--facet", action="store_true", help="small multiples: one row per reference condition")
    args = ap.parse_args()
    if args.facet:
        return main_facet(args)
    data, sm = load(args.scores)
    plt.rcParams.update({"lines.scale_dashes": False, "font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 3.4), sharey=True)
    handles = {}
    for ax, acc in zip(axes, ACCS):
        xof = {fy: np.mean(v) for fy, v in sm[acc].items()}
        for tool, (col, mk, ls, lab) in TOOLS.items():
            xs, ys, sd = curve(data["moderate"]["pair"][acc][tool]["f1"], xof)
            if not len(xs):
                continue
            c = tool.startswith(COORD)
            ax.fill_between(xs, ys - sd, ys + sd, color=col, alpha=BAND_ALPHA[c], lw=0)
            (ln,) = ax.plot(xs, ys, color=col, alpha=LINE_ALPHA[c], lw=LW, ls=ls, marker=mk, ms=MS,
                            markeredgewidth=0, label=lab)
            handles.setdefault(lab, ln)
        ax.set_title(f"{ACCLAB[acc]} sequencing accuracy", fontsize=8.5, color=INK)
        ax.set_xlabel("Mean pairwise source-read identity")
        ax.set_ylim(-0.02, 1.02)
        ax.grid(color=GRID, lw=0.8)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Pairwise grouping $F_1$-score")
    order = [lab for _, _, _, lab in TOOLS.values() if lab in handles]
    fig.legend([handles[l] for l in order], order, loc="lower center", ncol=3, frameon=False, fontsize=7,
               bbox_to_anchor=(0.5, 0))
    fig.tight_layout(rect=(0, 0.21, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(f"{args.out}.{ext}", dpi=300)
        print("wrote", f"{args.out}.{ext}")


# --facet: small multiples, one row per reference condition, so each panel
# carries four hues (validated, all pairs: blue / red / aqua / yellow). The three coordinate-based tools, whose
# pairwise curves are identical, share the red hue and are told apart by marker shape (composite encoding),
# markers staggered along the shared line. Marks: 2 px lines, >= 8 px markers with a 2 px surface ring,
# ~10% bands.
FACET_REF = {"Duplo": ("#2a78d6", "o"), "TLS": ("#1baf7a", "v"), "pbmarkdup": ("#eda100", "D")}
FACET_COORD = [("Picard", "s", "Picard MarkDuplicates"), ("samtools", "^", "SAMtools markdup"),
               ("FastDup", "p", "FastDup")]
COORD_RED = "#e34948"
ROWS = [(" (viral+host)", "Complete viral database"), (" (sources removed)", "Reduced viral database")]


MS_SCALE = {"^": 1.3, "v": 1.3, "p": 1.2, "D": 0.85}


def main_facet(args):
    data, sm = load(args.scores)
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    lw, ms, ring = 1.5, 5.5, 1.0     # points: ~2 px line, ~8 px marker, ~1.5 px surface ring at print size
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.9), sharex=True, sharey=True)
    handles = {}
    for ri, (sfx, rowlab) in enumerate(ROWS):
        for ci, acc in enumerate(ACCS):
            ax = axes[ri][ci]
            xof = {fy: np.mean(v) for fy, v in sm[acc].items()}
            for tool, (col, mk) in FACET_REF.items():
                xs, ys, sd = curve(data["moderate"]["pair"][acc][tool]["f1"], xof)
                if not len(xs):
                    continue
                ax.fill_between(xs, ys - sd, ys + sd, color=col, alpha=0.12, lw=0)
                (h,) = ax.plot(xs, ys, color=col, lw=lw, marker=mk, ms=ms * MS_SCALE.get(mk, 1), markeredgecolor="white",
                               markeredgewidth=ring, zorder=3)
                handles.setdefault(tool, h)
            band_done = False
            for k, (pre, mk, lab) in enumerate(FACET_COORD):
                xs, ys, sd = curve(data["moderate"]["pair"][acc][pre + sfx]["f1"], xof)
                if not len(xs):
                    continue
                if not band_done:   # identical bands: draw once
                    ax.fill_between(xs, ys - sd, ys + sd, color=COORD_RED, alpha=0.12, lw=0)
                    band_done = True
                ax.plot(xs, ys, color=COORD_RED, lw=lw, zorder=2)
                (h,) = ax.plot(xs, ys, ls="none", color=COORD_RED, marker=mk, ms=ms * MS_SCALE.get(mk, 1), markeredgecolor="white",
                               markeredgewidth=ring, markevery=(k, 3), zorder=4)
                handles.setdefault(lab, h)
            if ri == 0:
                ax.set_title(f"{ACCLAB[acc]} sequencing accuracy", fontsize=8.5, color=INK)
            if ri == 1:
                ax.set_xlabel("Mean pairwise source-read identity")
            if ci == 0:
                ax.set_ylabel(f"{rowlab}\nPairwise grouping $F_1$-score")
            ax.set_ylim(-0.02, 1.02)
            ax.grid(color=GRID, lw=0.6)
            ax.spines[["top", "right"]].set_visible(False)
    order = [("Duplo", "Duplo"), ("TLS", "TELSVirus"), ("pbmarkdup", "pbmarkdup"),
             ("Picard MarkDuplicates", "Picard MarkDuplicates"), ("SAMtools markdup", "SAMtools markdup"),
             ("FastDup", "FastDup")]
    from matplotlib.lines import Line2D
    hl = []
    for key, lab in order:
        h = handles[key]
        hl.append(Line2D([], [], color=h.get_color(), lw=lw, marker=h.get_marker(), ms=h.get_markersize(),
                         markeredgecolor="white", markeredgewidth=ring, label=lab))
    fig.legend(handles=hl, loc="lower center", ncol=6, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 0),
               handlelength=2.2, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0.06, 1, 1), h_pad=1.2)
    for ext in ("pdf", "png"):
        fig.savefig(f"{args.out}.{ext}", dpi=300)
        print("wrote", f"{args.out}.{ext}")


if __name__ == "__main__":
    main()
