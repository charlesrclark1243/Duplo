#!/usr/bin/env python3
"""Main benchmark figure: on-target F1 of Duplo against the coordinate-based tools with a complete
reference and with the source sequences removed, plus TELSVirus and the best remaining reference-free
tool (pbmarkdup). Rows = read level and pair level; columns = held-out libraries; bars grouped by
sequencing accuracy.

Usage: plot_main_benchmark.py [--data results/heldout/main_benchmark_ontarget_f1_dupclass.tsv] [--out prefix]
Main-text Figure 2 (2026-12-02, duplicate classification): plot_main_benchmark.py --dot --out <clone>/figures/main_benchmark
                              [--both-ends results/both_ends_coord/both_ends.tsv]
The data table is built by build_main_benchmark_table.py.
--both-ends adds Picard MarkDuplicates grouping by both alignment ends (flow mode, exact ends; the
both_exact grouping of both_ends_coord.py, whose marks equal Picard's flow-mode flags, Supplementary Table
S25) with the complete reference and with the source sequences removed. Not the paper figure (user,
2026-10-28: to show a coworker the exact-ends variant on the main benchmark).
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
# Each coordinate-based tool is drawn separately (2026-11-17); solid = complete reference, hatched =
# source genomes removed. Coord_full / Coord_removed are Picard MarkDuplicates.
ORANGE2, ORANGE3 = "#6250d6", "#008300"   # SAMtools = categorical slot 7 (violet), FastDup = slot 6 (green)
METHODS = [   # colours as in Supplementary Figure S2 (plot_gradient_simple.py)
    ("Duplo",            "Duplo (no reference)",                          BLUE,      None,   "white"),
    ("Coord_full",       "Picard MarkDuplicates, complete reference",     "#e34948", None,   "white"),
    ("SAMtools_full",    "SAMtools markdup, complete reference",          "#e87ba4", None,   "white"),
    ("FastDup_full",     "FastDup, complete reference",                   "#6250d6", None,   "white"),
    ("Coord_removed",    "Picard MarkDuplicates, source genomes removed", "#f9dbda", "////", "#e34948"),
    ("SAMtools_removed", "SAMtools markdup, source genomes removed",      "#fae5ed", "////", "#e87ba4"),
    ("FastDup_removed",  "FastDup, source genomes removed",               "#e0dcf7", "////", "#6250d6"),
    ("TELSVirus",        "TELSVirus",                                     AQUA,      None,   "white"),
    ("pbmarkdup",        "pbmarkdup",                                     YELLOW,    None,   "white"),
]
BOTH_ENDS = [
    ("Both_full",    "Picard, both ends, complete reference",          "#7b4fc9", None,   "white"),
    ("Both_removed", "Picard, both ends, source genomes removed",    "#e6dcf5", "\\\\\\\\", "#7b4fc9"),
]
ROWS = [("read", "Duplicate classification $F_1$-score"),
        ("pair", "Pairwise classification $F_1$-score")]   # terms of the main-text Results overview (2026-12-02)


def load(path):
    d = {}
    with open(path) as f:
        rows = csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t")
        for r in rows:
            d[(int(r["library"]), r["method"], r["level"])] = [float(r[a]) for a in ACCS]
    return d


def load_both_ends(path, d):
    """both_ends.tsv rows (library s2026/7/8, accuracy, reference, grouping) -> the figure's keys."""
    lib = {"s2026": 1, "s2027": 2, "s2028": 3}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["grouping"] != "both_exact":
                continue
            key = "Both_full" if r["reference"] == "complete" else "Both_removed"
            for level in ("read", "pair"):
                d.setdefault((lib[r["library"]], key, level), [None] * 3)[ACCS.index(r["accuracy"])] = \
                    float(r[f"{level}_F1"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(HERE, "..", "..", "results", "heldout",
                                                   "main_benchmark_ontarget_f1_dupclass.tsv"))  # crop-0 Duplo/TELSVirus rows: the values of Figure 2 and Supplementary Tables S1-S3
    ap.add_argument("--out", default="main_benchmark")
    ap.add_argument("--both-ends", help="both_ends.tsv: add Picard grouping by both ends")
    ap.add_argument("--dot", action="store_true", help="dot/dumbbell layout matching Supplementary Figure S2")
    ap.add_argument("--bar", action="store_true", help="bar layout matching Supplementary Figure S2")
    args = ap.parse_args()
    if args.dot:
        return main_dot(args)
    if args.bar:
        return main_bar(args)
    d = load(args.data)
    methods = list(METHODS)
    if args.both_ends:
        load_both_ends(args.both_ends, d)
        methods[3:3] = BOTH_ENDS
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2, "hatch.linewidth": 0.8})
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.6), sharey="row")
    n = len(methods)
    w = 0.8 / n
    for ri, (level, rowtitle) in enumerate(ROWS):
        for ci, lib in enumerate((1, 2, 3)):
            ax = axes[ri][ci]
            for mi, (key, lab, fc, hatch, ec) in enumerate(methods):
                vals = d[(lib, key, level)]
                xs = [g + (mi - (n - 1) / 2) * w for g in range(len(ACCS))]
                ax.bar(xs, vals, width=w, color=fc, hatch=hatch, edgecolor=ec, linewidth=0.8,
                       zorder=3)
            if level == "read":
                u = d[(lib, "Coord_removed", "unaligned")]
                ax.text(0.5, 0.985, f"Source genomes removed:\n{min(u):.0f}–{max(u):.0f}% unaligned", transform=ax.transAxes, ha="center", va="top",
                        fontsize=7, color=INK2,
                        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=GRID, lw=0.8))
            ax.set_xticks(range(len(ACCS)), ACCLAB)
            ax.set_ylim(0, 1.32 if level == "read" else 1.05)
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
            ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
            ax.spines[["top", "right"]].set_visible(False)
            if ri == 0:
                ax.set_title(f"enrich-viral-{lib}", fontsize=9, color=INK, fontweight="bold")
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
    if any(k.endswith("_full") or k == "Coord_full" for k, *_ in methods) and not args.both_ends:
        # one entry per tool, plus the solid/hatched convention for the two references
        tools = [("Duplo (no reference)", BLUE), ("Picard MarkDuplicates", "#e34948"), ("SAMtools markdup", "#e87ba4"),
                 ("FastDup", "#6250d6"), ("TELSVirus", AQUA), ("pbmarkdup", YELLOW)]
        handles = [Patch(facecolor=c, edgecolor=c, label=l) for l, c in tools]
        handles += [Patch(facecolor="#bdbcb8", edgecolor="#bdbcb8", label="Complete reference"),
                    Patch(facecolor="#efeeec", hatch="////", edgecolor="#8a8984", label="Source genomes removed")]
        ncol = 4
    else:
        handles = [Patch(facecolor=fc, hatch=h, edgecolor=(ec if h else fc), label=lab)
                   for _, lab, fc, h, ec in methods]
        ncol = 2
    fig.legend(handles=handles, loc="lower center", ncol=ncol, frameon=False, fontsize=7.5,
               bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.12 if n <= 5 else 0.11, 1, 0.95), h_pad=3.8)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(f"{args.out}.{ext}", dpi=300)
        print("wrote", f"{args.out}.{ext}")


# --dot (2026-11-17, dataviz-skill version, matching Supplementary Figure S2): a dot plot instead of 9-bar groups.
# Same four validated hues (blue / red / aqua / yellow, all-pairs) and marker shapes as Supplementary Figure S2. Each
# coordinate-based tool is a dumbbell: filled marker = complete reference, open marker = source genomes
# removed, joined by a thin line, so the drop when the source genomes are removed is the visible change.
DOT_TOOLS = [  # key complete, key removed (or None), label, colour, marker
    ("Duplo", None, "Duplo", "#2a78d6", "o"),
    ("Coord_full", "Coord_removed", "MarkDuplicates", "#e34948", "s"),
    ("SAMtools_full", "SAMtools_removed", "markdup", "#e34948", "^"),
    ("FastDup_full", "FastDup_removed", "FastDup", "#e34948", "p"),
    ("TELSVirus", None, "TELSVirus", "#1baf7a", "v"),
    ("pbmarkdup", None, "pbmarkdup", "#eda100", "D"),
]


MS_SCALE = {"^": 1.3, "v": 1.3, "p": 1.2, "D": 0.85}


def main_dot(args):
    d = load(args.data)
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    ms, ring = 5.5, 1.0
    n = len(DOT_TOOLS); span = 0.72; step = span / (n - 1)
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 3.4), sharey=True)
    for ri, (level, rowtitle) in enumerate(ROWS):
        for ci, lib in enumerate((1, 2, 3)):
            ax = axes[ri][ci]
            for g in range(len(ACCS)):
                if g:
                    ax.axvline(g - 0.5, color=GRID, lw=0.6, zorder=0)
            for ti, (kf, kr, lab, col, mk) in enumerate(DOT_TOOLS):
                xs = [g - span / 2 + ti * step for g in range(len(ACCS))]
                full = d.get((lib, kf, level)); rem = d.get((lib, kr, level)) if kr else None
                for g, x in enumerate(xs):
                    if rem and full and full[g] is not None and rem[g] is not None:
                        ax.plot([x, x], [full[g], rem[g]], color=col, lw=1.0, alpha=0.7, zorder=2)
                if full:
                    ax.plot(xs, full, ls="none", marker=mk, ms=ms * MS_SCALE.get(mk, 1), color=col, markeredgecolor="white",
                            markeredgewidth=ring, zorder=4)
                if rem:
                    ax.plot(xs, rem, ls="none", marker=mk, ms=(ms - 0.5) * MS_SCALE.get(mk, 1), markerfacecolor="white",
                            markeredgecolor=col, markeredgewidth=1.2, zorder=4)
            ax.set_xticks(range(len(ACCS)), [f"enrich-viral-{lib}-{a}" for a in ("0.9", "0.95", "0.99")],
                          rotation=30, ha="right", fontsize=6.5)
            if ri < len(ROWS) - 1:
                ax.tick_params(labelbottom=False)
            ax.set_xlim(-0.5, len(ACCS) - 0.5)
            ax.set_ylim(-0.03, 1.03)
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
            ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
            ax.tick_params(axis="x", length=0)
            ax.spines[["top", "right"]].set_visible(False)
            if ri == 0:
                u = d[(lib, "Coord_removed", "unaligned")]
                ax.set_title(f"enrich-viral-{lib}", fontsize=9, color=INK, fontweight="bold", pad=20)
                ax.text(0.5, 1.02, f"{min(u):.0f}–{max(u):.0f}% of viral reads unaligned\nwith the reduced viral database",
                        transform=ax.transAxes, ha="center", va="bottom", fontsize=6.5, color=INK2, linespacing=1.1)
            if ri == 1:
                pass  # the tick labels name the datasets (no "accuracy", paper rule R13)
            if ci == 0:
                ax.set_ylabel({"read": "Duplicate\nclassification\n$F_1$-score", "pair": "Pairwise\nclassification\n$F_1$-score"}[level])
    from matplotlib.lines import Line2D
    hl = [Line2D([], [], ls="none", marker=mk, ms=ms * MS_SCALE.get(mk, 1), color=col, markeredgecolor="white", markeredgewidth=ring,
                 label=lab) for _, _, lab, col, mk in DOT_TOOLS]
    hl += [Line2D([], [], ls="none", marker="s", ms=ms, color="#8a8984", markeredgecolor="white",
                  markeredgewidth=ring, label="Complete viral database"),
           Line2D([], [], ls="none", marker="s", ms=ms - 0.5, markerfacecolor="white", markeredgecolor="#8a8984",
                  markeredgewidth=1.2, label="Reduced viral database")]
    nt = len(DOT_TOOLS)
    # Legend as a row below the panels (2026-11-24): the tool section in columns of two symbols, a gap, then
    # the reference section; the two sections are centred together under the panels.
    fig.set_size_inches(7.0, 3.85)
    fig.tight_layout(rect=(0, 0.15, 1, 1), h_pad=2.2)   # room between the rows' y-labels (bottom-row tick names only)
    kw = dict(frameon=False, fontsize=7, handletextpad=0.4, labelspacing=0.6, columnspacing=1.4,
              title_fontsize=7, alignment="left")
    top = 0.165
    leg_t = fig.legend(handles=hl[:nt], loc="upper left", ncol=-(-nt // 2), title="Method",
                       bbox_to_anchor=(0, top), **kw)
    leg_r = fig.legend(handles=hl[nt:], loc="upper left", ncol=1, title="Reference (reference-based methods)",
                       bbox_to_anchor=(0, top), **kw)
    fig.canvas.draw()
    inv = fig.transFigure.inverted()
    _ptp = lambda a: float(max(a) - min(a))
    w_t = _ptp(inv.transform(leg_t.get_window_extent())[:, 0])
    w_r = _ptp(inv.transform(leg_r.get_window_extent())[:, 0])
    gap = 1.13 / fig.get_figwidth()  # inches between the two sections
    x_left = 0.5 - (w_t + gap + w_r) / 2
    leg_t.set_bbox_to_anchor((x_left, top), transform=fig.transFigure)
    leg_r.set_bbox_to_anchor((x_left + w_t + gap, top), transform=fig.transFigure)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(f"{args.out}.{ext}", dpi=300)
        print("wrote", f"{args.out}.{ext}")


# --bar (2026-11-17, dataviz-skill version of the bar chart, matching Supplementary Figure S2): same four hues;
# each coordinate-based tool is a pair of adjacent bars, solid = complete reference, light tint of the same
# red = source genomes removed; a marker on each red bar (Supplementary Figure S2's shapes) tells the three tools apart.
# Marks: narrow bars, a surface gap between neighbours (no borders), rounded data end, square baseline.
BAR_SERIES = [  # key, colour, marker on top (None = no marker), legend label (None = not listed)
    ("Duplo", "#2a78d6", None, "Duplo"),
    ("Coord_full", "#e34948", "s", "Picard MarkDuplicates"), ("Coord_removed", "#f5b3b2", "s", None),
    ("SAMtools_full", "#e34948", "^", "SAMtools markdup"), ("SAMtools_removed", "#f5b3b2", "^", None),
    ("FastDup_full", "#e34948", "p", "FastDup"), ("FastDup_removed", "#f5b3b2", "p", None),
    ("TELSVirus", "#1baf7a", None, "TELSVirus"),
    ("pbmarkdup", "#eda100", None, "pbmarkdup"),
]


def rounded_bar(ax, x, w, h, color, r_frac):
    """Bar from 0 to h, rounded at the data end, square at the baseline (no outline)."""
    from matplotlib.patches import FancyBboxPatch, Rectangle
    if h <= 0:
        return
    r = min(r_frac, h / 2)
    ax.add_patch(FancyBboxPatch((x - w / 2, 0), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                mutation_aspect=1, fc=color, ec="none", lw=0, zorder=3))
    ax.add_patch(Rectangle((x - w / 2, 0), w, min(h, r), fc=color, ec="none", lw=0, zorder=3))


def main_bar(args):
    d = load(args.data)
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    n = len(BAR_SERIES); group = 0.84; step = group / n; w = step * 0.78   # leftover = surface gap
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.9), sharey=True)
    for ri, (level, rowtitle) in enumerate(ROWS):
        for ci, lib in enumerate((1, 2, 3)):
            ax = axes[ri][ci]
            for si, (key, col, mk, _) in enumerate(BAR_SERIES):
                vals = d.get((lib, key, level))
                if not vals:
                    continue
                for g, v in enumerate(vals):
                    if v is None:
                        continue
                    x = g - group / 2 + (si + 0.5) * step
                    rounded_bar(ax, x, w, v, col, 0.012)
                    if mk:
                        ax.plot([x], [v + 0.035], ls="none", marker=mk, ms=3.2 * MS_SCALE.get(mk, 1),
                                color="#e34948" if "removed" not in key else "#f08e8d", markeredgewidth=0, zorder=4)
            ax.set_xticks(range(len(ACCS)), ACCLAB)
            ax.set_xlim(-0.5, len(ACCS) - 0.5)
            ax.set_ylim(0, 1.08)
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
            ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
            ax.tick_params(axis="x", length=0)
            ax.spines[["top", "right"]].set_visible(False)
            if ri == 0:
                u = d[(lib, "Coord_removed", "unaligned")]
                ax.set_title(f"enrich-viral-{lib}", fontsize=9, color=INK, fontweight="bold", pad=20)
                ax.text(0.5, 1.02, f"{min(u):.0f}–{max(u):.0f}% of viral reads unaligned\nwithout the source genomes",
                        transform=ax.transAxes, ha="center", va="bottom", fontsize=6.5, color=INK2, linespacing=1.1)
            if ri == 1:
                ax.set_xlabel("Sequencing accuracy")
            if ci == 0:
                ax.set_ylabel(f"{rowtitle}\n(viral reads)")
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    hl = []
    for key, col, mk, lab in BAR_SERIES:
        if lab is None:
            continue
        if mk:
            hl.append(Line2D([], [], ls="none", marker=mk, ms=5 * MS_SCALE.get(mk, 1), color=col,
                             markeredgewidth=0, label=lab))
        else:
            hl.append(Patch(fc=col, ec="none", label=lab))
    hl += [Patch(fc="#e34948", ec="none", label="Complete reference"),
           Patch(fc="#f5b3b2", ec="none", label="Source genomes removed")]
    fig.legend(handles=hl, loc="lower center", ncol=4, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 0))
    fig.tight_layout(rect=(0, 0.1, 1, 1), h_pad=1.4)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(f"{args.out}.{ext}", dpi=300)
        print("wrote", f"{args.out}.{ext}")


if __name__ == "__main__":
    main()
