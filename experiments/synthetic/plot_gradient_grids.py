#!/usr/bin/env python3
"""Render the parent-similarity gradient results as ONE page: pair-level (left) and read-level
(right), each a 3x3 grid -- rows = read accuracy (90/95/99%), columns = precision/recall/F1,
x = mean parent pairwise ANI, one line per deduplicator.

Lines are the MODERATE setting, averaged over seeds. When the loose and strict settings were
scored too, each tool that has a setting-dependent parameter (Duplo, TLS-BLAT, Clumpify,
CD-HIT-DUP) gets a shaded band spanning its loose..strict curves; tools with no such parameter
are a single line. When only one setting was scored, the band is instead +/- 1 sd over seeds.

Input: one or more gradient_scores TSVs from score_gradient.py, columns:
  label  x  y  seed  achieved  sim_mean  accuracy  tool  level  precision  recall  f1  [setting]
(a file without the setting column is read as moderate). Writes <prefix>.pdf and <prefix>.png.
"""
import argparse, os
from collections import defaultdict
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ACCS = ["acc090", "acc095", "acc099"]
ACCLAB = {"acc090": "90%", "acc095": "95%", "acc099": "99%"}
METRICS = ["precision", "recall", "f1"]
MLAB = {"precision": "precision", "recall": "recall", "f1": "F1"}
MIDX = {"precision": 9, "recall": 10, "f1": 11}
LEVELS = ["pair", "read"]
# tool -> (color, marker, linestyle, legend label)
#
# CORE are the reference-based deduplicators, BASELINES the substitution/exact-match ones.
# They are split only to keep the colour/marker assignments grouped and stable; both are drawn
# on the same grid, one line per tool, so every tool is compared on identical axes.
CORE = {
    "Duplo":    ("#1f77b4", "o", "-",  "Duplo"),
    "Picard":   ("#d62728", "s", "--", "Picard"),
    "samtools": ("#ff7f0e", "x", "--", "samtools"),
    "TLS":      ("#2ca02c", "^", "-.", "TLS-BLAT"),
    "FastDup":  ("#c49c94", "1", "--", "FastDup"),
}
BASELINES = {
    "pbmarkdup":  ("#8c564b", "P", "-",  "pbmarkdup"),
    "FASTX":      ("#9467bd", "v", "-",  "FASTX"),
    "CD-HIT-DUP": ("#e377c2", "D", "-",  "CD-HIT-DUP"),
    "seqkit":     ("#7f7f7f", "*", "-",  "seqkit"),
    "Clumpify":   ("#bcbd22", "<", "-",  "Clumpify"),
    "TrieDedup":  ("#17becf", ">", "-",  "TrieDedup"),
    "dupaway":    ("#aec7e8", "h", "-",  "dupaway"),
}
TOOLS = {**CORE, **BASELINES}


def floor_of(label):
    return float(label.split("_y")[1].split("_s")[0])


def load(paths):
    """data[setting][level][acc][tool][metric][floor] -> [values over seeds];
    sm[acc][floor] -> [sim_mean] (cells are shared by every setting)."""
    nest = lambda: defaultdict(lambda: defaultdict(lambda: defaultdict(
        lambda: defaultdict(lambda: defaultdict(list)))))
    data = defaultdict(nest)
    sm = {a: defaultdict(list) for a in ACCS}
    for path in paths:
        with open(path) as f:
            next(f)
            for ln in f:
                c = ln.rstrip("\n").split("\t")
                if c[6] not in ACCS or c[7] not in TOOLS or c[8] not in LEVELS:
                    continue
                st = (c[12] if len(c) > 12 else "") or "moderate"
                acc, tool, lvl = c[6], c[7], c[8]
                fy = floor_of(c[0])
                sm[acc][fy].append(float(c[5]))
                for m in METRICS:
                    data[st][lvl][acc][tool][m][fy].append(float(c[MIDX[m]]))
    return data, sm


def curve(md, xof):
    """(xs, mean, sd) over seeds, sorted by x, for floors that have values."""
    pts = sorted((xof[fy], np.mean(v), np.std(v)) for fy, v in md.items() if v and fy in xof)
    return (np.array([p[0] for p in pts]), np.array([p[1] for p in pts]),
            np.array([p[2] for p in pts]))


def draw_panel(ax, data, sm, level, acc, metric, ranged):
    """One tool per line (moderate); band = loose..strict range, or +/- sd over seeds."""
    xof = {fy: np.mean(v) for fy, v in sm[acc].items()}
    drawn = set()
    for tool, (col, mk, ls, lab) in TOOLS.items():
        md = data["moderate"][level][acc][tool][metric]
        if not any(md.values()):
            continue
        xs, ys, sd = curve(md, xof)
        if not len(xs):
            continue
        others = [curve(data[s][level][acc][tool][metric], xof)
                  for s in ("loose", "strict") if any(data[s][level][acc][tool][metric].values())]
        if ranged and others:
            # envelope of the three settings' mean curves, on the moderate x grid
            stack = [ys] + [np.interp(xs, ox, oy) for ox, oy, _ in others if len(ox)]
            ax.fill_between(xs, np.min(stack, axis=0), np.max(stack, axis=0),
                            color=col, alpha=0.18, lw=0)
        elif not ranged:
            ax.fill_between(xs, ys - sd, ys + sd, color=col, alpha=0.12, lw=0)
        ax.plot(xs, ys, color=col, marker=mk, ms=2.5, lw=1.1, ls=ls, label=lab)
        drawn.add(tool)
    return drawn


def make_figure(paths, out_prefix, label=""):
    data, sm = load(paths)
    if "moderate" not in data:
        raise SystemExit("no moderate rows in the scores -- lines are drawn at moderate")
    ranged = any(s in data for s in ("loose", "strict"))

    # One portrait page, stacked: title strip, pair-level grid, read-level grid, legend strip.
    # The title and legend get their own strips so neither overlaps a grid.
    fig = plt.figure(figsize=(8.5, 11))
    title_sf, pair_sf, read_sf, legend_sf = fig.subfigures(
        4, 1, height_ratios=[0.045, 1, 1, 0.07], hspace=0)
    drawn = set()
    for sf, level in ((pair_sf, "pair"), (read_sf, "read")):
        axes = sf.subplots(3, 3, sharex=True, sharey=True)
        sf.subplots_adjust(left=0.09, right=0.98, top=0.9, bottom=0.08, hspace=0.12, wspace=0.08)
        for ri, acc in enumerate(ACCS):
            for ci, m in enumerate(METRICS):
                ax = axes[ri][ci]
                drawn |= draw_panel(ax, data, sm, level, acc, m, ranged)
                ax.set_ylim(0, 1.03); ax.grid(True, alpha=0.3)
                ax.tick_params(labelsize=7)
                if ri == 0:
                    ax.set_title(MLAB[m], fontsize=9)
                if ci == 0:
                    ax.set_ylabel(f"{ACCLAB[acc]} accuracy", fontsize=8)
                if ri == 2:
                    ax.set_xlabel("mean parent pairwise ANI", fontsize=7)
        sf.suptitle(f"{level.capitalize()}-level", fontsize=11, fontweight="bold", y=0.975)
    if not drawn:
        plt.close(fig)
        raise SystemExit("nothing to plot")

    # One shared legend in the bottom strip, in the fixed TOOLS order.
    handles = [plt.Line2D([], [], color=TOOLS[t][0], marker=TOOLS[t][1], ls=TOOLS[t][2],
                          lw=1.1, ms=4, label=TOOLS[t][3]) for t in TOOLS if t in drawn]
    legend_sf.legend(handles=handles, loc="center", ncol=min(len(handles), 6), fontsize=7.5,
                     frameon=False)
    band = ("shaded: loose–strict range (tools with a tunable parameter)" if ranged
            else "shaded: ±1 sd over seeds")
    # The label goes in the title so a figure always states what produced it (mislabelled grids
    # have cost real debugging time here).
    title_sf.suptitle("Parent-similarity gradient — line: moderate setting, mean over seeds; "
                      + band + (f"\n{label}" if label else ""), fontsize=9, y=0.7)
    outs = [f"{out_prefix}.pdf", f"{out_prefix}.png"]
    fig.savefig(outs[0])
    fig.savefig(outs[1], dpi=200)
    plt.close(fig)
    for o in outs:
        print("wrote", o)
    return outs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", nargs="+", default=["gradient_scores.tsv"],
                    help="one or more score TSVs (e.g. the moderate, loose and strict files)")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--prefix", default="gradient_figure",
                    help="output basename; files are <prefix>.pdf / <prefix>.png")
    ap.add_argument("--label", default="",
                    help="configuration label stamped into the figure title")
    ap.add_argument("--force", action="store_true",
                    help="allow overwriting existing plots (refused by default)")
    args = ap.parse_args()

    prefix = os.path.join(args.outdir, args.prefix)
    if not args.force:
        clashes = [p for p in (f"{prefix}.pdf", f"{prefix}.png") if os.path.exists(p)]
        if clashes:
            raise SystemExit(
                "refusing to overwrite existing plot(s):\n  " + "\n  ".join(clashes) +
                "\nPass a different --prefix, or --force to overwrite.")
    make_figure(args.scores, prefix, args.label)


if __name__ == "__main__":
    main()
