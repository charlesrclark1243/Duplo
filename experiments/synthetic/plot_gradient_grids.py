#!/usr/bin/env python3
"""Render the parent-similarity gradient results as ONE page: pair-level (left) and read-level
(right), each a 3x3 grid -- rows = read accuracy (90/95/99%), columns = precision/recall/F1,
x = mean parent pairwise ANI, one line per deduplicator.

One figure per setting (--setting): every line is that tool's mean over seeds AT THAT SETTING,
and the shaded band is +/- 1 sd over seeds at that setting. Tools with no setting-dependent
parameter have a single result, scored under moderate, which applies to every setting; they are
drawn from the moderate rows in every figure. So pass the moderate scores alongside the setting's
own, e.g. --scores gradient_scores_moderate.tsv gradient_scores_loose.tsv --setting loose.

Input: one or more gradient_scores TSVs from score_gradient.py, columns:
  label  x  y  seed  achieved  sim_mean  accuracy  tool  level  precision  recall  f1  [setting]
(a file without the setting column is read as moderate). Writes <prefix>.pdf and <prefix>.png.

--paper writes the manuscript figures instead: <prefix>_read.{pdf,png} and <prefix>_pair.{pdf,png},
each one 3x3 grid with publication tool names and no title. Every method is drawn once, with the
coordinate-based tools taken from their viral+host rows (the condition the paper reports); their
viral-only rows are left out. Clumpify has no pair-level rows, so it is absent from the pair figure.
"""
import argparse, os
from collections import defaultdict
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from settings import SETTING_TOOL_LABELS

ACCS = ["acc090", "acc095", "acc099"]
ACCLAB = {"acc090": "90%", "acc095": "95%", "acc099": "99%"}
METRICS = ["precision", "recall", "f1"]
MLAB = {"precision": "precision", "recall": "recall", "f1": "F1"}
MIDX = {"precision": 9, "recall": 10, "f1": 11}
LEVELS = ["pair", "read"]
# tool -> (color, marker, linestyle, legend label)
#
# CORE are the reference-based deduplicators, BASELINES the substitution/exact-match ones.
# They are split only to keep the color/marker assignments grouped and stable; both are drawn
# on the same grid, one line per tool, so every tool is compared on identical axes.
CORE = {
    "Duplo":    ("#1f77b4", "o", "-",  "Duplo"),
    "Picard":   ("#d62728", "s", "--", "Picard"),
    "samtools": ("#ff7f0e", "x", "--", "samtools"),
    "TLS":      ("#2ca02c", "^", "-.", "TLS-BLAT"),
    "FastDup":  ("#c49c94", "1", "--", "FastDup"),
    # Same markers aligned to viral panel + host (run_markdup_hostref.sh): same color, dotted.
    "Picard (viral+host)":   ("#d62728", "s", ":", "Picard (viral+host)"),
    "samtools (viral+host)": ("#ff7f0e", "x", ":", "samtools (viral+host)"),
    "FastDup (viral+host)":  ("#c49c94", "1", ":", "FastDup (viral+host)"),
    # Picard on library 1's sources-removed panel + host (slurm/synthetic/gradient_srcremoved.sh).
    "Picard (sources removed)": ("#d62728", "s", "-.", "Picard (sources removed)"),
    "samtools (sources removed)": ("#ff7f0e", "x", "-.", "samtools (sources removed)"),
    "FastDup (sources removed)":  ("#c49c94", "1", "-.", "FastDup (sources removed)"),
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

# Earlier manuscript figures (--paper; not in the paper): score-file tool -> (color, marker, linestyle, label), in legend
# order. Coordinate tools come from their viral+host rows only.
PAPER_TOOLS = {
    "Duplo":                 ("#1f77b4", "o", "-",  "Duplo"),
    "TLS":                   ("#2ca02c", "^", "-.", "TELSVirus"),
    "Picard (viral+host)":   ("#d62728", "s", "--", "Picard MarkDuplicates"),
    "samtools (viral+host)": ("#ff7f0e", "x", ":",  "SAMtools markdup"),
    "FastDup (viral+host)":  ("#c49c94", "1", "-.", "FastDup"),
    "pbmarkdup":             ("#8c564b", "P", "-",  "pbmarkdup"),
    "Clumpify":              ("#bcbd22", "<", "-",  "BBTools Clumpify"),
    "FASTX":                 ("#9467bd", "v", ":",  "FASTX Collapser"),
    "CD-HIT-DUP":            ("#e377c2", "D", "--", "CD-HIT-DUP"),
    "seqkit":                ("#7f7f7f", "*", "-.", "seqkit rmdup"),
    "TrieDedup":             ("#17becf", ">", ":",  "TrieDedup"),
    "dupaway":               ("#aec7e8", "h", "--", "Fastq-dupaway"),
}
PAPER_MLAB = {"precision": "Precision", "recall": "Recall", "f1": "$F_1$-score"}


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
    """(xs, mean, sd) over seeds, sorted by x, for floors that have values.

    NaN (precision of a tool that removed nothing in that cell) is left out of the mean and sd;
    a floor where every seed is NaN is not drawn, rather than drawn as a perfect score."""
    pts = sorted((xof[fy], np.nanmean(v), np.nanstd(v)) for fy, v in md.items()
                 if v and fy in xof and not np.all(np.isnan(v)))
    return (np.array([p[0] for p in pts]), np.array([p[1] for p in pts]),
            np.array([p[2] for p in pts]))


def tool_rows(data, setting, level, acc, tool, metric):
    """A tool's per-floor values at `setting`; for a tool with no rows at that setting (no
    setting-dependent parameter, so scored once under moderate) its moderate rows, which are its
    result at every setting."""
    md = data[setting][level][acc][tool][metric]
    if any(md.values()):
        return md
    if tool in SETTING_TOOL_LABELS:
        return {}      # it HAS a setting but was not scored at this one: draw nothing, not moderate
    return data["moderate"][level][acc][tool][metric]


def draw_panel(ax, data, sm, level, acc, metric, setting, tools=TOOLS, ms=2.5, lw=1.1, alpha=0.12):
    """One line per tool: mean over seeds at `setting`, band +/- 1 sd over seeds."""
    xof = {fy: np.mean(v) for fy, v in sm[acc].items()}
    drawn = set()
    for tool, (col, mk, ls, lab) in tools.items():
        md = tool_rows(data, setting, level, acc, tool, metric)
        if not md or not any(md.values()):
            continue
        xs, ys, sd = curve(md, xof)
        if not len(xs):
            continue
        ax.fill_between(xs, ys - sd, ys + sd, color=col, alpha=alpha, lw=0)
        ax.plot(xs, ys, color=col, marker=mk, ms=ms, lw=lw, ls=ls, label=lab)
        drawn.add(tool)
    return drawn


def make_figure(paths, out_prefix, setting, label=""):
    data, sm = load(paths)
    if setting not in data:
        raise SystemExit(f"no {setting} rows in the scores")
    if setting != "moderate" and "moderate" not in data:
        print("warning: no moderate scores given -- tools without a setting will be missing")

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
                drawn |= draw_panel(ax, data, sm, level, acc, m, setting)
                ax.set_ylim(0, 1.03); ax.grid(True, alpha=0.3)
                ax.tick_params(labelsize=7)
                if ri == 0:
                    ax.set_title(MLAB[m], fontsize=9)
                if ci == 0:
                    ax.set_ylabel(f"{ACCLAB[acc]} accuracy", fontsize=8)
                if ri == 2:
                    ax.set_xlabel("mean pairwise source-read identity", fontsize=7)
        sf.suptitle(f"{level.capitalize()}wise", fontsize=11, fontweight="bold", y=0.975)
    if not drawn:
        plt.close(fig)
        raise SystemExit("nothing to plot")

    # One shared legend in the bottom strip, in the fixed TOOLS order.
    handles = [plt.Line2D([], [], color=TOOLS[t][0], marker=TOOLS[t][1], ls=TOOLS[t][2],
                          lw=1.1, ms=4, label=TOOLS[t][3]) for t in TOOLS if t in drawn]
    legend_sf.legend(handles=handles, loc="center", ncol=min(len(handles), 6), fontsize=7.5,
                     frameon=False)
    # The setting goes in the title so a figure always states what produced it (mislabeled
    # grids have cost real debugging time here).
    title_sf.suptitle(f"Parent-similarity gradient — {setting} setting: line = mean over seeds, "
                      "shaded = ±1 sd over seeds" + (f"\n{label}" if label else ""),
                      fontsize=9, y=0.7)
    outs = [f"{out_prefix}.pdf", f"{out_prefix}.png"]
    fig.savefig(outs[0])
    fig.savefig(outs[1], dpi=200)
    plt.close(fig)
    for o in outs:
        print("wrote", o)
    return outs


def make_paper_figures(paths, out_prefix, setting):
    """The manuscript figures: one 3x3 grid per level, in separate files, no title."""
    data, sm = load(paths)
    if setting not in data:
        raise SystemExit(f"no {setting} rows in the scores")
    hostref = [t for t in PAPER_TOOLS if "viral+host" in t]
    if not any(data["moderate"]["read"][a][t]["f1"] for a in ACCS for t in hostref):
        print("warning: no viral+host rows -- run run_markdup_hostref.sh first; the "
              "coordinate-based tools will be missing")
    outs = []
    for level in LEVELS:
        # Drawn near print width (7.5 in) so text prints at about 7.5 pt.
        plt.rcParams.update({"font.size": 8})
        fig, axes = plt.subplots(3, 3, figsize=(7.5, 7.6), sharex=True, sharey=True)
        drawn = set()
        for ri, acc in enumerate(ACCS):
            for ci, m in enumerate(METRICS):
                ax = axes[ri][ci]
                drawn |= draw_panel(ax, data, sm, level, acc, m, setting, tools=PAPER_TOOLS,
                                    ms=4, lw=1.4, alpha=0.15)
                ax.set_ylim(-0.02, 1.02); ax.grid(True, alpha=0.3)
                if ri == 0:
                    ax.set_title(PAPER_MLAB[m])
                if ci == 0:
                    ax.set_ylabel(f"{ACCLAB[acc]} accuracy")
                if ri == 2:
                    ax.set_xlabel("Mean pairwise source-read identity")
        if not drawn:
            plt.close(fig)
            raise SystemExit(f"nothing to plot at {level} level")
        handles = [plt.Line2D([], [], color=c, marker=mk, ls=ls, lw=1.4, ms=4, label=lab)
                   for t, (c, mk, ls, lab) in PAPER_TOOLS.items() if t in drawn]
        fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=7,
                   bbox_to_anchor=(0.5, 0))
        fig.tight_layout(rect=(0, 0.09, 1, 1))
        for ext in ("pdf", "png"):
            o = f"{out_prefix}_{level}.{ext}"
            fig.savefig(o, dpi=200)
            outs.append(o)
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
    ap.add_argument("--setting", default=None,
                    help="which setting to draw (loose/moderate/strict); default: the only "
                         "non-moderate setting in --scores, else moderate")
    ap.add_argument("--label", default="",
                    help="configuration label stamped into the figure title")
    ap.add_argument("--force", action="store_true",
                    help="allow overwriting existing plots (refused by default)")
    ap.add_argument("--paper", action="store_true",
                    help="write the manuscript figures, <prefix>_read and <prefix>_pair, instead "
                         "of the one-page overview (see the module docstring)")
    args = ap.parse_args()

    prefix = os.path.join(args.outdir, args.prefix)
    if not args.force:
        targets = ([f"{prefix}_{lv}.{e}" for lv in LEVELS for e in ("pdf", "png")]
                   if args.paper else [f"{prefix}.pdf", f"{prefix}.png"])
        clashes = [p for p in targets if os.path.exists(p)]
        if clashes:
            raise SystemExit(
                "refusing to overwrite existing plot(s):\n  " + "\n  ".join(clashes) +
                "\nPass a different --prefix, or --force to overwrite.")
    setting = args.setting
    if setting is None:
        present = set()
        for p in args.scores:
            with open(p) as f:
                next(f)
                present |= {(ln.rstrip("\n").split("\t") + [""] * 13)[12] or "moderate" for ln in f}
        others = sorted(present - {"moderate"})
        setting = others[0] if len(others) == 1 else "moderate"
    if args.paper:
        make_paper_figures(args.scores, prefix, setting)
    else:
        make_figure(args.scores, prefix, setting, args.label)


if __name__ == "__main__":
    main()
