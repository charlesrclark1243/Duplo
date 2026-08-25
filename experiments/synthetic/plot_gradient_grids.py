#!/usr/bin/env python3
"""Render the parent-similarity gradient results as 3x3 grids: rows = read accuracy
(90/95/99%), columns = precision/recall/f1, x = mean parent pairwise ANI,
lines = every deduplicator with rows at that level, mean +/- std over seeds.
Produces one grid per level: gradient_grid_pair.png and gradient_grid_read.png.

Input: gradient_scores.tsv from score_sweep.py, columns:
  label  x  y  seed  achieved  sim_mean  accuracy  tool  level  precision  recall  f1
"""
import argparse, os
from collections import defaultdict
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ACCS = ["acc090", "acc095", "acc099"]
ACCLAB = {"acc090": "90%", "acc095": "95%", "acc099": "99%"}
METRICS = ["precision", "recall", "f1"]
MIDX = {"precision": 9, "recall": 10, "f1": 11}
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


def load(path, level):
    # data[acc][tool][metric][floor] -> [values over seeds]; sm[acc][floor] -> [sim_mean]
    data = {a: {t: {m: defaultdict(list) for m in METRICS} for t in TOOLS} for a in ACCS}
    sm = {a: defaultdict(list) for a in ACCS}
    with open(path) as f:
        next(f)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if c[8] != level or c[6] not in ACCS or c[7] not in TOOLS:
                continue
            acc, tool = c[6], c[7]
            fy = floor_of(c[0]); smean = float(c[5])
            sm[acc][fy].append(smean)
            for m in METRICS:
                data[acc][tool][m][fy].append(float(c[MIDX[m]]))
    return data, sm


def curve(md, xof):
    pts = [(xof[fy], np.mean(md[fy]), np.std(md[fy])) for fy in md if md[fy]]
    pts.sort(key=lambda p: p[0])
    return ([p[0] for p in pts], np.array([p[1] for p in pts]), np.array([p[2] for p in pts]))


def make_grid(path, level, out, label="", tools=None, title_tools=None):
    """Render one 3x3 grid: accuracy (rows) x metric (columns), one line per tool.

    Only tools with rows at this level are drawn, so a tool contributes a line where it has
    data and simply does not appear where it has none -- Clumpify has no pair-level partition
    (adapters.py could not verify one), so it is absent from the pair grid and present in the
    read grid, rather than showing as a misleading flat zero.
    """
    data, sm = load(path, level)
    tools = tools if tools is not None else TOOLS
    fig, axes = plt.subplots(3, 3, figsize=(14, 12), sharex=True, sharey=True)
    drew = False
    drawn = set()          # tools that actually contributed a line, for an honest title
    for ri, acc in enumerate(ACCS):
        xof = {fy: np.mean(v) for fy, v in sm[acc].items()}
        for ci, m in enumerate(METRICS):
            ax = axes[ri][ci]
            for tool, (col, mk, ls, lab) in tools.items():
                md = data[acc][tool][m]
                if not any(md.values()):
                    continue
                xs, ys, es = curve(md, xof)
                if not xs:
                    continue
                ax.fill_between(xs, ys - es, ys + es, color=col, alpha=0.12)
                ax.plot(xs, ys, color=col, marker=mk, ms=4, lw=1.7, ls=ls, label=lab)
                drew = True
                drawn.add(tool)
            ax.set_ylim(0, 1.03); ax.grid(True, alpha=0.3)
            if ri == 0:
                ax.set_title(m, fontsize=13)
            if ci == 0:
                ax.set_ylabel(f"accuracy {ACCLAB[acc]}\n\n{level}-level value", fontsize=11)
            if ri == 2:
                ax.set_xlabel("mean parent pairwise ANI")
    if not drew:
        plt.close(fig)
        return False
    axes[0][2].legend(loc="lower left", fontsize=8, ncol=2)
    # The label goes in the title so a figure always states which configuration produced it
    # (mislabelled grids have cost real debugging time here).
    which = title_tools or f"{len(drawn)} deduplicators"
    fig.suptitle(f"Parent-similarity gradient — {level.upper()}-level: {which} "
                 f"(mean +/- std over seeds)" + (f"\n{label}" if label else ""), fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(out, dpi=120)
    print("wrote", out)
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", default="gradient_scores.tsv")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--prefix", default="gradient_grid",
                    help="output basename prefix; files are <prefix>_pair.png / <prefix>_read.png")
    ap.add_argument("--label", default="",
                    help="configuration label stamped into the figure title")
    ap.add_argument("--force", action="store_true",
                    help="allow overwriting existing plots (refused by default)")
    args = ap.parse_args()

    outs = {lvl: os.path.join(args.outdir, f"{args.prefix}_{lvl}.png") for lvl in ("pair", "read")}
    if not args.force:
        clashes = [p for p in outs.values() if os.path.exists(p)]
        if clashes:
            raise SystemExit(
                "refusing to overwrite existing plot(s):\n  " + "\n  ".join(clashes) +
                "\nPass a different --prefix, or --force to overwrite.")
    for lvl, path in outs.items():
        make_grid(args.scores, lvl, path, args.label)


if __name__ == "__main__":
    main()
