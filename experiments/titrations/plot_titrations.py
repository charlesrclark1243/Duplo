#!/usr/bin/env python3
"""Merge per-tool on_target_stats tables and plot post-dedup on-target read counts.

A 2x2 grid, one panel per deduplicator; within a panel, one line per sample (a sequencing
run). x = titration points in lexicographic order of the input read filenames, y = reads
mapped to the viral panel after deduplication, on a log10 axis.

Ideal decay
-----------
A log-10 dilution series should lose an order of magnitude of template per step, so on a log10
axis perfect tracking is a straight line of slope -1 per titration step. Each panel draws that
reference so a tool's departure from it is readable directly: flattening at the bottom means
counts stop following the dilution (background/false positives dominate), and a steeper fall
means signal is being lost faster than the dilution removes it.

X-axis holes
------------
Missing titration points must leave a gap, not close ranks: with bc01-bc06 plus bc08 and bc09
present, bc08 belongs at position 8, not 7. When every titration name ends in digits sharing a
common prefix (bc01, bc02, ...), the trailing integer IS the position, and the axis spans the
full contiguous range from the smallest to the largest seen -- so an entirely absent bc07 still
leaves a hole. Names that do not follow that pattern fall back to the sorted union of all
titration names, which still gaps a sample missing one the others have.
"""
import argparse
import os
import re
from collections import OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Panel order; labels match the synthetic-benchmark figures so the two read as one set.
# Duplo first, then the reference-based tools, then the exact/substitution matchers.
TOOL_ORDER = OrderedDict([
    ("duplo", "Duplo"),
    ("picard", "Picard"),
    ("samtools", "samtools"),
    ("blat", "TLS-BLAT"),
    ("pbmarkdup", "pbmarkdup"),
    ("fastx", "FASTX"),
    ("cdhitdup", "CD-HIT-DUP"),
    ("seqkit", "seqkit"),
    ("clumpify", "Clumpify"),
    ("triededup", "TrieDedup"),
    ("dupaway", "dupaway"),
])


# Panels are the three biological replicates, one per column. The run directories are named by
# date; the figure names them by replicate. Either spelling is accepted on the command line and
# in the parts file, so "apr07" and "rep2" refer to the same sample throughout.
REPLICATES = [("apr03", "rep1"), ("apr07", "rep2"), ("apr15", "rep3")]
REP_OF = {d: r for d, r in REPLICATES}
REP_OF.update({r: r for _, r in REPLICATES})

# One colour/marker per METHOD, since methods are now the lines. Duplo first and heaviest so it
# reads out of a crowded panel; the rest follow the synthetic-benchmark grouping.
METHOD_STYLE = OrderedDict([
    ("duplo",     ("#1f77b4", "o", "-",  2.4)),
    ("blat",      ("#2ca02c", "^", "-.", 1.6)),
    ("picard",    ("#d62728", "s", "--", 1.6)),
    ("samtools",  ("#ff7f0e", "x", "--", 1.6)),
    ("pbmarkdup", ("#8c564b", "P", "-",  1.4)),
    ("fastx",     ("#9467bd", "v", "-",  1.2)),
    ("cdhitdup",  ("#e377c2", "D", "-",  1.2)),
    ("seqkit",    ("#7f7f7f", "*", "-",  1.2)),
    ("clumpify",  ("#bcbd22", "<", "-",  1.2)),
    ("triededup", ("#17becf", ">", "-",  1.2)),
    ("dupaway",   ("#aec7e8", "h", "-",  1.2)),
])


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--parts", required=True,
                    help="TSV of 'sample<TAB>tool<TAB>path_to_on_target_stats.tsv' rows")
    ap.add_argument("--out-tsv", required=True, help="merged long-form table")
    ap.add_argument("--out-png", required=True, help="figure")
    ap.add_argument("--metric", default="MappedToViralDB",
                    help="column to plot (default: post-dedup on-target read count)")
    ap.add_argument("--decay-anchor", choices=["global", "panel"], default="global",
                    help="anchor the ideal-decay line at the highest first-point count across "
                         "the whole dataset (global, default -- identical line in all four "
                         "panels, so panels compare directly) or within each panel")
    ap.add_argument("--no-decay", action="store_true", help="omit the ideal-decay reference")
    return ap.parse_args()


def load(parts_path):
    rows = []
    with open(parts_path) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if not ln:
                continue
            sample, tool, path = ln.split("\t")
            if not os.path.exists(path):
                print(f"  missing, skipped: {path}")
                continue
            df = pd.read_table(path)
            df.insert(0, "Tool", tool)
            df.insert(0, "SampleGroup", sample)
            rows.append(df)
    if not rows:
        raise SystemExit("no input tables found - nothing to merge or plot")
    return pd.concat(rows, ignore_index=True).rename(columns={"Sample": "Titration"})


def axis_positions(titrations):
    """Map each titration name to an x position, preserving holes. Returns (pos, ticks)."""
    m = [re.match(r"^(.*?)(\d+)$", t) for t in titrations]
    if all(m) and len({x.group(1) for x in m}) == 1:
        prefix = m[0].group(1)
        width = max(len(x.group(2)) for x in m)
        nums = sorted(int(x.group(2)) for x in m)
        full = range(nums[0], nums[-1] + 1)          # contiguous: absent points stay as holes
        ticks = [(n, f"{prefix}{n:0{width}d}") for n in full]
        pos = {f"{prefix}{int(x.group(2)):0{width}d}": int(x.group(2)) for x in m}
        return pos, ticks
    ordered = sorted(set(titrations))
    return {t: i for i, t in enumerate(ordered)}, list(enumerate(ordered))


def main():
    args = parse_args()
    df = load(args.parts)
    df.to_csv(args.out_tsv, sep="\t", index=False)
    print(f"wrote {args.out_tsv}  ({len(df)} rows)")

    if args.metric not in df.columns:
        raise SystemExit(f"--metric {args.metric} not in the merged table: {list(df.columns)}")

    # One shared x-axis across all four panels so they line up.
    _, ticks = axis_positions(sorted(df["Titration"].unique()))
    xs = [p for p, _ in ticks]
    samples = sorted(df["SampleGroup"].unique())
    colours = plt.get_cmap("tab10")

    def series(sub):
        """Metric per x position, NaN where absent (matplotlib breaks the line there)."""
        s = sub.set_index("Titration")[args.metric]
        return np.array([s.get(name, np.nan) for _, name in ticks], dtype=float)

    # Ideal decay: one decade per titration step, anchored at the largest first-point count.
    # Group by tool AND sample -- a frame spanning several tools has one row per tool per
    # titration, so indexing by titration alone would not be unique.
    def anchor_of(frame):
        vals = []
        for _, grp in frame.groupby(["Tool", "SampleGroup"], sort=False):
            y = series(grp)
            finite = np.where(np.isfinite(y) & (y > 0))[0]
            if finite.size:
                vals.append((int(finite[0]), float(y[finite[0]])))
        if not vals:
            return None
        i0 = min(i for i, _ in vals)
        return i0, max(v for i, v in vals if i == i0)

    global_anchor = anchor_of(df)

    # Y bounds from every method and replicate, so all three panels share one scale and can be
    # compared across columns at a glance.
    obs = df[args.metric].to_numpy(dtype=float)
    obs = obs[np.isfinite(obs) & (obs > 0)]
    if not obs.size:
        raise SystemExit("no positive counts to plot")
    ylo = 10 ** np.floor(np.log10(obs.min())) / 2
    yhi = 10 ** np.ceil(np.log10(obs.max())) * 2

    # Replicate panels, in rep1/rep2/rep3 order, keyed by whichever spelling the data uses.
    present = set(df["SampleGroup"].unique())
    panels = [(d, r) for d, r in REPLICATES if d in present or r in present]
    panels += [(x, x) for x in sorted(present - {d for d, _ in REPLICATES}
                                              - {r for _, r in REPLICATES})]
    if not panels:
        raise SystemExit("no replicates in the merged table - nothing to plot")

    methods = [m for m in METHOD_STYLE if m in set(df["Tool"].unique())]
    methods += [m for m in sorted(set(df["Tool"].unique()) - set(METHOD_STYLE))]

    fig, axes = plt.subplots(1, len(panels), figsize=(5.2 * len(panels), 4.6),
                             sharex=True, sharey=True, squeeze=False)
    for ax, (key, rep) in zip(axes[0], panels):
        sub = df[(df["SampleGroup"] == key) | (df["SampleGroup"] == rep)]
        ax.set_title(rep, fontsize=13, loc="left", fontweight="bold")
        ax.set_yscale("log")
        ax.set_ylim(ylo, yhi)
        ax.grid(alpha=0.3, which="both")
        ax.set_xticks(xs)
        ax.set_xticklabels([name for _, name in ticks], rotation=45, ha="right")
        ax.margins(x=0.03)
        ax.set_xlabel("titration point")

        # Corner-to-corner log10 reference, drawn like a ROC diagonal: a straight line from the
        # top-left of the axes to the bottom-right. On a log y-axis that is a constant-factor
        # decay per titration step, so a method tracking the dilution runs parallel to it and a
        # method flattening into background noise crosses it.
        if not args.no_decay:
            ax.plot([xs[0], xs[-1]], [yhi, ylo], color="0.35", linestyle=(0, (4, 3)),
                    linewidth=1.4, zorder=1, label="log$_{10}$ baseline")

        for tool in methods:
            t = sub[sub["Tool"] == tool]
            if t.empty:
                continue
            col, mk, ls, lw = METHOD_STYLE.get(tool, ("0.4", ".", "-", 1.2))
            y = series(t)
            y[~(y > 0)] = np.nan          # log axis: drop zero/negative counts
            ax.plot(xs, y, color=col, marker=mk, linestyle=ls, linewidth=lw,
                    markersize=5.0, label=TOOL_ORDER.get(tool, tool))

        if sub.empty:
            ax.text(0.5, 0.5, "no data", transform=ax.transAxes,
                    ha="center", va="center", color="0.5")

    axes[0][0].set_ylabel(f"{args.metric}\n(post-dedup, log$_{{10}}$)")
    handles, labels = axes[0][0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="lower center", ncol=min(len(labels), 6),
                   frameon=False, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle("Serum titration: post-deduplication on-target read counts", y=0.99)
    fig.tight_layout(rect=(0, 0.04, 1, 0.94))
    fig.savefig(args.out_png, dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {args.out_png}  ({len(panels)} replicates x {len(methods)} methods)")


if __name__ == "__main__":
    main()
