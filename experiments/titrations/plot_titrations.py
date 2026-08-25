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


# The headline 2x2: Duplo against the three reference-based deduplicators. Fixed rather than
# derived from what ran, so this figure means the same thing regardless of --tools. Every tool,
# these four included, additionally gets its own standalone figure.
CORE_TOOLS = [
    ("duplo", "Duplo"),
    ("blat", "TLS-BLAT"),
    ("picard", "Picard"),
    ("samtools", "samtools"),
]

SAMPLE_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]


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

    # Y bounds computed once from ALL tools and applied to every figure, so a per-tool plot can
    # be laid beside the 4-panel one -- or beside another tool's -- and read on the same scale.
    # The ideal-decay reference keeps falling past the last data point; left to autoscale it
    # would add several empty decades below the data.
    obs = df[args.metric].to_numpy(dtype=float)
    obs = obs[np.isfinite(obs) & (obs > 0)]
    ylim = ((10 ** np.floor(np.log10(obs.min())) / 2,
             10 ** np.ceil(np.log10(obs.max())) * 2) if obs.size else None)

    def draw_panel(ax, tool, label):
        """Render one tool onto ax. Shared by the 4-panel figure and the per-tool figures so
        the two can never drift apart in styling or in what they draw."""
        sub_tool = df[df["Tool"] == tool]
        ax.set_title(label, fontsize=12, loc="left", fontweight="bold")
        ax.set_yscale("log")
        ax.grid(alpha=0.3, which="both")
        ax.set_xticks(xs)
        ax.set_xticklabels([name for _, name in ticks], rotation=45, ha="right")
        ax.margins(x=0.03)
        if ylim:
            ax.set_ylim(*ylim)

        if sub_tool.empty:
            ax.text(0.5, 0.5, "no data", transform=ax.transAxes,
                    ha="center", va="center", color="0.5")
            return

        for i, smp in enumerate(samples):
            s = sub_tool[sub_tool["SampleGroup"] == smp]
            if s.empty:
                continue
            y = series(s)
            y[~(y > 0)] = np.nan          # log axis: drop zero/negative counts
            ax.plot(xs, y, color=colours(i % 10), marker=SAMPLE_MARKERS[i % len(SAMPLE_MARKERS)],
                    linestyle="-", linewidth=1.7, markersize=5.5, label=smp)

        if not args.no_decay:
            anc = global_anchor if args.decay_anchor == "global" else anchor_of(sub_tool)
            if anc is not None:
                i0, y0 = anc
                decay = [y0 * 10.0 ** (-(x - xs[i0])) for x in xs]
                ax.plot(xs, decay, color="0.35", linestyle=(0, (4, 3)), linewidth=1.4,
                        zorder=1, label="ideal 10x decay")

    ylabel = f"{args.metric}\n(post-dedup, log$_{{10}}$)"
    present = set(df["Tool"].unique())

    # ---- the headline figure: Duplo against the three reference-based tools ----------------
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), sharex=True, sharey=True, squeeze=False)
    for ax, (tool, label) in zip(axes.ravel(), CORE_TOOLS):
        draw_panel(ax, tool, label)
    for ax in axes[1, :]:
        ax.set_xlabel("titration point")
    for ax in axes[:, 0]:
        ax.set_ylabel(ylabel)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="lower center", ncol=min(len(labels), 6),
                   frameon=False, bbox_to_anchor=(0.5, -0.005))
    fig.suptitle("Serum titration: post-deduplication on-target read counts", y=0.98)
    fig.tight_layout(rect=(0, 0.05, 1, 0.96))
    fig.savefig(args.out_png, dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {args.out_png}  ({', '.join(l for _, l in CORE_TOOLS)})")

    # ---- one standalone figure per tool -----------------------------------------------------
    # Every tool that produced rows, including the four above, so each has a full-size figure
    # that can be dropped into a supplement on its own.
    ordered = [(t, l) for t, l in TOOL_ORDER.items() if t in present]
    ordered += [(t, t) for t in sorted(present - set(TOOL_ORDER))]
    stem, ext = os.path.splitext(args.out_png)
    for tool, label in ordered:
        f1, ax = plt.subplots(figsize=(7.0, 4.6))
        draw_panel(ax, tool, label)
        ax.set_xlabel("titration point")
        ax.set_ylabel(ylabel)
        h, l = ax.get_legend_handles_labels()
        if h:
            f1.legend(h, l, loc="lower center", ncol=min(len(l), 6), frameon=False,
                      bbox_to_anchor=(0.5, -0.02))
        f1.suptitle("Serum titration: post-deduplication on-target read counts", y=0.99)
        f1.tight_layout(rect=(0, 0.06, 1, 0.95))
        out = f"{stem}_{tool}{ext}"
        f1.savefig(out, dpi=120, bbox_inches="tight")
        plt.close(f1)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
