#!/usr/bin/env python3
"""Coverage profiles across a titration series, one panel per deduplicator.

This is the Figure 4 analogue of the TELSVirus paper (doi 10.1093/molbev/msaf261): genome
position on x, aligned read depth on y, one coloured line per dilution. The paper draws a single
panel for the pipeline's own output; here each tool gets its own panel so the profiles can be
read against each other, with the pre-dedup profile as the common reference.

What the shape means
--------------------
Breadth and depth degrade differently as template runs out. A profile that stays flat across the
genome but drops in height is losing depth while keeping the genome covered -- reads are still
spread evenly, there is just less of everything. A profile that breaks into disconnected humps is
losing breadth: whole stretches of the genome have no reads at all, and a consensus called from
it will have gaps regardless of how deep the surviving peaks are.

For a deduplicator the interesting comparison is against pre-dedup at the same dilution. Removing
duplicates should scale a profile down without changing its shape -- duplicates sit on top of
existing coverage, so discarding them lowers peaks rather than opening gaps. A tool whose profile
develops gaps that pre-dedup does not have is removing reads it should have kept.

Log y-axis
----------
The paper splits its y axis into thirds (0-400, 400-200,000, 200,000-400,000 reads) to make the
low-depth dilutions visible beside the high-depth ones. A log axis does the same job continuously
and without the discontinuities, so that is what is used here.
"""
import argparse
import os
from collections import OrderedDict, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Same labels and order as the other titration figures, so the set reads as one.
TOOL_LABEL = OrderedDict([
    ("pre_dedup", "No deduplication"),
    ("duplo", "Duplo"),
    ("blat", "TELSVirus (TLS-BLAT)"),
    ("picard", "Picard"),
    ("samtools", "samtools"),
    ("pbmarkdup", "pbmarkdup"),
    ("fastx", "FASTX"),
    ("cdhitdup", "CD-HIT-DUP"),
    ("seqkit", "seqkit"),
    ("clumpify", "Clumpify"),
    ("triededup", "TrieDedup"),
    ("dupaway", "dupaway"),
])


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--parts", required=True,
                    help="TSV of 'sample<TAB>tool<TAB>titration<TAB>selected_log<TAB>depth_tsv'")
    ap.add_argument("--out-png", required=True)
    ap.add_argument("--sample", help="restrict to one replicate (default: all, faceted by row)")
    ap.add_argument("--accession",
                    help="plot this accession. Default: per (sample, tool), the accession that "
                         "the least-diluted point selected, so one genome is followed down the "
                         "series instead of the profile jumping between references.")
    ap.add_argument("--virus",
                    help="restrict target selection to this virus (substring match on the strain "
                         "name). Essential on a multi-virus panel: the best-covered target in a "
                         "porcine sample may be an incidental co-infection rather than the virus "
                         "under study, and the profile would then follow the wrong genome.")
    ap.add_argument("--bin", type=int, default=25,
                    help="average depth into bins of this many bases (default 25); 1 disables")
    return ap.parse_args()


def read_selected(path, virus=None):
    """{accession: (horizontal_cov, mean_depth)} from a targets log, optionally restricted to
    one virus by substring match on the strain name."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 4 or f[0] == "Accession":
                continue
            if virus and virus.lower() not in f[1].lower():
                continue
            try:
                out[f[0]] = (float(f[2]), float(f[3]))
            except ValueError:
                continue
    return out


def read_depth(path, accession):
    """(positions, depths) for one accession from a 3-column depth track."""
    pos, dep = [], []
    if not os.path.exists(path):
        return np.array([]), np.array([])
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 3 or f[0] != accession:
                continue
            try:
                pos.append(int(f[1])); dep.append(float(f[2]))
            except ValueError:
                continue
    return np.array(pos), np.array(dep)


def binned(pos, dep, width):
    """Mean depth per fixed-width bin. Uncovered positions are absent from a pileup, so they
    must count as zero -- averaging only the covered positions would hide exactly the gaps this
    figure exists to show."""
    if width <= 1 or pos.size == 0:
        return pos, dep
    full = np.zeros(pos.max() + 1)
    full[pos] = dep
    n = (full.size // width) * width
    if n == 0:
        return pos, dep
    b = full[:n].reshape(-1, width).mean(axis=1)
    return np.arange(b.size) * width, b


def main():
    args = parse_args()

    rows = []
    with open(args.parts) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if not ln or ln.startswith("#"):
                continue
            f = ln.split("\t")
            if len(f) < 5:
                continue
            sample, tool, titr, sel, depth = f[:5]
            if args.sample and sample != args.sample:
                continue
            rows.append((sample, tool, titr, sel, depth))
    if not rows:
        raise SystemExit("no rows in --parts (after filtering) - nothing to plot")

    samples = sorted({r[0] for r in rows})
    tools = [t for t in TOOL_LABEL if t in {r[1] for r in rows}]
    tools += sorted({r[1] for r in rows} - set(TOOL_LABEL))

    # Follow one genome down each series: the accession the least-diluted point selected. With
    # a panel of near-identical references the best-covered accession changes between dilutions,
    # so picking per-point would overlay profiles from different genomes in a single panel.
    anchor = {}
    for sample in samples:
        for tool in tools:
            pts = sorted([r for r in rows if r[0] == sample and r[1] == tool], key=lambda r: r[2])
            for _, _, _, sel, _ in pts:
                hits = read_selected(sel, args.virus)
                if hits:
                    anchor[(sample, tool)] = (args.accession if args.accession
                                              else max(hits, key=lambda k: hits[k]))
                    break

    titrations = sorted({r[2] for r in rows})
    cmap = plt.get_cmap("viridis", max(len(titrations), 2))
    colour = {t: cmap(i) for i, t in enumerate(titrations)}

    ncol = min(len(tools), 4) or 1
    nrow = len(samples) * -(-len(tools) // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 3.2 * nrow),
                             squeeze=False, sharey=True)
    flat = [ax for r in axes for ax in r]

    ymax = 1.0
    i = 0
    for sample in samples:
        for tool in tools:
            ax = flat[i]; i += 1
            acc = anchor.get((sample, tool))
            title = TOOL_LABEL.get(tool, tool)
            if len(samples) > 1:
                title = f"{sample} - {title}"
            ax.set_title(title, fontsize=10, loc="left")
            ax.set_yscale("log")
            ax.grid(alpha=0.3, which="both")
            if acc is None:
                ax.text(0.5, 0.5, "no target above threshold", transform=ax.transAxes,
                        ha="center", va="center", color="0.5", fontsize=9)
                continue
            drew = False
            for _, _, titr, _, depth_tsv in sorted(
                    [r for r in rows if r[0] == sample and r[1] == tool], key=lambda r: r[2]):
                pos, dep = read_depth(depth_tsv, acc)
                if pos.size == 0:
                    continue
                x, y = binned(pos, dep, args.bin)
                y = np.where(y > 0, y, np.nan)     # log axis: gaps read as breaks in the line
                if np.isfinite(y).any():
                    ymax = max(ymax, float(np.nanmax(y)))
                ax.plot(x, y, color=colour[titr], linewidth=1.0, label=titr)
                drew = True
            ax.set_xlabel(f"position in {acc} (bp)", fontsize=8)
            if not drew:
                ax.text(0.5, 0.5, "no coverage track", transform=ax.transAxes,
                        ha="center", va="center", color="0.5", fontsize=9)

    for ax in flat[i:]:
        ax.axis("off")
    for r in range(nrow):
        axes[r][0].set_ylabel("depth (reads)")
    for ax in flat[:i]:
        ax.set_ylim(0.5, ymax * 2)

    handles = [plt.Line2D([], [], color=colour[t], linewidth=2) for t in titrations]
    # Offset the legend by a fixed physical gap rather than a fixed figure fraction: with one
    # panel the figure is ~3 inches tall and a fraction-based offset lands the legend on top of
    # the x-axis label, while with nine panels the same fraction leaves it floating far below.
    fig_h = 3.2 * nrow
    fig.legend(handles, titrations, loc="lower center", ncol=min(len(titrations), 9),
               frameon=False, title="dilution", bbox_to_anchor=(0.5, -0.55 / fig_h))
    fig.suptitle("Coverage profiles across the titration series", y=0.995)
    fig.tight_layout(rect=(0, 0.02, 1, 0.97))
    fig.savefig(args.out_png, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {args.out_png}  ({len(samples)} sample(s) x {len(tools)} tool(s))")


if __name__ == "__main__":
    main()
