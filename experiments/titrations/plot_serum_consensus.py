#!/usr/bin/env python3
"""Real-data counterpart of main-text Figure 4: each Duplo consensus in the serum dilution series
against the reads of its own cluster, both aligned to the PRRSV reference MN073106.1.

Input: results/consensus_vs_members_ed/<titration>_<barcode>_per_cluster.tsv
(experiments/haplotypes/consensus_vs_members_ed.py, identity = 1 - edit distance / sequence length,
the paper's Equation 2, as for the simulated data; slurm/serum/consensus_vs_members_ed.sh; one row per cluster whose consensus and at least
one member aligned). One panel per replicate (apr03, apr07, apr15 = replicates 1-3), pooled over its
dilution points. As in Figure 4, an equal seeded sample per size class (2, 3-5, 6-20, >20 reads) is
drawn, so large clusters are over-represented relative to the libraries; the printed summary uses
every cluster.

  plot_serum_consensus.py [--per-cluster-dir results/consensus_vs_members_ed]
      --out <Overleaf clone>/figures/serum_consensus_vs_members [--per-bin 5000] [--seed 2026]
"""
import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

SIZE_BINS = ["2", "3-5", "6-20", ">20"]
# Ordinal blue ramp of Figure 4 (experiments/consensus_accuracy/consensus_accuracy_v3.py),
# validated there with validate_palette.js --ordinal.
COLORS = dict(zip(SIZE_BINS, ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]))
REPLICATES = {"apr03": "dilutions-1-1 to dilutions-1-9", "apr07": "dilutions-2-1 to dilutions-2-9",
              "apr15": "dilutions-3-1 to dilutions-3-9"}   # dataset names (2026-12-05)
LO = 0.5  # Equation 2 counts unaligned read ends, so identities run lower than BLAST identity
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"   # as Figure 4 (plot_gradient_simple.py)


def load(d):
    files = sorted(glob.glob(os.path.join(d, "*_per_cluster.tsv")))
    if not files:
        raise SystemExit(f"no *_per_cluster.tsv in {d}")
    df = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)
    df["size_bin"] = pd.cut(df["size"], [1, 2, 5, 20, np.inf], labels=SIZE_BINS).astype(str)
    return df


def summarize(df):
    big = df[df["size"] >= 3]
    gain = big["cons_identity"] - big["mean_member_identity"]
    two = df[df["size"] == 2]
    print(f"clusters: {len(df):,}; >=3 reads: {len(big):,}, consensus above member mean in "
          f"{(gain > 0).mean():.1%}, median gain {gain.median():.4f}; 2 reads: median gain "
          f"{(two['cons_identity'] - two['mean_member_identity']).median():.4f}")
    for t, sub in df.groupby("titration"):
        hidden = ((sub["cons_identity"] < LO) | (sub["mean_member_identity"] < LO)).sum()
        print(f"  {t}: {len(sub):,} clusters, {sub['barcode'].nunique()} dilution points, "
              f"{hidden} below {LO} on either axis")


def sample(df, per_bin, seed):
    rng = np.random.default_rng(seed)
    parts = []
    for (_, b), sub in df.groupby(["titration", "size_bin"]):
        n = min(per_bin, len(sub))
        parts.append(sub.iloc[rng.choice(len(sub), n, replace=False)])
    return pd.concat(parts, ignore_index=True)


def plot(s, out):
    """Laid out exactly as main-text Figure 4 (plot_compound_gradient_consensus.py fig_b_only, 2026-12-02):
    7.0 x 2.85 in, same fonts, colors, spines, point size and legend row below the panels."""
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    titr = [t for t in REPLICATES if t in set(s["titration"])]
    fig = plt.figure(figsize=(7.0, 2.85))
    gs = fig.add_gridspec(2, len(titr), height_ratios=[1, 0.13], hspace=0.55, wspace=0.16)
    axes = [fig.add_subplot(gs[0, c]) for c in range(len(titr))]
    for ax in axes[1:]:
        ax.sharey(axes[0]); ax.tick_params(labelleft=False)
    hidden = 0
    for ci, (ax, t) in enumerate(zip(axes, titr)):
        sub = s[s["titration"] == t]
        hidden += ((sub["cons_identity"] < LO) | (sub["mean_member_identity"] < LO)).sum()
        ax.plot([LO, 1], [LO, 1], color=INK2, lw=0.9, ls="--", zorder=1)
        for b in SIZE_BINS:
            p = sub[sub["size_bin"] == b]
            ax.scatter(p["mean_member_identity"], p["cons_identity"], s=1.0, alpha=0.30,
                       color=COLORS[b], edgecolors="none", rasterized=False, zorder=2)  # fully vector (journal requirement, 2026-12-18)
        ax.set_title(REPLICATES[t], fontsize=8.5, color=INK)
        ax.set_xlim(LO, 1.0)
        ax.set_ylim(LO, 1.0)
        ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
        ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
        ax.set_aspect("equal")
        ax.set_xlabel("Mean read identity to MN073106.1", fontsize=7.3)
        if ci == 0:
            ax.set_ylabel("Consensus identity to MN073106.1")
        ax.grid(color=GRID, lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    leg = fig.add_subplot(gs[1, :]); leg.axis("off")
    hb = [Line2D([], [], ls="none", label="Reads in duplicate group:")]
    hb += [Line2D([], [], ls="none", marker="o", ms=5, color=COLORS[b], label=f"{b} reads") for b in SIZE_BINS]
    leg.legend(handles=hb, loc="center", ncol=5, frameon=False, fontsize=7.5, handletextpad=0.3, columnspacing=1.5)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{out}.{ext}", dpi=300, bbox_inches="tight")
    print(f"sampled {len(s):,} clusters; {hidden} sampled points lie below {LO} and are not shown")
    print(f"wrote {out}.png and {out}.pdf")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--per-cluster-dir", default="results/consensus_vs_members_ed")
    ap.add_argument("--out", required=True, help="output prefix, e.g. <Overleaf clone>/figures/serum_consensus_vs_members")
    ap.add_argument("--per-bin", type=int, default=5000, help="clusters sampled per size class and replicate")
    ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args()
    df = load(a.per_cluster_dir)
    summarize(df)
    plot(sample(df, a.per_bin, a.seed), a.out)


if __name__ == "__main__":
    main()
