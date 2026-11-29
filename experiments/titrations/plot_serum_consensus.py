#!/usr/bin/env python3
"""Real-data counterpart of main-text Figure 4: each Duplo consensus in the serum dilution series
against the reads of its own cluster, both aligned to the PRRSV reference MN073106.1.

Input: results/consensus_vs_members/<titration>_<barcode>_per_cluster.tsv
(experiments/haplotypes/consensus_vs_members.py; one row per cluster whose consensus and at least
one member aligned). One panel per replicate (apr03, apr07, apr15 = replicates 1-3), pooled over its
dilution points. As in Figure 4, an equal seeded sample per size class (2, 3-5, 6-20, >20 reads) is
drawn, so large clusters are over-represented relative to the libraries; the printed summary uses
every cluster.

  plot_serum_consensus.py [--per-cluster-dir results/consensus_vs_members]
      --out <Overleaf clone>/figures/serum_consensus_vs_members [--per-bin 5000] [--seed 2026]
"""
import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SIZE_BINS = ["2", "3-5", "6-20", ">20"]
# Ordinal blue ramp of Figure 4 (experiments/consensus_accuracy/consensus_accuracy_v3.py),
# validated there with validate_palette.js --ordinal.
COLORS = dict(zip(SIZE_BINS, ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]))
REPLICATES = {"apr03": "Replicate 1", "apr07": "Replicate 2", "apr15": "Replicate 3"}
LO = 0.7
INK, INK2, GRID = "#1a1a1a", "#4d4d4d", "#e3e3e3"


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
    titr = [t for t in REPLICATES if t in set(s["titration"])]
    fig, axes = plt.subplots(1, len(titr), figsize=(4.2 * len(titr), 4.4), sharex=True, sharey=True,
                             facecolor="white")
    axes = np.atleast_1d(axes)
    hidden = 0
    for ax, t in zip(axes, titr):
        sub = s[s["titration"] == t]
        hidden += ((sub["cons_identity"] < LO) | (sub["mean_member_identity"] < LO)).sum()
        ax.set_facecolor("white")
        ax.plot([LO, 1], [LO, 1], color=INK2, lw=1, ls="--", zorder=1)
        for b in SIZE_BINS:
            p = sub[sub["size_bin"] == b]
            ax.scatter(p["mean_member_identity"], p["cons_identity"], s=3, alpha=0.35,
                       color=COLORS[b], edgecolors="none", label=f"{b} reads", zorder=2,
                       rasterized=True)
        ax.set_title(REPLICATES[t], color=INK, fontsize=12)
        ax.set_xlim(LO, 1.0)
        ax.set_ylim(LO, 1.0)
        ax.set_xticks([0.7, 0.8, 0.9, 1.0])
        ax.set_aspect("equal")
        ax.set_xlabel("Mean member identity to MN073106.1", color=INK)
        ax.grid(color=GRID, lw=0.6, zorder=0)
        ax.tick_params(colors=INK2)
        for sp in ax.spines.values():
            sp.set_color("#8c8c8c")
    axes[0].set_ylabel("Consensus identity to MN073106.1", color=INK)
    leg = axes[-1].legend(loc="lower right", markerscale=5, frameon=True, title="Cluster size",
                          fontsize=9, title_fontsize=9)
    leg.get_frame().set_edgecolor(GRID)
    for h in leg.legend_handles:
        h.set_alpha(1)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}.{ext}", dpi=300, facecolor="white")
    print(f"sampled {len(s):,} clusters; {hidden} sampled points lie below {LO} and are not shown")
    print(f"wrote {out}.png and {out}.pdf")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--per-cluster-dir", default="results/consensus_vs_members")
    ap.add_argument("--out", required=True, help="output prefix, e.g. <Overleaf clone>/figures/serum_consensus_vs_members")
    ap.add_argument("--per-bin", type=int, default=5000, help="clusters sampled per size class and replicate")
    ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args()
    df = load(a.per_cluster_dir)
    summarize(df)
    plot(sample(df, a.per_bin, a.seed), a.out)


if __name__ == "__main__":
    main()
