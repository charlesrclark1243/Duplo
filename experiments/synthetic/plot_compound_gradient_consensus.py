#!/usr/bin/env python3
"""Compound figure (3 x 3): rows 1-2 = pairwise classification F1 across the similarity subsets
(complete reference / source genomes removed), row 3 = consensus identity vs mean member identity.
Columns are the three sequencing accuracies in every row. Reuses the styling of plot_gradient_simple.py
--facet and the data of consensus_accuracy_v3.py (per_cluster.tsv).

Usage: plot_compound_gradient_consensus.py --scores gradient_scores_moderate_with_srcremoved.tsv \
           --per-cluster per_cluster.tsv --out prefix

The paper draws two panels separately, from experiments/synthetic (--panel B = main-text Figure 4,
--panel A = Supplementary Figure S2):
  main-text Figure 4, the consensus row:
  plot_compound_gradient_consensus.py --panel B --per-cluster ../../results/consensus_accuracy_v2_crop0/per_cluster.tsv \
      --out <clone>/figures/consensus_accuracy
  Supplementary Figure S2, the similarity subsets, from the duplicate-classification rescoring with the
  TELSVirus loader fix (slurm/synthetic/rescore_tls.sh, dupclass_gradient.sh), D=results/heldout/s2026/dupclass:
  plot_compound_gradient_consensus.py --panel A --scores $D/gradient/gradient_scores_moderate_crop0_dup.tsv \
      $D/gradient_ext/gradient_scores_moderate_crop0_dup.tsv $D/gradient/gradient_scores_srcremoved_dup_relabeled.tsv \
      $D/gradient_ext/gradient_scores_srcremoved_dup_relabeled.tsv --out <clone>/figures/similarity_subsets_pairwise
The *_relabeled files are gradient_scores_srcremoved_dup.tsv with its tool names changed from
"X (viral+host)" to "X (sources removed)", which they are; unrelabeled, load() would average them into
the complete-reference curves.
"""
import argparse
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from plot_gradient_grids import load, curve, ACCS, ACCLAB
from plot_gradient_simple import (INK, INK2, GRID, FACET_REF, FACET_COORD, COORD_RED, ROWS, MS_SCALE)

SUF = {"acc090": "0.9", "acc095": "0.95", "acc099": "0.99"}   # dataset-name suffixes (the paper does not call them "accuracy")
SIZE_BINS = ["2", "3-5", "6-20", ">20"]
SIZE_LAB = {"2": "2 reads", "3-5": "3-5 reads", "6-20": "6-20 reads", ">20": ">20 reads"}
SIZE_COL = dict(zip(SIZE_BINS, ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]))


def panel_letter(ax, letter):
    ax.text(-0.30, 1.12, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", color=INK,
            va="bottom", ha="left")


def draw_gradient(axes, data, sm):
    lw, ms, ring = 1.5, 4.8, 0.9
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
                (h,) = ax.plot(xs, ys, color=col, lw=lw, marker=mk, ms=ms * MS_SCALE.get(mk, 1),
                               markeredgecolor="white", markeredgewidth=ring, zorder=3)
                handles.setdefault(tool, h)
            band_done = False
            for k, (pre, mk, lab) in enumerate(FACET_COORD):
                xs, ys, sd = curve(data["moderate"]["pair"][acc][pre + sfx]["f1"], xof)
                if not len(xs):
                    continue
                if not band_done:
                    ax.fill_between(xs, ys - sd, ys + sd, color=COORD_RED, alpha=0.12, lw=0)
                    band_done = True
                ax.plot(xs, ys, color=COORD_RED, lw=lw, zorder=2)
                (h,) = ax.plot(xs, ys, ls="none", color=COORD_RED, marker=mk, ms=ms * MS_SCALE.get(mk, 1),
                               markeredgecolor="white", markeredgewidth=ring, markevery=(k, 3), zorder=4)
                handles.setdefault(lab, h)
            if ri == 0:
                ax.set_title(f"enrich-viral-1-{SUF[acc]}", fontsize=8.5, color=INK)   # the similarity subsets are drawn from enrich-viral-1
            if ri == 1:
                ax.set_xlabel("Mean pairwise fragment identity", fontsize=7.3)
            if ci == 0:
                ax.set_ylabel(f"{rowlab}\nPairwise classification $F_1$-score")
            ax.set_xlim(0.33, 1.0)
            ax.set_ylim(-0.02, 1.02)
            ax.grid(color=GRID, lw=0.6)
            ax.spines[["top", "right"]].set_visible(False)
    order = [("Duplo", "Duplo"), ("TLS", "TELSVirus"), ("pbmarkdup", "pbmarkdup"),
             ("Picard MarkDuplicates", "MarkDuplicates"), ("SAMtools markdup", "markdup"),
             ("FastDup", "FastDup")]
    return [Line2D([], [], color=handles[k].get_color(), lw=lw, marker=handles[k].get_marker(),
                   ms=handles[k].get_markersize(), markeredgecolor="white", markeredgewidth=ring, label=lab)
            for k, lab in order]


def draw_consensus(axes, df):
    lo, hi = 0.7, 1.0
    # The caption of this figure states how many sampled groups fall outside the plotted range, so
    # the count is reported here, from the same `lo` that sets the axes: a copy of the threshold
    # kept anywhere else would silently disagree whenever the range is changed.
    hidden = 0
    for ci, (ax, acc) in enumerate(zip(axes, ACCS)):
        sub = df[df["accuracy"] == acc]
        hidden += ((sub["consensus_identity_fqorder"] < lo)
                   | (sub["mean_member_identity"] < lo)).sum()
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.9, ls="--", zorder=1)
        for b in SIZE_BINS:
            s = sub[sub["size_bin"] == b]
            ax.scatter(s["mean_member_identity"], s["consensus_identity_fqorder"], s=1.0, alpha=0.30,
                       color=SIZE_COL[b], edgecolors="none", rasterized=False, zorder=2)  # fully vector (journal requirement)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel("Mean read identity to fragment", fontsize=7.3)
        if ci == 0:
            ax.set_ylabel("Consensus identity to fragment")
        ax.grid(color=GRID, lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    print(f"sampled {len(df):,} groups; {hidden} sampled points lie below {lo} and are not shown")
    return [Line2D([], [], ls="none", marker="o", ms=5, color=SIZE_COL[b], label=SIZE_LAB[b]) for b in SIZE_BINS]


def fig_b_only(df, out):
    """Consensus row alone (main-text Figure 4): one panel per sequencing accuracy."""
    fig = plt.figure(figsize=(7.0, 2.85))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.13], hspace=0.55, wspace=0.16)
    axes = [fig.add_subplot(gs[0, c]) for c in range(3)]
    for c in (1, 2):
        axes[c].sharey(axes[0]); axes[c].tick_params(labelleft=False)
    hb = draw_consensus(axes, df)
    for ax, acc in zip(axes, ACCS):
        ax.set_title("\n".join(f"enrich-viral-{n}-{SUF[acc]}" for n in (1, 2, 3)), fontsize=7.5, color=INK)   # pooled over the three sets
        ax.set_aspect("equal")
    leg = fig.add_subplot(gs[1, :]); leg.axis("off")
    hb = [Line2D([], [], ls="none", label="Reads in duplicate group:")] + hb
    leg.legend(handles=hb, loc="center", ncol=5, frameon=False, fontsize=7.5, handletextpad=0.3, columnspacing=1.5)
    return fig


def fig_a_only(data, sm):
    """Similarity-subset rows alone (Supplementary Figure S2)."""
    fig = plt.figure(figsize=(7.0, 5.6))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 0.20], hspace=0.42, wspace=0.16)
    top = [[fig.add_subplot(gs[r, c]) for c in range(3)] for r in range(2)]
    for r in range(2):
        for c in range(3):
            if r:
                top[r][c].sharex(top[0][c])
            if c:
                top[r][c].sharey(top[r][0]); top[r][c].tick_params(labelleft=False)
    for c in range(3):
        top[0][c].tick_params(labelbottom=False)
    leg = fig.add_subplot(gs[2, :]); leg.axis("off")
    ha = draw_gradient(top, data, sm)
    leg.legend(handles=ha, loc="center", ncol=6, frameon=False, fontsize=7.2, handlelength=2.0, columnspacing=1.0)
    return fig


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", nargs="+", help="gradient score files (panels A)")
    ap.add_argument("--per-cluster", help="consensus per_cluster.tsv (panel B)")
    ap.add_argument("--panel", choices=["AB", "A", "B"], default="AB",
                    help="AB: the compound figure; B: consensus row alone (main-text Figure 4); "
                         "A: similarity-subset rows alone (Supplementary Figure S2)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    df = None
    if "B" in a.panel:
        df = pd.read_csv(a.per_cluster, sep="\t", comment="#",
                         usecols=["accuracy", "size_bin", "mean_member_identity", "consensus_identity_fqorder"],
                         dtype={"size_bin": str})
    if "A" in a.panel:
        data, sm = load(a.scores)
    if a.panel == "B":
        fig = fig_b_only(df, a.out)
    elif a.panel == "A":
        fig = fig_a_only(data, sm)
    else:
        fig = plt.figure(figsize=(7.0, 8.3))
        gs = fig.add_gridspec(5, 3, height_ratios=[1, 1, 0.20, 1.15, 0.22], hspace=0.42, wspace=0.16)
        top = [[fig.add_subplot(gs[r, c]) for c in range(3)] for r in range(2)]
        for r in range(2):
            for c in range(3):
                if r:
                    top[r][c].sharex(top[0][c])
                if c:
                    top[r][c].sharey(top[r][0])
                    top[r][c].tick_params(labelleft=False)
        for c in range(3):
            top[0][c].tick_params(labelbottom=False)
        leg_a = fig.add_subplot(gs[2, :]); leg_a.axis("off")
        bottom = [fig.add_subplot(gs[3, c]) for c in range(3)]
        for c in (1, 2):
            bottom[c].sharey(bottom[0]); bottom[c].tick_params(labelleft=False)
        leg_b = fig.add_subplot(gs[4, :]); leg_b.axis("off")
        ha = draw_gradient(top, data, sm)
        hb = draw_consensus(bottom, df)
        leg_a.legend(handles=ha, loc="center", ncol=6, frameon=False, fontsize=7.2, handlelength=2.0,
                     columnspacing=1.0)
        hb = [Line2D([], [], ls="none", label="Reads in duplicate group:")] + hb
        leg_b.legend(handles=hb, loc="center", ncol=5, frameon=False, fontsize=7.5, handletextpad=0.3,
                     columnspacing=1.5)
        panel_letter(top[0][0], "A")
        panel_letter(bottom[0], "B")
    for ext in ("pdf", "png", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=300, bbox_inches="tight")
        print("wrote", f"{a.out}.{ext}")


if __name__ == "__main__":
    main()
