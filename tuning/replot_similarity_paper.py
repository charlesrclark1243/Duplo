#!/usr/bin/env python3
"""Re-draw a similarity_distribution.py run (its pairs.tsv) as a paper figure: the same three
panels (Jaccard histogram, edit-fraction histogram, joint density), with descriptive axis labels
instead of config names and no file-name title. No pair is re-scored.

    python3 tuning/replot_similarity_paper.py results/tuning/serum_apr03_bc01/pairs.tsv \
        --jaccard 0.10 --edit-frac 0.175 --cap 0.50 --out results/tuning/tuning_serum_rep1_bc01
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pairs")
    ap.add_argument("--jaccard", type=float, default=0.10)
    ap.add_argument("--edit-frac", type=float, default=0.175)
    ap.add_argument("--cap", type=float, default=0.50)
    ap.add_argument("--out", required=True, help="output prefix (.png and .pdf)")
    a = ap.parse_args()

    t = pd.read_csv(a.pairs, sep="\t", usecols=["round", "jaccard", "edit_frac"],
                    na_values=["NA"], dtype={"round": np.int16, "jaccard": np.float32, "edit_frac": np.float32})
    rnd, jac, ef = t["round"].to_numpy(), t["jaccard"].to_numpy(), t["edit_frac"].to_numpy()
    rounds = int(rnd.max()) + 1

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

    def hist_panel(ax, vals, lo, hi, xlabel, mark, mark_label, overflow=None):
        bins = np.linspace(lo, hi, 61)
        ok = ~np.isnan(vals)
        pooled, _ = np.histogram(vals[ok], bins=bins)
        per = np.array([np.histogram(vals[(rnd == r) & ok], bins=bins)[0] for r in range(rounds)]) * rounds
        centers = (bins[:-1] + bins[1:]) / 2
        # one filled outline instead of 60 bars: in vector output adjacent bars leave hairline seams
        ax.stairs(pooled, bins, fill=True, color="#1f77b4", alpha=0.55, lw=0,
                  label=f"all pairs, {rounds} subsamples pooled")
        if rounds > 1:
            ax.fill_between(centers, per.min(0), per.max(0), step="mid", color="#1f77b4", alpha=0.25,
                            lw=0, label="range over subsamples")
        ax.set_yscale("symlog", linthresh=1)
        ax.set_xlabel(xlabel); ax.set_ylabel("Read pairs"); ax.set_xlim(lo, hi)
        ax.axvline(mark, color="#d62728", ls="--", lw=1.2, label=mark_label)
        if overflow:
            ax.plot([], [], " ", label=f"{overflow:,} pairs above {a.cap:g} not shown")
        ax.legend(fontsize=8, loc="upper center")
        ax.grid(True, alpha=0.3)

    hist_panel(axes[0], jac, 0, 1, "Sketch Jaccard similarity", a.jaccard,
               rf"$\varphi_{{\mathrm{{Jaccard}}}}$ = {a.jaccard:g}")
    hist_panel(axes[1], ef, 0, a.cap, "Edit distance / length of longer read", a.edit_frac,
               rf"$\delta$ = {a.edit_frac:g}", overflow=int(np.isnan(ef).sum()))
    ok = ~np.isnan(ef)
    ax = axes[2]
    hb = ax.hexbin(jac[ok], ef[ok], gridsize=45, extent=(0, 1, 0, a.cap), bins="log", cmap="viridis", mincnt=1,
                   edgecolors="face", linewidths=0.3)  # edges in the cell color close hairline seams in vector output
    cb = fig.colorbar(hb, ax=ax, label="Read pairs (log scale)")
    cb.solids.set_rasterized(False)  # matplotlib rasterizes many-level colorbars; keep the figure fully vector
    cb.solids.set_edgecolor("face")
    ax.axvline(a.jaccard, color="#d62728", ls="--", lw=1)
    ax.axhline(a.edit_frac, color="#d62728", ls="--", lw=1)
    ax.set_xlabel("Sketch Jaccard similarity"); ax.set_ylabel("Edit distance / length of longer read")
    ax.set_xlim(0, 1); ax.set_ylim(0, a.cap)
    fig.tight_layout()
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=200)


if __name__ == "__main__":
    main()
