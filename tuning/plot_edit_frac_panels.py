#!/usr/bin/env python3
"""Grid of pooled edit-fraction histograms, one panel per tuning run (similarity_distribution.py
output directory), for the supplementary figure on how delta reads off other libraries.

    python3 tuning/plot_edit_frac_panels.py --mark 0.175 --out results/tuning/edit_frac_panels \
        results/tuning/serum_apr03_bc05 ... results/tuning/oral_SRR28475956

Each panel is the histogram of edit distance / longer read over all pairs within the edit cap,
pooled over rounds, on a log axis, with the delta in use marked; pairs above the cap (NA) are
counted in the panel title. pairs.tsv is streamed, so its size does not matter.
"""
import argparse
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def label(d):
    name = os.path.basename(os.path.normpath(d))
    if name.startswith("serum_"):
        _, s, bc = name.split("_")
        rep = {"apr03": 1, "apr07": 2, "apr15": 3}.get(s, s)
        return f"dilutions-{rep}-{int(bc[2:])}"          # dataset names (2026-12-05)
    acc = name.split("_", 1)[1]
    import glob as _g
    order = sorted(os.path.basename(p).replace("_trimmed.fastq.gz", "")
                   for p in _g.glob("results/oral_samples/*_trimmed.fastq.gz"))
    return f"oral-fluids-{order.index(acc) + 1}" if acc in order else f"Oral fluid, {acc}"


def histogram(path, edges):
    counts = np.zeros(len(edges) - 1)
    above, buf = 0, []
    with open(path) as fh:
        next(fh)
        for line in fh:
            e = line.rstrip("\n").rsplit("\t", 1)[1]
            if e == "NA":
                above += 1
                continue
            buf.append(float(e))
            if len(buf) >= 1_000_000:
                counts += np.histogram(buf, edges)[0]
                buf = []
    if buf:
        counts += np.histogram(buf, edges)[0]
    return counts, above


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dirs", nargs="+")
    ap.add_argument("--mark", type=float, default=0.175)
    ap.add_argument("--cap", type=float, default=0.50)
    ap.add_argument("--out", required=True, help="output prefix (.png and .pdf written)")
    a = ap.parse_args()

    edges = np.linspace(0, a.cap, 101)
    ncol = 3
    nrow = math.ceil(len(a.dirs) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(11, 2.9 * nrow), sharex=True, squeeze=False)
    for ax, d in zip(axes.flat, a.dirs):
        counts, above = histogram(os.path.join(d, "pairs.tsv"), edges)
        ax.stairs(counts, edges, fill=True, color="#4c72b0", alpha=0.8)
        ax.set_yscale("symlog", linthresh=1)
        ax.axvline(a.mark, color="#c44e52", ls="--", lw=1)
        ax.set_title(f"{label(d)}\n({above:,} pairs above {a.cap:g} not shown)", fontsize=9)
        ax.grid(alpha=0.3)
    for ax in axes.flat[len(a.dirs):]:
        ax.axis("off")
    for ax in axes[-1]:
        ax.set_xlabel("edit distance / longer read")
    for ax in axes[:, 0]:
        ax.set_ylabel("pairs")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=200)


if __name__ == "__main__":
    main()
