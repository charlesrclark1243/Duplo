#!/usr/bin/env python3
"""Runtime and memory of each tool against input size, from slurm/runtime/bench.sh's time.tsv files.

Two panels: wall time (hours) and peak memory (GB) against the number of input reads (log x,
linear y). Peak memory is Slurm's MaxRSS of the size's srun step (the summed resident memory of
every process of the run, sampled every second; sacct.tsv), which excludes the operating
system's file cache. The cgroup peak in time.tsv is NOT used: it counts reclaimable file cache
and so overstates what a tool needs (76.5 GB against 0.5 GB resident for TELSVirus at 2^19).
/usr/bin/time's max RSS (largest single process) is the fallback when sacct has no row.
Sizes that failed (exit != 0) are skipped.

Single-ladder design (an earlier layout, sizes 2^7 to 2^21; not in the paper):
  plot_runtime_bench.py --bench results/runtime_bench --tools duplo,telsvirus \
      --out results/runtime_bench/runtime_bench
Main-text Figure 6 (nested subsamples, seeds 2026-2028):
  plot_runtime_bench.py --bench results/runtime_bench_nested --nested \
      --tools duplo,telsvirus,picard,samtools,fastdup,pbmarkdup --max-reads 8388608 --out <clone>/figures/runtime_bench
"""
import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
# tool -> (label, color, marker, linestyle), in legend order; the same encoding as the
# gradient figure (plot_gradient_simple.py): Duplo blue circles, reference-based tools red
# (Picard squares, SAMtools triangles), TELSVirus green triangles, pbmarkdup yellow diamonds.
STYLE = {
    "duplo": ("Duplo", "#2a78d6", "o", "-"),
    "picard": ("MarkDuplicates", "#e34948", "s", "--"),
    "samtools": ("markdup", "#e34948", "^", "-."),
    "fastdup": ("FastDup", "#e34948", "p", ":"),
    "telsvirus": ("TELSVirus", "#1baf7a", "^", "-."),
    "pbmarkdup": ("pbmarkdup", "#eda100", "D", ":"),
}


UNIT = {"K": 1e3, "M": 1e6, "G": 1e9, "T": 1e12}


def sacct_maxrss(path):
    """step name (k07 ... k21) -> MaxRSS in GB, from bench.sh's sacct.tsv (KiB-style units)."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="|"):
            v = r.get("MaxRSS", "")
            if v and v[-1] in UNIT:
                out[r["JobName"]] = float(v[:-1]) * UNIT[v[-1]] * 1.024 / 1e9   # sacct K = KiB
    return out


def load(path):
    """Sizes of time.tsv, each replaced by its row in time_rerun.tsv (with sacct_rerun.tsv's
    MaxRSS) when a size was rerun, e.g. TELSVirus 2^20-2^21 after the fix to its barcode file."""
    d = os.path.dirname(path)
    rows = {}
    for tfile, sfile in (("time.tsv", "sacct.tsv"), ("time_rerun.tsv", "sacct_rerun.tsv")):
        if not os.path.exists(os.path.join(d, tfile)):
            continue
        rss = sacct_maxrss(os.path.join(d, sfile))
        with open(os.path.join(d, tfile)) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["exit"] != "0":
                    continue
                gb = rss.get(f"k{r['k']}", int(r["time_maxrss_kb"]) * 1024 / 1e9)
                rows[r["k"]] = (int(r["reads"]), float(r["wall_s"]) / 3600, gb)
    return sorted(rows.values())


def load_nested(root, tool, seeds=("s2026", "s2027", "s2028")):
    """Nested design (results/runtime_bench_nested; main-text Figure 6): s<seed>/g<group>/<tool>/time.tsv per seed.
    Returns sizes finished on every seed: [(reads, mean h, min h, max h, mean GB, min GB, max GB)]."""
    import glob
    per = {}
    for sd in seeds:
        for p in glob.glob(os.path.join(root, sd, "g*", tool, "time.tsv")):
            for reads, h, gb in load(p):
                per.setdefault(reads, {})[sd] = (h, gb)
    out = []
    for reads in sorted(per):
        v = per[reads]
        if len(v) < len(seeds):
            continue
        hs = [x[0] for x in v.values()]; gs = [x[1] for x in v.values()]
        out.append((reads, sum(hs) / len(hs), min(hs), max(hs), sum(gs) / len(gs), min(gs), max(gs)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", required=True)
    ap.add_argument("--nested", action="store_true",
                    help="--bench is the nested root: mean over the seeds, min-max band, sizes all seeds finished")
    ap.add_argument("--tools", default="duplo,telsvirus")
    ap.add_argument("--max-reads", type=int, default=0, help="leave out sizes above this many reads (--nested)")
    ap.add_argument("--out", required=True, help="output prefix (.png and .pdf)")
    a = ap.parse_args()

    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.7))
    order = [t for t in STYLE if t in a.tools.split(",")] + \
            [t for t in a.tools.split(",") if t not in STYLE]
    for tool in order:
        lab, col, mk, ls = STYLE.get(tool, (tool, INK2, "o", "-"))
        if a.nested:
            nrows = [r for r in load_nested(a.bench, tool) if not a.max_reads or r[0] <= a.max_reads]
            if not nrows:
                continue
            x = [r[0] for r in nrows]
            for ax, (i, lo, hi) in zip(axes, ((1, 2, 3), (4, 5, 6))):
                ax.fill_between(x, [r[lo] for r in nrows], [r[hi] for r in nrows], color=col, alpha=0.15, lw=0)
                ax.plot(x, [r[i] for r in nrows], color=col, marker=mk, ms=4.5, lw=2, ls=ls, label=lab,
                        markeredgecolor="white", markeredgewidth=0.6)
            rows = [(r[0], r[1], r[4]) for r in nrows]
        else:
            p = os.path.join(a.bench, tool, "time.tsv")
            if not os.path.exists(p):
                continue
            rows = load(p)
            if not rows:
                continue
            x = [r[0] for r in rows]
            for ax, y in zip(axes, ([r[1] for r in rows], [r[2] for r in rows])):
                ax.plot(x, y, color=col, marker=mk, ms=4.5, lw=2, ls=ls, label=lab,
                        markeredgecolor="white", markeredgewidth=0.6)
        print(f"{tool}: {len(rows)} sizes, largest {x[-1]:,} reads: "
              f"{rows[-1][1]:.2f} h, {rows[-1][2]:.1f} GB")
    for ax, title, ylab in zip(axes, ("Wall time", "Peak resident memory"),
                               ("Wall time (h)", "Peak resident memory (GB)")):
        ax.set_title(title, fontsize=10, color=INK)
        ax.set_xscale("log", base=2)
        ax.set_xlabel("Input reads")
        ax.set_ylabel(ylab)
        ax.set_ylim(bottom=0)
        ax.grid(color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=len(l), frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.5, 0))
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=300)
    print("wrote", a.out + ".png")


if __name__ == "__main__":
    main()
