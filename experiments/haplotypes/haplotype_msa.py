#!/usr/bin/env python3
"""Look at the haplotypes RVHaplo reconstructed after a tool, one sample at a time
(user, 2026-10-28: Duplo's haplotype quality).

For each sample, the haplotypes of rvhaplo_haplotypes.fasta (<dir>/<arm>_<point>/runs/<reference>/, RVHaplo
on one reference) are ranked by RVHaplo's abundance and the first min(N, --max-haplotypes) are aligned
with MAFFT. RVHaplo's haplotypes are local, each covering part of the genome, so they are added as
fragments to the reference (mafft --addfragments --keeplength): the reference is the frame of the
alignment, every column is a reference position, and bases a haplotype inserts relative to the
reference are left out. Two pictures per sample, colored by base as the pipeline's old MSA
visualization (workflow/scripts/visualize_msa.py, removed in f680243):
  <point>_msa_full.png      every column of --window (default the whole reference); white where a
                            haplotype does not reach
  <point>_msa_variable.png  only the columns at which the shown haplotypes do not all agree (gaps and
                            uncovered positions ignored), labeled by base when there are at most 100
The reference is the top row, separated by a dashed line, unless --no-reference. Rows are the
haplotypes in order of their start on the reference (--order start) or of RVHaplo's abundance
(--order abundance), labeled with RVHaplo's abundance, and with --right-labels also abundance and depth
at the right as in the PAstV4 figure.

Serum (default): RVHaplo on MN073106.1, results/haplotypes_fixedref/<arm>_<rep>_<bc>/.
PAstV4 of oral fluid sample SRR28475878 (user, 2026-10-28: rebuilds the "Intra-sample haplotype diversity
of PAstV4" figure, made from June_03_2023_SHIC_Plate3_2_barcode03 = SRA jun032023_shic_bc03; ORF1b of
MK460231.1 is 2,601-4,112, the figure shows 2,631-4,105; slurm job Jobs/pastv4_haplotypes.sh):
  haplotype_msa.py --dir results/haplotypes_pastv4 --arm duplo --points SRR28475878 \
      --ref resources/MK460231.1.fna --window 2631-4105 --order abundance --no-reference --right-labels \
      --palette figure --title "Intra-sample haplotype diversity of PAstV4" \
      --xlabel "Alignment position (ORF1b, MK460231.1)" --out results/haplotypes_pastv4/haplotype_msa

Needs mafft on PATH (module load mafft). Outputs in --out/<arm>_<point>/: selected.fasta, msa.fasta,
the two pictures, and a line per sample in --out/summary.tsv (haplotypes, shown, columns that vary).

  haplotype_msa.py [--arm duplo] [--points apr03_bc01,...] [--max-haplotypes 25] [--ref FASTA]
                   [--window START-END] [--order start|abundance] [--palette old|figure]
                   [--dir results/haplotypes_fixedref] [--out results/haplotypes_fixedref/haplotype_msa]
"""
import argparse
import csv
import re
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
PALETTES = {
    # The old visualization's palette: A red, T teal, G blue, C green, N gray, gap white.
    "old": {"A": "#FF6B6B", "T": "#4ECDC4", "G": "#45B7D1", "C": "#96CEB4", "N": "#DDD3D3", "-": "#FFFFFF"},
    # Close to the PAstV4 figure's: A salmon, C light teal, G dark slate, T yellow.
    "figure": {"A": "#E8716F", "T": "#F5D76E", "G": "#2E4A57", "C": "#7FCDC4", "N": "#DDD3D3", "-": "#FFFFFF"},
}
ORDER = ["-", "A", "C", "G", "T", "N"]
CODE = {b: i for i, b in enumerate(ORDER)}


def fasta(path):
    out, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line.upper())
    return {k: "".join(v) for k, v in out.items()}


def field(name, key):
    m = re.search(rf"{key}_([0-9.eE+-]+)", name)
    return float(m.group(1)) if m else 0.0


def abundance(name):
    return field(name, "abundance")


def draw(rows, labels, path, title, palette, letters=False, xticks=None, x0=0, ref_row=True, right=None,
         xlabel=None, legend_below=False, end_ticks=False):
    cmap = ListedColormap([palette[b] for b in ORDER])
    mat = np.array([[CODE.get(b, CODE["N"]) for b in r] for r in rows])
    h = max(2.5, 0.28 * len(rows) + 1.2) + (0.6 if legend_below else 0)
    w = 16 if not letters else max(6, 0.22 * mat.shape[1] + 3)
    fig, ax = plt.subplots(figsize=(w, h))
    extent = None if xticks is not None else (x0 + 0.5, x0 + mat.shape[1] + 0.5, len(rows) - 0.5, -0.5)
    ax.imshow(mat, cmap=cmap, vmin=0, vmax=len(ORDER) - 1, aspect="auto", interpolation="nearest", extent=extent)
    if letters:
        for i, r in enumerate(rows):
            for j, b in enumerate(r):
                if b != "-":
                    ax.text(j, i, b, ha="center", va="center", fontsize=6, fontweight="bold")
    if ref_row:
        ax.axhline(0.5, color="black", lw=1.0, ls="--")
    else:
        for i in range(len(rows) - 1):
            ax.axhline(i + 0.5, color="white", lw=2.0)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=6 if ref_row else 8)
    if right:
        ax2 = ax.twinx()
        ax2.set_ylim(ax.get_ylim())
        ax2.set_yticks(range(len(right)))
        ax2.set_yticklabels(right, fontsize=7)
        ax2.tick_params(length=0)
    if xticks is not None:
        step = max(1, len(xticks) // 20)
        ax.set_xticks(range(0, len(xticks), step))
        ax.set_xticklabels([xticks[k] + 1 for k in range(0, len(xticks), step)], rotation=90, fontsize=6)
        ax.set_xlabel(f"{xlabel or 'Position on the reference'} (variable columns only)")
    else:
        if end_ticks:
            # A window's first and last positions, and eight evenly spaced between (as the PAstV4 figure).
            ax.set_xticks(np.linspace(x0 + 1, x0 + mat.shape[1], 10).round().astype(int))
        ax.set_xlabel(xlabel or "Position on the reference")
    ax.set_title(title, fontsize=9 if ref_row else 11, loc="center" if ref_row else "left")
    handles = [Patch(facecolor=palette[b], edgecolor="black", lw=0.3,
                     label=("Gap / not covered" if b == "-" else b)) for b in ["A", "C", "G", "T", "N", "-"]]
    if legend_below:
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.65 / max(0.5, h - 1.6)), ncol=6, fontsize=8,
                  frameon=False, title="Nucleotide", title_fontproperties={"weight": "bold", "size": 8})
    else:
        ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.06 if right else 1.0, 0.5),
                  fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def one(arm, point, a, writer):
    ref = fasta(a.ref)
    ref_name = next(iter(ref))
    fa = Path(a.dir) / f"{arm}_{point}" / "runs" / ref_name / "rvhaplo_haplotypes.fasta"
    haps = fasta(fa) if fa.exists() else {}
    if not haps:
        writer.writerow(dict(arm=arm, point=point, haplotypes=0, shown=0, variable_columns=""))
        return
    keep = sorted(haps, key=abundance, reverse=True)[:a.max_haplotypes]
    od = Path(a.out) / f"{arm}_{point}"
    od.mkdir(parents=True, exist_ok=True)
    sel = od / "selected.fasta"
    with open(sel, "w") as f:
        for n in keep:
            f.write(f">{n}\n{haps[n]}\n")
    res = subprocess.run(["mafft", "--quiet", "--thread", str(a.threads), "--addfragments", str(sel),
                          "--keeplength", str(a.ref)], capture_output=True, text=True, check=True)
    (od / "msa.fasta").write_text(res.stdout)
    msa = fasta(od / "msa.fasta")
    ref_row = msa.pop(ref_name)
    s, e = (int(x) for x in a.window.split("-")) if a.window else (1, len(ref_row))
    s -= 1
    # Haplotypes reaching the window, by start on the reference or by abundance.
    # A haplotype ending a base or two inside the window would be an empty row (user, 2026-11-01).
    names = [n for n in msa if sum(b != "-" for b in msa[n][s:e]) >= a.min_window_bases]
    start = {n: next((i for i, b in enumerate(msa[n]) if b != "-"), len(msa[n])) for n in names}
    names.sort(key=(lambda n: start[n]) if a.order == "start" else (lambda n: -abundance(n)))
    palette = PALETTES[a.palette]
    if a.no_reference:
        rows = [msa[n][s:e] for n in names]
        labels = [f"Haplotype {n.split('_')[1]}" for n in names]   # RVHaplo's own numbers, as the PAstV4 figure
    else:
        rows = [ref_row[s:e]] + [msa[n][s:e] for n in names]
        labels = [ref_name] + [f"hap {i + 1} ({abundance(n):.3f})" for i, n in enumerate(names)]
    right = None
    if a.right_labels:
        right = ([""] if not a.no_reference else []) + \
                [f"{100 * abundance(n):.1f}% · {field(n, 'depth'):.1f}" for n in names]
    title = a.title or f"{arm} {point}: {len(keep)} of {len(haps)} haplotypes, MAFFT on {ref_name}"
    if not rows:   # no haplotype reaches the window (and no reference row): say so instead of an empty matrix
        fig, ax = plt.subplots(figsize=(16, 2.0))
        ax.text(0.5, 0.5, f"None of the {len(haps)} haplotypes reaches positions {s + 1:,}-{e:,}",
                ha="center", va="center", transform=ax.transAxes, fontsize=10)
        ax.set_xlim(s + 0.5, e + 0.5)
        ax.set_xticks(np.linspace(s + 1, e, 10).round().astype(int))
        ax.set_yticks([])
        ax.set_xlabel(a.xlabel or f"Position on {ref_name}")
        ax.set_title(title, fontsize=11, loc="left")
        fig.tight_layout()
        fig.savefig(od / f"{point}_msa_full.png", dpi=200)
        plt.close(fig)
        (od / f"{point}_msa_variable.png").unlink(missing_ok=True)
        writer.writerow(dict(arm=arm, point=point, haplotypes=len(haps), shown=0, variable_columns=0))
        return
    draw(rows, labels, od / f"{point}_msa_full.png", title, palette, x0=s, ref_row=not a.no_reference,
         right=right, xlabel=a.xlabel or f"Position on {ref_name}", legend_below=a.no_reference,
         end_ticks=bool(a.window))
    var = [j for j in range(s, e)
           if len({msa[n][j] for n in names if msa[n][j] in "ACGT"}) > 1]
    if var:
        full = ([ref_row] if not a.no_reference else []) + [msa[n] for n in names]
        vrows = [''.join(r[j] for j in var) for r in full]
        draw(vrows, labels, od / f"{point}_msa_variable.png",
             f"{title}: {len(var)} columns at which the haplotypes differ", palette, letters=len(var) <= 100,
             xticks=var, ref_row=not a.no_reference, right=right, xlabel=a.xlabel or f"Position on {ref_name}")
    writer.writerow(dict(arm=arm, point=point, haplotypes=len(haps), shown=len(names), variable_columns=len(var)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm", default="duplo")
    ap.add_argument("--points", help="comma-separated sample names (<replicate>_<dilution> for the serum); "
                                     "default every sample of the arm in --dir")
    ap.add_argument("--max-haplotypes", type=int, default=25)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--ref", default=str(REPO / "resources/MN073106.1.fna"))
    ap.add_argument("--window", help="START-END, 1-based on the reference; default the whole reference")
    ap.add_argument("--order", choices=["start", "abundance"], default="start")
    ap.add_argument("--min-window-bases", type=int, default=1,
                    help="show a haplotype only if it has at least this many bases in --window")
    ap.add_argument("--palette", choices=list(PALETTES), default="old")
    ap.add_argument("--no-reference", action="store_true", help="leave the reference row out")
    ap.add_argument("--right-labels", action="store_true", help="abundance and RVHaplo depth at the right")
    ap.add_argument("--title")
    ap.add_argument("--xlabel")
    ap.add_argument("--dir", default=str(REPO / "results/haplotypes_fixedref"))
    ap.add_argument("--out", default=str(REPO / "results/haplotypes_fixedref/haplotype_msa"))
    a = ap.parse_args()
    # Serum points (apr03_bc01) or SRA runs; not the other arms sharing the prefix (picard_sub_...).
    pts = a.points.split(",") if a.points else sorted(
        p.name[len(a.arm) + 1:] for p in Path(a.dir).glob(f"{a.arm}_*")
        if re.fullmatch(r"[a-z]{3}\d{2}_bc\d{2}|SRR\d+", p.name[len(a.arm) + 1:]) and (p / "runs").is_dir())
    Path(a.out).mkdir(parents=True, exist_ok=True)
    with open(Path(a.out) / "summary.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["arm", "point", "haplotypes", "shown", "variable_columns"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        for p in pts:
            one(a.arm, p, a, w)
            print(a.arm, p, flush=True)


if __name__ == "__main__":
    main()
