#!/usr/bin/env python3
"""End positions of the replicate 2 bc09 PCR jackpot, to test for a trimming shift.

Preprocessing trims 13 bp past a detected head/tail barcode (24 bp), or a fixed 37 bp when no exact
barcode match is found; the two agree when the barcode sits at the very end of the read and differ
by its offset otherwise. If that offset is roughly constant, copies whose barcode was found would be
cut a fixed distance further into the insert, and the jackpot's start (or end) positions would show
a secondary peak a fixed distance from the main one. A trimming shift only shows at a read end that
aligns; the jackpot reads carry ~330 bp of soft-clipped non-PRRSV sequence at one end, so the clip
lengths on each side are reported too.

Reads: primary alignments to MN073106.1 whose start lies within --halfwin of --start AND whose end
lies within --halfwin of --end (wider than the +-5 bp family definition, so shifted copies are kept).
Writes, under --out:
  hist.tsv      strand, which (start|end), position, reads
  summary.txt   mode positions, share at the mode and within +-5 bp, soft-clip medians per side,
                and the share of split fragments (_A/_B names) among these reads and among all others
  hist.png      the four histograms (start/end x strand), log count axis

  minimap2 -ax map-ont --secondary=no MN073106.1.fna bc09_trimmed.fastq.gz | jackpot_ends.py --out DIR
"""
import argparse
import os
import re
import statistics
import sys
from collections import Counter

import pysam

SPLIT = re.compile(r"_[AB](_|$)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sam", default="-")
    ap.add_argument("--start", type=int, default=14777, help="1-based family start")
    ap.add_argument("--end", type=int, default=15029, help="1-based family end")
    ap.add_argument("--halfwin", type=int, default=60)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    hist = {(s, w): Counter() for s in "+-" for w in ("start", "end")}
    clip_left, clip_right = {"+": [], "-": []}, {"+": [], "-": []}
    n_jack = n_jack_split = n_other = n_other_split = 0
    with pysam.AlignmentFile(a.sam, "r") as sam:
        for r in sam:
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            st, en = r.reference_start + 1, r.reference_end  # 1-based inclusive
            split = bool(SPLIT.search(r.query_name))
            if abs(st - a.start) <= a.halfwin and abs(en - a.end) <= a.halfwin:
                s = "-" if r.is_reverse else "+"
                hist[(s, "start")][st] += 1
                hist[(s, "end")][en] += 1
                c = r.cigartuples
                clip_left[s].append(c[0][1] if c[0][0] == 4 else 0)
                clip_right[s].append(c[-1][1] if c[-1][0] == 4 else 0)
                n_jack += 1
                n_jack_split += split
            else:
                n_other += 1
                n_other_split += split

    with open(os.path.join(a.out, "hist.tsv"), "w") as o:
        o.write("strand\twhich\tposition\treads\n")
        for (s, w), h in hist.items():
            for p in sorted(h):
                o.write(f"{s}\t{w}\t{p}\t{h[p]}\n")

    lines = [f"reads with start within {a.halfwin} bp of {a.start} and end within {a.halfwin} bp of {a.end}: {n_jack}",
             f"split fragments (_A/_B) among them: {n_jack_split} ({n_jack_split / max(n_jack, 1):.1%}); "
             f"among all other aligned reads: {n_other_split} of {n_other} ({n_other_split / max(n_other, 1):.1%})"]
    for s in "+-":
        tot = sum(hist[(s, 'start')].values())
        if not tot:
            continue
        lines.append(f"strand {s}: {tot} reads; soft clip on reference-left side median "
                     f"{statistics.median(clip_left[s])} bp, reference-right side median {statistics.median(clip_right[s])} bp")
        for w in ("start", "end"):
            h = hist[(s, w)]
            mode, m = h.most_common(1)[0]
            near = sum(v for p, v in h.items() if abs(p - mode) <= 5)
            top = ", ".join(f"{p}:{v}" for p, v in h.most_common(6))
            lines.append(f"  {w}: mode {mode} holds {m / tot:.1%}; within 5 bp of mode {near / tot:.1%}; "
                         f"beyond 5 bp {1 - near / tot:.1%}; top positions {top}")
    open(os.path.join(a.out, "summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 6), sharey=True)
    for i, s in enumerate("+-"):
        for j, (w, c) in enumerate((("start", a.start), ("end", a.end))):
            ax = axes[i][j]
            h = hist[(s, w)]
            xs = range(c - a.halfwin, c + a.halfwin + 1)
            ax.bar(list(xs), [h.get(x, 0) for x in xs], width=1.0, color="#1f77b4")
            ax.set_yscale("symlog", linthresh=1)
            ax.set_title(f"strand {s}, alignment {w}")
            ax.set_xlabel("Position on MN073106.1")
            ax.grid(True, alpha=0.3)
        axes[i][0].set_ylabel("Reads")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "hist.png"), dpi=150)


if __name__ == "__main__":
    sys.exit(main())
