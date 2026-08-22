#!/usr/bin/env python3
"""
Full pairwise ANI over ALL founders (unbounded edlib, path/exact ANI).

Goal 1: the ANI *distribution* -> a histogram over every one of the C(N,2) pairs.
Goal 2: the dissimilar tail -> the smallest-ANI pairs (bounded), enough to pick
        mutually-dissimilar founders. The billions of pairs are never stored.

ANI = matches / (matches + mismatches) from edlib's extended CIGAR (as in D2C).

MEMORY NOTE: edlib's path-mode align() leaks ~1 KB per call, so over billions of
calls it exhausts RAM. We defend against it by splitting the work into small
bounded tasks and running the pool with maxtasksperchild=1 -- each worker does one
~TARGET-alignment task, returns, then is KILLED and respawned, so the OS reclaims
the leaked memory continuously. Peak RSS stays flat (~2-3 GB) for any run length.

Outputs:
  <prefix>_hist.png / _hist.tsv       the ANI distribution
  <prefix>_lowest_pairs.tsv           the KEEP lowest-ANI pairs, ascending

Usage:
  python3 founder_ani.py --founders .../founders.fa --founder-tsv .../founders.tsv \
      --procs 8 --bins 200 --keep-lowest 200000 --out-prefix founder_ani
"""
import argparse, heapq, sys, time
from math import comb
import numpy as np
import edlib
from multiprocessing import Pool

IDS, SEQS, FTYPE = [], [], []
NBINS = 200
CAP_TASK = 2000          # smallest pairs each task returns


def _ani(a, b):
    r = edlib.align(a, b, task="path", mode="NW")   # unbounded; LEAKS ~1KB/call
    cig = r["cigar"] or ""
    m = mm = num = 0
    for ch in cig:
        o = ord(ch)
        if 48 <= o <= 57:
            num = num * 10 + (o - 48)
        else:
            if ch == "=": m += num
            elif ch == "X": mm += num
            num = 0
    return m / (m + mm) if (m + mm) else 0.0


def work_block(rows):
    """One bounded task: a set of rows. Worker dies after this (maxtasksperchild=1)."""
    n = len(SEQS)
    hist = np.zeros(NBINS, dtype=np.int64)
    heap = []                              # max-heap via (-ani,i,j); smallest CAP_TASK
    for i in rows:
        a = SEQS[i]
        for j in range(i + 1, n):
            v = _ani(a, SEQS[j])
            bi = int(v * NBINS)
            if bi >= NBINS: bi = NBINS - 1
            hist[bi] += 1
            if len(heap) < CAP_TASK:
                heapq.heappush(heap, (-v, i, j))
            elif v < -heap[0][0]:
                heapq.heapreplace(heap, (-v, i, j))
    return hist, [(-nv, i, j) for (nv, i, j) in heap]


def make_blocks(n, target):
    """Group rows so each block holds ~target alignments (row i has n-1-i pairs)."""
    blocks, cur, cnt = [], [], 0
    for i in range(n - 1):
        cur.append(i); cnt += (n - 1 - i)
        if cnt >= target:
            blocks.append(cur); cur, cnt = [], 0
    if cur:
        blocks.append(cur)
    return blocks


def load(fa, tsv):
    ids, seqs, buf, cur = [], [], [], None
    with open(fa) as fh:
        for ln in fh:
            if ln[0] == ">":
                if cur is not None: seqs.append("".join(buf))
                cur = ln[1:].split()[0]; ids.append(cur); buf = []
            else:
                buf.append(ln.strip())
        if cur is not None: seqs.append("".join(buf))
    ft = {}
    with open(tsv) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        fi, ti = hdr.index("founder_id"), hdr.index("ftype")
        for line in fh:
            c = line.rstrip("\n").split("\t"); ft[c[fi]] = c[ti]
    return ids, seqs, [ft.get(x, "?") for x in ids]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--founders", required=True)
    ap.add_argument("--founder-tsv", required=True)
    ap.add_argument("--procs", type=int, default=8,
                    help="worker processes = cores used (keep below nproc, e.g. 8)")
    ap.add_argument("--bins", type=int, default=200)
    ap.add_argument("--keep-lowest", type=int, default=200_000,
                    help="how many lowest-ANI pairs to retain (parent-side, bounded)")
    ap.add_argument("--target-aligns", type=int, default=300_000,
                    help="alignments per task; caps per-worker leak before respawn")
    ap.add_argument("--out-prefix", default="founder_ani")
    args = ap.parse_args()

    global IDS, SEQS, FTYPE, NBINS
    IDS, SEQS, FTYPE = load(args.founders, args.founder_tsv)
    NBINS = args.bins
    n = len(SEQS)
    total = comb(n, 2)
    blocks = make_blocks(n, args.target_aligns)
    print(f"{n} founders -> {total:,} pairs | {len(blocks):,} tasks "
          f"(~{args.target_aligns:,} aligns each) | procs={args.procs} | "
          f"keep-lowest={args.keep_lowest:,}", file=sys.stderr, flush=True)
    print("edlib path-mode leaks ~1KB/call -> using maxtasksperchild=1 to recycle "
          "workers; peak RSS stays flat.", file=sys.stderr, flush=True)

    hist = np.zeros(NBINS, dtype=np.int64)
    gheap = []                             # global max-heap of smallest keep-lowest
    KEEP = args.keep_lowest
    t0 = time.time(); done = 0
    # maxtasksperchild=1: each worker is killed+respawned after one task -> leaked
    # edlib memory is reclaimed every ~target_aligns alignments.
    with Pool(args.procs, maxtasksperchild=1) as pool:
        for h, low in pool.imap_unordered(work_block, blocks):
            hist += h
            for v, i, j in low:
                if len(gheap) < KEEP:
                    heapq.heappush(gheap, (-v, i, j))
                elif v < -gheap[0][0]:
                    heapq.heapreplace(gheap, (-v, i, j))
            done += 1
            if done % 50 == 0 or done == len(blocks):
                el = time.time() - t0
                frac = done / len(blocks)
                print(f"  {done}/{len(blocks)} tasks ({frac*100:4.1f}%)  "
                      f"{el/60:5.1f} min  ETA ~{el/frac/3600:4.2f} h", file=sys.stderr, flush=True)
    print(f"done in {(time.time()-t0)/3600:.2f} h", file=sys.stderr, flush=True)

    # ---- histogram ----
    edges = np.linspace(0.0, 1.0, NBINS + 1)
    with open(f"{args.out_prefix}_hist.tsv", "w") as f:
        f.write("bin_left\tcount\n")
        for k in range(NBINS):
            f.write(f"{edges[k]:.4f}\t{int(hist[k])}\n")
    cum = np.cumsum(hist[::-1])[::-1]
    for thr in (0.90, 0.95, 0.99):
        b = int(thr * NBINS)
        print(f"  pairs ANI>={thr}: {int(cum[b]):,}  ({cum[b]/total*100:.2f}%)", file=sys.stderr)

    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    centers = (edges[:-1] + edges[1:]) / 2
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(centers, hist, width=1.0 / NBINS * 0.95, color="#2b6a8f")
    ax.set_xlabel("founder–founder ANI  (matches / (matches+mismatches))")
    ax.set_ylabel("number of founder pairs")
    ax.set_title(f"Founder pairwise ANI distribution (n={n:,}, all {total:,} pairs)")
    ax.set_xlim(0, 1)
    fig.tight_layout(); fig.savefig(f"{args.out_prefix}_hist.png", dpi=150)

    # ---- lowest-ANI pairs, ascending ----
    lowest = sorted(((-nv, i, j) for (nv, i, j) in gheap), key=lambda t: t[0])
    with open(f"{args.out_prefix}_lowest_pairs.tsv", "w") as f:
        f.write("founder_a\tftype_a\tfounder_b\tftype_b\tani\n")
        for v, i, j in lowest:
            f.write(f"{IDS[i]}\t{FTYPE[i]}\t{IDS[j]}\t{FTYPE[j]}\t{v:.4f}\n")
    print(f"wrote {args.out_prefix}_hist.png / _hist.tsv / _lowest_pairs.tsv "
          f"({len(lowest):,} pairs)", file=sys.stderr)


if __name__ == "__main__":
    main()
