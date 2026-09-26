#!/usr/bin/env python3
"""Seeded, subsampled pairwise-similarity distributions for choosing Duplo's thresholds.

Draws --rounds independent seeded subsamples of --size reads from a FASTQ, and for every read
pair in each subsample computes the two quantities Duplo thresholds on, exactly as Duplo does:

  jaccard    dashing2 FullSetSketch Jaccard   (dashing2 sketch --parse-by-seq --full --seed 42
             -k 15 -S 1024; the seq_jaccard_threshold candidate filter)
  edit_frac  edlib global (NW) edit distance / length of the longer read   (seq_edit_frac)

Duplo only ever compares reads inside the same length bin, so by default only pairs whose
lengths differ by at most --length-tol (as a fraction of the longer read) are kept; pass
--length-tol 0 to keep every pair.

Output (in --outdir):
  pairs.tsv                 one row per pair: round, read ids, lengths, jaccard, edit_frac
                            (edit_frac is NA when it exceeds --edit-cap)
  summary.txt               per-round and pooled percentiles, and valley estimates
  similarity_distribution.{pdf,png}
                            pooled histograms of jaccard and edit_frac (shaded: per-round
                            min..max), plus the jaccard-vs-edit_frac joint density

With no ground truth, the pair distribution is a mixture: reads of the SAME molecule (high
jaccard, low edit_frac) and unrelated reads (low jaccard, high edit_frac). When the mixture is
bimodal, the valley between the modes is a reasonable threshold; the lower tail of edit_frac
also approximates twice the per-read error rate. Both are educated guesses, not optima -- see
README.md.

  python3 similarity_distribution.py reads.fq.gz --rounds 5 --size 1000 --seed 0 --outdir out/
"""
import argparse, gzip, os, random, shutil, subprocess, sys, tempfile
from multiprocessing import Pool

import numpy as np

KMER = 15          # Duplo's seq_kmer_size default
SKETCH = 1024      # Duplo's TARGET_KMERS (workflow/rules/deduplicate.smk)
D2_SEED = 42       # the seed Duplo passes to dashing2


# ---- sampling ----------------------------------------------------------------------------------
def fastq_records(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().strip(); fh.readline(); fh.readline()
            yield h[1:].split()[0], s


def reservoir_rounds(path, rounds, size, seed, min_len):
    """k independent seeded reservoir samples of `size` reads, drawn in ONE pass over the file.

    Round r uses its own RNG seeded with seed + r, so every round is reproducible on its own and
    adding rounds never changes the earlier ones.
    """
    rngs = [random.Random(seed + r) for r in range(rounds)]
    res = [[] for _ in range(rounds)]
    n = 0
    for rid, seq in fastq_records(path):
        if len(seq) < min_len:
            continue
        n += 1
        for r in range(rounds):
            if len(res[r]) < size:
                res[r].append((rid, seq))
            else:
                j = rngs[r].randrange(n)
                if j < size:
                    res[r][j] = (rid, seq)
    if n < size:
        print(f"warning: only {n} reads pass --min-len; every round is the whole file",
              file=sys.stderr)
    return res, n


# ---- dashing2 Jaccard ---------------------------------------------------------------------------
def dashing2_jaccard(reads, threads, workdir):
    """{(i, j): jaccard} for i < j, computed exactly as Duplo's similarity_cluster does."""
    fa = os.path.join(workdir, "sample.fa")
    out = os.path.join(workdir, "pairwise.tsv")
    with open(fa, "w") as f:
        for i, (_, s) in enumerate(reads):
            f.write(f">s{i}\n{s}\n")
    cmd = ["dashing2", "sketch", "--parse-by-seq", "--full", "--seed", str(D2_SEED),
           "-k", str(KMER), "-S", str(SKETCH), "-p", str(threads), "--cmpout", out, fa]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    jac = {}
    cols = None
    with open(out) as fh:
        for ln in fh:
            if ln.startswith("#Sources"):
                cols = [int(c[1:]) for c in ln.rstrip("\n").split("\t")[1:] if c]
                continue
            if ln.startswith("#") or not ln.strip():
                continue
            cells = ln.rstrip("\n").split("\t")
            i = int(cells[0].strip()[1:])      # dashing2 right-pads row labels with spaces
            for c, v in zip(cols, cells[1:]):
                if v != "-" and v and c != i:
                    jac[(min(i, c), max(i, c))] = float(v)
    return jac


# ---- edlib edit fraction ------------------------------------------------------------------------
_SEQS, _CAP = None, None


def _init(seqs, cap):
    global _SEQS, _CAP
    _SEQS, _CAP = seqs, cap


def _edit_frac(pair):
    import edlib
    i, j = pair
    a, b = _SEQS[i], _SEQS[j]
    longer = max(len(a), len(b))
    # Same early-exit budget convention as Duplo's EdlibAligner: a fraction of the longer read.
    k = max(1, int(_CAP * longer))
    d = edlib.align(a, b, mode="NW", task="distance", k=k)["editDistance"]
    return i, j, (d / longer if d >= 0 else None)


# ---- summaries ----------------------------------------------------------------------------------
PCTS = [1, 5, 10, 25, 50, 75, 90, 95, 99]


def pct_line(vals):
    if not len(vals):
        return "  (no values)"
    p = np.percentile(vals, PCTS)
    return "  " + "  ".join(f"p{q}={v:.3f}" for q, v in zip(PCTS, p))


def valley(vals, lo, hi, bins=60, overflow=0):
    """Threshold at the deepest point between the two dominant, well-separated modes, or None.

    Counts are smoothed in log space so a small duplicate mode is not swamped by a large
    unrelated-pairs mode. `overflow` pairs (edit_frac beyond the cap) are added to the last bin:
    they ARE the unrelated mode, and leaving them out makes noise inside the duplicate mode look
    like two modes. Edge bins count as peaks for the same reason. Crude by design: a starting
    point to confirm by eye on the plot.
    """
    if len(vals) + overflow < 50:
        return None
    h, edges = np.histogram(vals, bins=bins, range=(lo, hi))
    h[-1] += overflow
    y = np.convolve(np.log1p(h), np.ones(5) / 5, mode="same")
    pad = np.concatenate(([-np.inf], y, [-np.inf]))
    peaks = [i for i in range(bins) if pad[i + 1] >= pad[i] and pad[i + 1] >= pad[i + 2] and h[i] > 0]
    if len(peaks) < 2:
        return None
    # the highest peak, then the highest one at least a quarter of the range away from it
    p1 = max(peaks, key=lambda i: y[i])
    far = [i for i in peaks if abs(i - p1) >= bins // 4]
    if not far:
        return None
    p2 = max(far, key=lambda i: y[i])
    a, b = sorted((p1, p2))
    m = a + int(np.argmin(y[a:b + 1]))
    return (edges[m] + edges[m + 1]) / 2


# ---- plotting -----------------------------------------------------------------------------------
def plot(rows, rounds, cap, marks, out_prefix, title):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    jac = np.array([r[5] for r in rows])
    ef = np.array([r[6] if r[6] is not None else np.nan for r in rows])
    rnd = np.array([r[0] for r in rows])

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    def hist_panel(ax, vals, lo, hi, xlabel, mark, overflow=None):
        bins = np.linspace(lo, hi, 61)
        pooled, _ = np.histogram(vals[~np.isnan(vals)], bins=bins)
        # per-round spread, scaled to the pooled total so the band sits on the pooled bars
        per = np.array([np.histogram(vals[(rnd == r) & ~np.isnan(vals)], bins=bins)[0]
                        for r in range(rounds)]) * rounds
        centers = (bins[:-1] + bins[1:]) / 2
        ax.bar(centers, pooled, width=bins[1] - bins[0], color="#1f77b4", alpha=0.55,
               label="pooled over rounds")
        if rounds > 1:
            ax.fill_between(centers, per.min(0), per.max(0), step="mid",
                            color="#1f77b4", alpha=0.25, lw=0, label="per-round min..max")
        ax.set_yscale("symlog", linthresh=1)
        ax.set_xlabel(xlabel); ax.set_ylabel("pairs"); ax.set_xlim(lo, hi)
        if mark is not None:
            ax.axvline(mark, color="#d62728", ls="--", lw=1.2, label=f"current: {mark:g}")
        v = valley(vals[~np.isnan(vals)], lo, hi, overflow=overflow or 0)
        if v is not None:
            ax.axvline(v, color="#2ca02c", ls=":", lw=1.5, label=f"valley: {v:.3f}")
        if overflow:
            ax.plot([], [], " ", label=f"+{overflow} pairs > cap {cap:g} (not shown)")
        ax.legend(fontsize=8, loc="upper center")
        ax.grid(True, alpha=0.3)

    hist_panel(axes[0], jac, 0, 1, "dashing2 Jaccard (seq_jaccard_threshold)", marks[0])
    hist_panel(axes[1], ef, 0, cap, "edit distance / longer read (seq_edit_frac)", marks[1],
               overflow=int(np.isnan(ef).sum()))

    ok = ~np.isnan(ef)
    ax = axes[2]
    if ok.sum():
        hb = ax.hexbin(jac[ok], ef[ok], gridsize=45, extent=(0, 1, 0, cap), bins="log",
                       cmap="viridis", mincnt=1)
        fig.colorbar(hb, ax=ax, label="pairs (log)")
    if marks[0] is not None:
        ax.axvline(marks[0], color="#d62728", ls="--", lw=1)
    if marks[1] is not None:
        ax.axhline(marks[1], color="#d62728", ls="--", lw=1)
    ax.set_xlabel("dashing2 Jaccard"); ax.set_ylabel("edit distance / longer read")
    ax.set_xlim(0, 1); ax.set_ylim(0, cap)
    ax.set_title("joint (pairs within the edit cap)", fontsize=9)

    fig.suptitle(title, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    for ext in ("pdf", "png"):
        fig.savefig(f"{out_prefix}.{ext}", dpi=160)
        print(f"wrote {out_prefix}.{ext}", file=sys.stderr)
    plt.close(fig)


# ---- main ---------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fastq", help="reads (.fq / .fastq, optionally .gz)")
    ap.add_argument("--rounds", "-k", type=int, default=5, help="number of subsamples (default 5)")
    ap.add_argument("--size", "-p", type=int, default=1000, help="reads per subsample (default 1000)")
    ap.add_argument("--seed", type=int, default=0, help="round r uses seed + r (default 0)")
    ap.add_argument("--length-tol", type=float, default=0.05,
                    help="keep only pairs whose lengths differ by <= this fraction of the longer "
                         "read, as Duplo's length bins do (default 0.05; 0 = keep all pairs)")
    ap.add_argument("--edit-cap", type=float, default=0.5,
                    help="edlib early-exit budget; pairs above it are counted but not placed "
                         "(default 0.5)")
    ap.add_argument("--min-len", type=int, default=100, help="skip reads shorter than this")
    ap.add_argument("--threads", "-t", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--jaccard", type=float, default=0.10,
                    help="current seq_jaccard_threshold, marked on the plot (default 0.10)")
    ap.add_argument("--edit-frac", type=float, default=0.30,
                    help="current seq_edit_frac, marked on the plot (default 0.30)")
    ap.add_argument("--outdir", "-o", required=True)
    args = ap.parse_args()

    if shutil.which("dashing2") is None:
        raise SystemExit("dashing2 not on PATH (it ships in the duplo / duplo-bench envs)")
    try:
        import edlib  # noqa: F401
    except ImportError:
        raise SystemExit("python edlib not importable (pip/conda install edlib; duplo-bench has it)")
    os.makedirs(args.outdir, exist_ok=True)

    print(f"sampling {args.rounds} x {args.size} reads (seed {args.seed}) from {args.fastq} ...",
          file=sys.stderr)
    samples, n_total = reservoir_rounds(args.fastq, args.rounds, args.size, args.seed, args.min_len)

    rows = []            # (round, id_a, id_b, len_a, len_b, jaccard, edit_frac|None)
    per_round = []
    for r, reads in enumerate(samples):
        seqs = [s for _, s in reads]
        with tempfile.TemporaryDirectory(dir=args.outdir) as tmp:
            jac = dashing2_jaccard(reads, args.threads, tmp)
        pairs = [(i, j) for i in range(len(seqs)) for j in range(i + 1, len(seqs))
                 if args.length_tol <= 0
                 or abs(len(seqs[i]) - len(seqs[j])) <= args.length_tol * max(len(seqs[i]), len(seqs[j]))]
        with Pool(args.threads, initializer=_init, initargs=(seqs, args.edit_cap)) as pool:
            ef = pool.map(_edit_frac, pairs, chunksize=max(1, len(pairs) // (args.threads * 8) or 1))
        n_before = len(rows)
        for i, j, e in ef:
            rows.append((r, reads[i][0], reads[j][0], len(seqs[i]), len(seqs[j]),
                         jac.get((i, j), 0.0), e))
        per_round.append(rows[n_before:])
        print(f"  round {r}: {len(pairs)} pairs "
              f"({sum(1 for x in ef if x[2] is None)} above the edit cap)", file=sys.stderr)

    with open(os.path.join(args.outdir, "pairs.tsv"), "w") as fh:
        fh.write("round\tread_a\tread_b\tlen_a\tlen_b\tjaccard\tedit_frac\n")
        for r, a, b, la, lb, j, e in rows:
            fh.write(f"{r}\t{a}\t{b}\t{la}\t{lb}\t{j:.6f}\t{'NA' if e is None else f'{e:.6f}'}\n")

    lines = [f"input: {args.fastq}  ({n_total} reads >= {args.min_len} bp)",
             f"rounds={args.rounds} size={args.size} seed={args.seed} length_tol={args.length_tol} "
             f"edit_cap={args.edit_cap}  dashing2 k={KMER} S={SKETCH} seed={D2_SEED}",
             f"pairs: {len(rows)}", ""]
    for label, idx in (("jaccard", 5), ("edit_frac (within cap)", 6)):
        lines.append(f"{label}")
        for r, rr in enumerate(per_round):
            v = [x[idx] for x in rr if x[idx] is not None]
            lines.append(f" round {r}:{pct_line(v)}")
        v = [x[idx] for x in rows if x[idx] is not None]
        lines.append(f" pooled: {pct_line(v)}")
        hi = 1.0 if idx == 5 else args.edit_cap
        over = sum(1 for x in rows if x[idx] is None) if idx == 6 else 0
        vl = valley(np.array(v), 0, hi, overflow=over)
        lines.append(f" valley between modes: {vl:.3f}" if vl is not None
                     else " valley between modes: none found (not clearly bimodal)")
        lines.append("")
    summary = "\n".join(lines)
    open(os.path.join(args.outdir, "summary.txt"), "w").write(summary + "\n")
    print("\n" + summary)

    plot(rows, args.rounds, args.edit_cap, (args.jaccard, args.edit_frac),
         os.path.join(args.outdir, "similarity_distribution"),
         f"{os.path.basename(args.fastq)} — {args.rounds} rounds x {args.size} reads (seed "
         f"{args.seed}), pairs within length_tol {args.length_tol}")


if __name__ == "__main__":
    main()
