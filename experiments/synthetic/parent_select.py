#!/usr/bin/env python3
"""
Select x founders whose pairwise similarity is all <= y (an "independent set at
ceiling y"), and extract their progeny into a reduced dataset. Sweeping x and y
across the founder-founder similarity distribution shows how each dedup tool
behaves as founder similarity changes (see sweep_founder_grid.py).

y is a CEILING (the most-similar founder pair), not a floor: no two founders may
exceed y, so near-duplicate founders (which would be correctly merged by a
sequence dedup tool yet counted as distinct families) can never enter the set.

Similarity = 1 - editDistance/max(len)  (indel-aware; edlib DISTANCE mode, no CIGAR
parsing). Sequences are uppercased and >50%-N founders are dropped on load, matching
the corrected founder_ani.cpp metric.

Selection (greedy_clique): from a seed founder, prune to its <= y neighbours, then
repeatedly add the MOST-similar qualifying founder (max sim to the current set <= y)
so the set hugs the ceiling (max pairwise ~ y) rather than drifting to trivially
dissimilar founders. Multi-seed restart; returns the largest set found (may be < x
when y is low, since few founders are mutually that dissimilar).

Standalone (one (x,y) combo):
  python3 parent_select.py --founders founders.fa --founder-tsv founders.tsv \
    --data-root .../Synth_rampsim_v2 --size-truth .../acc090/truth.tsv \
    --x 10 --y 0.449 --procs 16 --outdir .../Synth_sweep/x10_y0.449
"""
import argparse, gzip, os, sys, time, glob, random
from collections import Counter
import edlib
import numpy as np
from multiprocessing import Pool

SEQS = {}   # founder_id -> sequence (global; inherited by workers via fork)


def ani(a, b):
    """Indel-aware identity: 1 - editDistance/max(len). Takes two SEQUENCES."""
    ed = edlib.align(a, b, task="distance", mode="NW")["editDistance"]
    if ed < 0:
        return 0.0
    L = len(a) if len(a) > len(b) else len(b)
    v = 1.0 - ed / L
    return v if v > 0.0 else 0.0


def _sweep_chunk(args):
    pivot_id, chunk = args
    p = SEQS[pivot_id]
    return [(c, ani(p, SEQS[c])) for c in chunk]


def sweep(pool, pivot_id, cand, chunk=64):
    """sim(pivot, c) for every c in cand -> dict."""
    tasks = [(pivot_id, cand[i:i + chunk]) for i in range(0, len(cand), chunk)]
    out = {}
    for res in pool.map(_sweep_chunk, tasks):
        for c, a in res:
            out[c] = a
    return out


def load_founders(fa, tsv):
    """Load founders.fa into SEQS (uppercased; drop >50%-N). Return ftype map."""
    ftype = {}
    with open(tsv) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        fi, ti = hdr.index("founder_id"), hdr.index("ftype")
        for line in fh:
            c = line.rstrip("\n").split("\t")
            ftype[c[fi]] = c[ti]
    dropped = [0]

    def flush(cid, s):
        if cid is None:
            return
        s = s.upper()
        if s and s.count("N") / len(s) > 0.5:
            dropped[0] += 1
            return
        SEQS[cid] = s

    cur, buf = None, []
    with open(fa) as fh:
        for ln in fh:
            if ln and ln[0] == ">":
                flush(cur, "".join(buf))
                cur = ln[1:].split()[0]; buf = []
            else:
                buf.append(ln.strip())
        flush(cur, "".join(buf))
    print(f"loaded {len(SEQS)} founders (dropped {dropped[0]} >50%-N; uppercased)",
          file=sys.stderr)
    return ftype


def family_sizes(truth):
    size = Counter()
    with open(truth) as f:
        hdr = f.readline().rstrip("\n").split("\t"); di = hdr.index("dup_family")
        for ln in f:
            size[ln.rstrip("\n").split("\t")[di]] += 1
    return size


def greedy_clique(pool, cand, x, y, rng_seed=0, max_seeds=32):
    """Build up to x founders with all pairwise sim <= y (independent set at
    CEILING y), adding the MOST-similar qualifying founder each step so the max
    pairwise similarity sits just under y -- founders as similar as the ceiling
    allows (the hardest set at that y), with NO near-duplicate pairs above y.
    rng_seed shuffles the candidate/seed-founder order so different seeds give
    DIFFERENT valid sets (for variance replicates). Tries seed founders in
    shuffled order and returns the FIRST set to reach x (or the largest found).
    Returns (set, achieved)."""
    cs = list(cand)
    random.Random(rng_seed).shuffle(cs)                # seed-specific order
    n = len(cs)
    if n == 0:
        return [], 0
    best = []
    for si in range(min(max_seeds, n)):                # seed founders in shuffled order
        p0 = cs[si]
        d0 = sweep(pool, p0, cs)                        # full sweep once, to prune
        pool2 = [c for c in cs if c != p0 and d0[c] <= y]   # p0's <= y neighbours (shuffled order)
        S, Sset = [p0], {p0}
        maxsim = {c: d0[c] for c in pool2}
        while len(S) < x:
            nxt, nxt_v = None, -1.0
            for c in pool2:                            # shuffled order -> ties broken by shuffle
                if c in Sset:
                    continue
                v = maxsim[c]
                if v <= y and v > nxt_v:               # qualifying + most similar -> hug ceiling
                    nxt, nxt_v = c, v
            if nxt is None:
                break
            S.append(nxt); Sset.add(nxt)
            dn = sweep(pool, nxt, pool2)               # sweep over the pruned pool
            for c in pool2:
                if dn[c] > maxsim[c]:                  # a member pushed c above y -> disqualifies it
                    maxsim[c] = dn[c]
        if len(S) > len(best):
            best = S
        if len(best) >= x:
            break                                      # first shuffled seed to reach x wins
    return best, len(best)


def build_submatrix(pool, sub_ids):
    """NxN indel-aware ANI matrix over a founder subsample (parallel sweeps).
    Beam search runs on this cached matrix -> node scoring is a lookup, not an
    alignment. float32 to bound memory (8000^2 ~ 256 MB)."""
    n = len(sub_ids); M = np.zeros((n, n), dtype=np.float32)
    idx = {f: i for i, f in enumerate(sub_ids)}
    for i, f in enumerate(sub_ids):
        d = sweep(pool, f, sub_ids)
        for g, j in idx.items():
            M[i, j] = d[g]
        if i % 500 == 0:
            print(f"  matrix row {i}/{n}", file=sys.stderr)
    np.fill_diagonal(M, 1.0)
    return M


def beam_band(M, x, y, band, rng_seed=0, K=40, branch=20, lam=1.0):
    """Beam search: pick x founder INDICES (into M) with every pairwise ANI in
    [y-band, y+band], minimizing |mean-y| + lam*std (target-fit + tightness).
    Keeps the top-K partial sets at each level (greedy is K=1). rng_seed shuffles
    the starting pairs so different seeds give different valid sets. Returns
    (indices, achieved)."""
    N = M.shape[0]; lo, hi = y - band, y + band
    iu = np.triu_indices(N, 1); vals = M[iu]
    inb = np.where((vals >= lo) & (vals <= hi))[0]
    if len(inb) == 0:
        return [], 0
    top = inb[np.argsort(np.abs(vals[inb] - y))][:max(K * 5, 200)]
    np.random.default_rng(rng_seed).shuffle(top)
    beam, seen = [], set()
    for oi in top:
        i, j = int(iu[0][oi]), int(iu[1][oi])
        if (i, j) in seen:
            continue
        seen.add((i, j)); v = float(vals[oi])
        beam.append((frozenset((i, j)), v, v * v))
        if len(beam) >= K:
            break
    for size in range(2, x):
        cnt = (size + 1) * size / 2.0
        states = {}
        for Sset, ps, pss in beam:
            ix = np.fromiter(Sset, int); sub = M[:, ix]
            maxto = sub.max(1); minto = sub.min(1)
            sumto = sub.sum(1); sumsqto = (sub.astype(np.float64) ** 2).sum(1)
            elig = (maxto <= hi) & (minto >= lo); elig[ix] = False
            newmean = (ps + sumto) / cnt
            newstd = np.sqrt(np.clip((pss + sumsqto) / cnt - newmean ** 2, 0, None))
            score = np.abs(newmean - y) + lam * newstd
            score[~elig] = np.inf
            ci = np.where(np.isfinite(score))[0]
            for c in ci[np.argsort(score[ci])[:branch]]:
                c = int(c); key = Sset | {c}; sc = float(score[c])
                if key not in states or sc < states[key][2]:
                    states[key] = (ps + float(sumto[c]), pss + float(sumsqto[c]), sc)
        if not states:
            break
        beam = [(frozenset(k), v[0], v[1])
                for k, v in sorted(states.items(), key=lambda kv: kv[1][2])[:K]]
    best, best_sc = None, np.inf
    for Sset, ps, pss in beam:
        ix = list(Sset); n = len(ix)
        s = M[np.ix_(ix, ix)][np.triu_indices(n, 1)]
        sc = abs(s.mean() - y) + lam * s.std()
        if sc < best_sc:
            best_sc = sc; best = ix
    return (best, len(best)) if best else ([], 0)


def clique_stats(S):
    """KxK similarity matrix + (min, mean, max) of the C(K,2) pairwise sims.
    With the ceiling formulation, max is the controlled quantity (~ y)."""
    mat = [[1.0 if a == b else ani(SEQS[a], SEQS[b]) for b in S] for a in S]
    pw = [mat[i][j] for i in range(len(S)) for j in range(i + 1, len(S))]
    stats = (min(pw), sum(pw) / len(pw), max(pw)) if pw else (0.0, 0.0, 0.0)
    return mat, stats


def write_summary(path, S, achieved, x, y, mat, stats, ftype, size):
    mn, avg, mx = stats
    with open(path, "w") as out:
        out.write(f"# greedy set at similarity ceiling y={y:.4f} (indel-aware "
                  f"1-edit/maxlen; all pairwise <= y, max ~ y)\n")
        out.write(f"# requested x={x}  achieved={achieved}  "
                  f"pairwise sim: min={mn:.4f} mean={avg:.4f} max={mx:.4f}\n\n")
        out.write("founder_id\tftype\tprogeny\n")
        for f in S:
            out.write(f"{f}\t{ftype.get(f,'?')}\t{size.get(f,0)}\n")
        out.write("\n# pairwise similarity matrix\n\t" + "\t".join(S) + "\n")
        for i, a in enumerate(S):
            out.write(a + "\t" + "\t".join(f"{mat[i][j]:.4f}" for j in range(len(S))) + "\n")


def extract(data_root, founders_set, outdir):
    for accdir in sorted(glob.glob(os.path.join(data_root, "acc0*"))):
        acc = os.path.basename(accdir)
        truth = os.path.join(accdir, "truth.tsv")
        reads = os.path.join(accdir, "dedup.fq.gz")
        if not (os.path.exists(truth) and os.path.exists(reads)):
            print(f"  [{acc}] missing truth/reads, skipping", file=sys.stderr); continue
        out_acc = os.path.join(outdir, acc); os.makedirs(out_acc, exist_ok=True)
        keep_reads = set()
        with open(truth) as f, open(os.path.join(out_acc, "truth.tsv"), "w") as ot:
            hdr = f.readline(); ot.write(hdr)
            cols = hdr.rstrip("\n").split("\t"); ri, di = cols.index("read_id"), cols.index("dup_family")
            for ln in f:
                c = ln.rstrip("\n").split("\t")
                if c[di] in founders_set:
                    ot.write(ln); keep_reads.add(c[ri])
        with gzip.open(reads, "rt") as fh, gzip.open(os.path.join(out_acc, "reads.fq.gz"), "wt") as ow:
            while True:
                h = fh.readline()
                if not h: break
                s = fh.readline(); p = fh.readline(); q = fh.readline()
                if h[1:].split()[0] in keep_reads:
                    ow.write(h); ow.write(s); ow.write(p); ow.write(q)
        print(f"  [{acc}] {len(keep_reads)} reads -> {out_acc}/reads.fq.gz", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--founders", required=True)
    ap.add_argument("--founder-tsv", required=True)
    ap.add_argument("--data-root", required=True, help="dir containing acc0* subdirs")
    ap.add_argument("--size-truth", required=True, help="truth.tsv for progeny reporting")
    ap.add_argument("--x", type=int, required=True, help="clique size (# founders)")
    ap.add_argument("--y", type=float, required=True, help="pairwise similarity ceiling (all pairs <= y)")
    ap.add_argument("--seed", type=int, default=0, help="replicate seed (different clique per seed)")
    ap.add_argument("--max-seeds", type=int, default=32)
    ap.add_argument("--procs", type=int, default=16)
    ap.add_argument("--exclude", default="", help="comma-separated founder IDs to drop")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    ftype = load_founders(args.founders, args.founder_tsv)
    size = family_sizes(args.size_truth)
    excl = {z for z in args.exclude.split(",") if z}
    cand = [f for f in SEQS if ftype.get(f) == "TELSEQ" and f not in excl]
    print(f"{len(cand)} TELSEQ candidate founders", file=sys.stderr)

    t0 = time.time()
    with Pool(args.procs) as pool:
        S, achieved = greedy_clique(pool, cand, args.x, args.y, args.seed, args.max_seeds)
        mat, stats = clique_stats(S)
    print(f"selected {achieved}/{args.x} founders at y={args.y} in {time.time()-t0:.1f}s "
          f"(pairwise sim min={stats[0]:.3f} mean={stats[1]:.3f} max={stats[2]:.3f})",
          file=sys.stderr)

    os.makedirs(args.outdir, exist_ok=True)
    write_summary(os.path.join(args.outdir, "selected_founders.txt"),
                  S, achieved, args.x, args.y, mat, stats, ftype, size)
    print("\nextracting progeny per accuracy dataset...", file=sys.stderr)
    extract(args.data_root, set(S), args.outdir)


if __name__ == "__main__":
    main()
