#!/usr/bin/env python3
"""Single-linkage banded CHAIN parent selection -- NO sampling (full pool).

Walk a pointer through the full parent pool via the precomputed uint8 ANI
matrix. Each step: from the pointer p, find candidates whose ANI to the last `nback`
members is in the band [y, y+band]; among those, pick the one with MINIMUM ANI to the
pointer; add it and move the pointer to it. Grow to 100, multi-restart, keep the longest
chain. Only consecutive pairs are constrained. Sweeps y over mean +/- 4 sigma, where the
mean and sigma are computed from the matrix itself (all TELSEQ founder pairs), so the grid
follows whatever library it is run on.

  python3 sample_chain.py --seeds 0-9 --band 0.1 --nback 1 [--select-only]
"""
import argparse, os, sys, random
from argparse import Namespace
import numpy as np
import parent_select as fs
KEEP_ABOVE = -1.0
import sweep_grid as sfg

# Data paths come from the environment so run_gradient.sh's BASE/U8/CHAIN actually reach the
# generator (in the original they only gated the shell script's existence checks).
# Fallback only -- run_gradient.sh always exports BASE/U8/CHAIN.
_DEFAULT_DATA = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))),
    "data")
DATA = os.environ.get("BASE", f"{_DEFAULT_DATA}/Synth_rampsim_v2")
OUT = os.environ.get("CHAIN", f"{_DEFAULT_DATA}/Synth_chain")
FA, TSV = f"{DATA}/founders.fa", f"{DATA}/founders.tsv"
SIZE_TRUTH = f"{DATA}/acc090/truth.tsv"
U8 = os.environ.get("U8", f"{_DEFAULT_DATA}/founder_ani_u8.npy")
IDS = os.environ.get("ANI_IDS", f"{_DEFAULT_DATA}/founder_ani_matrix.tsv.ids")


def ani_moments(M, ids, ftype, chunk=512):
    """Mean and SD of pairwise parent ANI over every pair of TELSEQ (on-target) founders.

    Computed exactly from the uint8 matrix rather than hard-coded, so the grid is centered on the
    library actually loaded -- RAmpSim is unseeded, so each regenerated library differs slightly.
    TELSEQ only, as before: background (host) fragments are not what the gradient is about. The
    matrix is symmetric, so the mean over ordered off-diagonal pairs equals the mean over
    unordered ones; the diagonal (255 = 1.0) is subtracted out. Streams in row chunks to keep
    memory to a few hundred MB on top of the matrix."""
    sel = np.array([i for i, f in enumerate(ids) if ftype.get(f) == "TELSEQ"], dtype=np.int64)
    n = sel.size
    if n < 2:
        raise SystemExit(f"ani_moments: only {n} TELSEQ founders in the matrix")
    s = s2 = 0
    for a in range(0, n, chunk):
        block = M[sel[a:a + chunk]][:, sel].astype(np.uint32)
        s += int(block.sum(dtype=np.int64))
        s2 += int((block * block).sum(dtype=np.int64))
    s -= n * 255                                  # drop the diagonal
    s2 -= n * 255 * 255
    npairs = n * (n - 1)
    mean = s / (255.0 * npairs)
    var = s2 / (255.0 ** 2 * npairs) - mean ** 2
    return mean, float(np.sqrt(max(var, 0.0))), n


def make_grid(mean, std, full_range=False):
    """y floors at mean - 4 sigma up to mean + GRID_KMAX/2 sigma in half-sigma steps (GRID_KMAX
    defaults to 8, i.e. mean +/- 4 sigma, 17 points). Extra floors are only ever appended above,
    so for each seed the walks at the original floors draw the same random numbers as before and
    reproduce the original cells. With full_range, every half-sigma step whose floor lies in
    [0, 1], to find where chains stop being constructible."""
    if not full_range:
        kmax = int(os.environ.get("GRID_KMAX", "8"))
        return [round(mean + 0.5 * k * std, 3) for k in range(-8, kmax + 1)]
    lo = -int(mean / (0.5 * std)); hi = int((1.0 - mean) / (0.5 * std))
    return [round(mean + 0.5 * k * std, 3) for k in range(lo, hi + 1)]


def parse_seeds(spec):
    if "-" in spec and "," not in spec:
        a, b = spec.split("-"); return list(range(int(a), int(b) + 1))
    return [int(s) for s in spec.split(",") if s != ""]


def chain_walk(M, lo8, hi8, target, rng, nback=1, max_restarts=300):
    """Banded single-linkage walk over the FULL pool. Each new parent must be in
    [lo8, hi8] (uint8) with the last `nback` members; among those, pick the one with
    the MINIMUM ANI to the pointer (last member). Returns the longest chain (indices)."""
    n = M.shape[0]
    best = []
    for _ in range(max_restarts):
        p0 = rng.randrange(n)
        S = [p0]
        used = np.zeros(n, dtype=bool); used[p0] = True
        while len(S) < target:
            recent = S[-nback:]
            inb = (M[recent[0]] >= lo8) & (M[recent[0]] <= hi8)
            for m in recent[1:]:
                r = M[m]; inb &= (r >= lo8) & (r <= hi8)
            inb &= ~used
            ci = np.where(inb)[0]
            if ci.size == 0:
                break                                          # dead end
            plast = S[-1]
            nxt = int(ci[np.argmin(M[plast][ci])])             # min similarity to pointer
            S.append(nxt); used[nxt] = True
        if len(S) > len(best):
            best = S
        if len(best) >= target:
            break
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", default="0-9")
    ap.add_argument("--band", type=float, default=0.1, help="step band [y, y+band]")
    ap.add_argument("--nback", type=int, default=1, help="in-band with last N members (1 = pure chain)")
    ap.add_argument("--k", type=int, default=100)
    ap.add_argument("--select-only", action="store_true")
    ap.add_argument("--full-range", action="store_true",
                    help="sweep every half-sigma floor in [0, 1] instead of mean +/- 4 sigma")
    ap.add_argument("--setting", default="moderate",
                    help="tool-parameter setting from settings.tsv (loose/moderate/strict). Cells "
                         "are shared by every setting; only the configs + RUNLIST_<setting>.tsv differ.")
    ap.add_argument("--configs-only", action="store_true",
                    help="regenerate per-cell configs + RUNLIST from the EXISTING cells and skip "
                         "read extraction. Use when re-running the benchmark with different D2C "
                         "parameters: the cells are seed-deterministic, so re-extracting them is "
                         "pure cost and needlessly rewrites data other runs are scored against.")
    args = ap.parse_args()
    seeds = parse_seeds(args.seeds)
    import settings
    settings.get_setting(args.setting)     # fail on a bad name now, not after the chain walk

    ftype = fs.load_founders(FA, TSV)
    size = fs.family_sizes(SIZE_TRUTH)
    ids = [l.strip() for l in open(IDS)]
    print(f"loading full uint8 ANI matrix {U8} ...", file=sys.stderr)
    M = np.load(U8)
    mean, std, n_tel = ani_moments(M, ids, ftype)
    GRID = make_grid(mean, std, args.full_range)
    # GRID_KEEP_ABOVE: keep only cells with a floor above this (e.g. to add new floors to an existing
    # gradient in a separate CHAIN directory without regenerating or re-running the old cells).
    global KEEP_ABOVE
    KEEP_ABOVE = float(os.environ.get("GRID_KEEP_ABOVE", "-1"))
    print(f"matrix {M.shape}; TELSEQ pairwise ANI over {n_tel} founders: mean={mean:.4f} "
          f"sd={std:.4f}", file=sys.stderr)
    print(f"band {args.band}; nback {args.nback}; grid={GRID}", file=sys.stderr)
    os.makedirs(OUT, exist_ok=True)
    # Record what centered the grid, next to grid.tsv, so a cell label can be traced to it.
    with open(os.path.join(OUT, "ani_moments.tsv"), "w") as fh:
        fh.write("matrix\tn_telseq\tmean\tsd\tgrid\n")
        fh.write(f"{os.path.abspath(U8)}\t{n_tel}\t{mean:.6f}\t{std:.6f}\t"
                 f"{','.join(f'{y:.3f}' for y in GRID)}\n")

    combos = []
    print(f"\n{'y':>6} {'seed':>4} {'len':>4} {'sim_min':>7} {'sim_mean':>8} {'sim_max':>7}", file=sys.stderr)
    for seed in seeds:
        rng = random.Random(9000 + seed)
        for y in GRID:
            lo8, hi8 = int(round(y * 255)), int(round((y + args.band) * 255))
            idx = chain_walk(M, lo8, hi8, args.k, rng, args.nback)
            if y <= KEEP_ABOVE:     # walked anyway, so the random stream matches the original run
                continue
            if len(idx) < args.k:
                print(f"{y:>6.3f} {seed:>4} {len(idx):>4}   dead-end < k, skip", file=sys.stderr)
                continue
            sel_ids = [ids[i] for i in idx]
            mat, stats = fs.clique_stats(sel_ids)
            combos.append(dict(label=f"ch_y{y:.3f}_s{seed}", x=args.k, y=round(stats[1], 3),
                               floor_y=y, seed=seed, founders=set(sel_ids), Slist=sel_ids,
                               achieved=len(sel_ids), stats=stats, mat=mat))
            print(f"{y:>6.3f} {seed:>4} {len(idx):>4} {stats[0]:>7.3f} {stats[1]:>8.3f} "
                  f"{stats[2]:>7.3f}", file=sys.stderr)

    with open(os.path.join(OUT, "grid.tsv"), "w") as g:
        g.write("label\tx\ty\tfloor_y\tseed\tachieved\tsim_min\tsim_mean\tsim_max\n")
        for c in combos:
            s = c["stats"]
            g.write(f"{c['label']}\t{c['x']}\t{c['y']:.3f}\t{c['floor_y']}\t{c['seed']}\t"
                    f"{c['achieved']}\t{s[0]:.3f}\t{s[1]:.3f}\t{s[2]:.3f}\n")
    for c in combos:
        d = os.path.join(OUT, c["label"]); os.makedirs(d, exist_ok=True)
        fs.write_summary(os.path.join(d, "selected_founders.txt"), c["Slist"], c["achieved"],
                         c["x"], c["y"], c["mat"], c["stats"], ftype, size)
    print(f"\nwrote grid.tsv + {len(combos)} selected_founders.txt", file=sys.stderr)
    if args.select_only:
        return

    accs = sfg.acc_dirs(DATA)
    if args.configs_only:
        print(f"--configs-only: reusing the {len(combos)} existing cells, skipping extraction",
              file=sys.stderr)
    else:
        print(f"extracting {len(combos)} datasets x {len(accs)} accuracies...", file=sys.stderr)
        sfg.extract_all(DATA, combos, OUT, accs)
    # Every Duplo and TLS-BLAT parameter comes from the setting (settings.tsv), identical at
    # every accuracy -- the same values run_full_1m.sh uses, so the two benchmarks agree.
    # apply_setting() also clears the per-accuracy override tables, so nothing can re-introduce
    # accuracy-specific values on top of the setting.
    #
    # Duplo has no anchor knobs left beyond endpoint_ani_threshold: the endpoint filter always
    # runs, scores edges with edlib on a concatenated first+last 30bp record, and partitions with
    # Leiden-CPM at resolution 0.05.
    st = sfg.apply_setting(args.setting)
    print(f"setting {args.setting}: {st}", file=sys.stderr)
    sfg.write_configs_and_runlist(combos, Namespace(out_root=OUT, repo=os.getcwd()), accs,
                                  setting=args.setting)
    print(f"DONE -> {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
