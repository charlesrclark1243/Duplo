#!/usr/bin/env python3
"""Single-linkage banded CHAIN parent selection -- NO sampling (full pool).

Walk a pointer through the full 99,656-parent pool via the precomputed uint8 ANI
matrix. Each step: from the pointer p, find candidates whose ANI to the last `nback`
members is in the band [y, y+band]; among those, pick the one with MINIMUM ANI to the
pointer; add it and move the pointer to it. Grow to 100, multi-restart, keep the longest
chain. Only consecutive pairs are constrained. Sweeps y over mean +/- 4 sigma.

  python3 sample_chain.py --seeds 0-9 --band 0.1 --nback 1 [--select-only]
"""
import argparse, os, sys, random
from argparse import Namespace
import numpy as np
import parent_select as fs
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
MEAN, STD = 0.449, 0.064
GRID = [round(MEAN + 0.5 * k * STD, 3) for k in range(-8, 9)]   # mean +/- 4 sigma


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
    ap.add_argument("--configs-only", action="store_true",
                    help="regenerate per-cell configs + RUNLIST from the EXISTING cells and skip "
                         "read extraction. Use when re-running the benchmark with different D2C "
                         "parameters: the cells are seed-deterministic, so re-extracting them is "
                         "pure cost and needlessly rewrites data other runs are scored against.")
    args = ap.parse_args()
    seeds = parse_seeds(args.seeds)

    ftype = fs.load_founders(FA, TSV)
    size = fs.family_sizes(SIZE_TRUTH)
    ids = [l.strip() for l in open(IDS)]
    print(f"loading full uint8 ANI matrix {U8} ...", file=sys.stderr)
    M = np.load(U8)
    print(f"matrix {M.shape}; band {args.band}; nback {args.nback}; grid={GRID}", file=sys.stderr)
    os.makedirs(OUT, exist_ok=True)

    combos = []
    print(f"\n{'y':>6} {'seed':>4} {'len':>4} {'sim_min':>7} {'sim_mean':>8} {'sim_max':>7}", file=sys.stderr)
    for seed in seeds:
        rng = random.Random(9000 + seed)
        for y in GRID:
            lo8, hi8 = int(round(y * 255)), int(round((y + args.band) * 255))
            idx = chain_walk(M, lo8, hi8, args.k, rng, args.nback)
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
    # Gradient benchmark D2C config: single-linkage clustering + end-anchor split, loose
    # indel-aware ANI (the edit-distance cap + Jaccard govern clustering; the ANI floor is
    # inert). Localized here so other sweeps stay unaffected.
    #
    # END_ANCHOR_METHOD: "leiden" is the validated in-binary split; "dashing2" runs the split
    # as a size-capped pipeline stage instead (workflow/rules/anchor_split.smk), which is the
    # only version that survives large clusters. USE_EDLIB_ANI=1 restores the edlib ANI
    # Duplo has no anchor knobs left: the endpoint filter always runs, always scores edges with
    # edlib on a concatenated first+last 30bp record, and always partitions with Leiden-CPM at
    # resolution 0.05 -- the configuration these sweeps selected. The only thing still tunable
    # is its identity threshold.
    # 0.70 fallback, matching run_gradient.sh and config/config.yaml. It was 0.5, which was
    # harmless only while the binary applied a flat 0.30 edit ceiling that pinned the effective
    # threshold at 0.70 regardless. The current binary derives the edit budget from the
    # threshold, so 0.5 now means 0.5 -- 30 edits on a 60bp anchor record, dense enough that
    # Leiden stops subdividing at all. run_gradient.sh exports the value, so this only bites
    # when sample_chain.py is invoked directly.
    sfg.DUPLO_PARAMS = {**sfg.DUPLO_PARAMS,
                        "endpoint_ani_threshold": os.environ.get("ENDPOINT_ANI_THRESHOLD", "0.7")}
    sfg.EXTRA_BY_ACC = {}
    # DFS coordinate-descent optima, PER ACCURACY (datagen/dfsopt_params.tsv). These are what
    # the reported grids used; acc090 specifically needs jaccard 0.10 -- 0.15 is too tight at
    # 10% error and collapses recall.
    sfg.LENGTH_TOL_BY_ACC = {"acc090": 0.045, "acc095": 0.04,  "acc099": 0.04}
    sfg.JACCARD_BY_ACC    = {"acc090": 0.10,  "acc095": 0.15,  "acc099": 0.15}
    sfg.write_configs_and_runlist(combos, Namespace(out_root=OUT, repo=os.getcwd()), accs)
    print(f"DONE -> {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
