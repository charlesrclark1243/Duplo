#!/usr/bin/env python3
"""Coordinate-descent tuning of Duplo's three continuous parameters.

Cycles length_tol -> seq_jaccard_threshold -> endpoint_ani_threshold, sweeping one coordinate
over its grid while holding the others at their current best, and keeping any improvement.
Repeats until a full pass improves nothing, or --max-passes is reached.

Scoring reuses score_full_1m.py's definitions verbatim, so tuner numbers and benchmark numbers
are the same numbers.

Cost model -- this is what makes the sweep affordable:
  length_tol, seq_jaccard_threshold  invalidate length clustering onward: a full re-run
                                     (~50 min per point on 1M reads).
  endpoint_ani_threshold             invalidates ONLY the endpoint filter. The presplit
                                     clusters are reusable, so only the anchor stage re-runs
                                     (~6 min per point).
So endpoint_ani is swept last in each pass, and its points are ~8x cheaper. Ordering the grids
coarse-to-fine costs nothing extra and finds the knee sooner.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score_full_1m as sf  # noqa: E402  (path set above)

# Order matters: the expensive coordinates first, so a pass that changes them re-runs the
# cheap one afterwards rather than the other way round.
ORDER = ["length_tol", "seq_jaccard_threshold", "endpoint_ani_threshold"]

# Which pipeline stages each coordinate invalidates.
ENDPOINT_ONLY = {"endpoint_ani_threshold"}


def parse_range(spec, name):
    """'min:max:step' -> [min, min+step, ...] inclusive of max (within float tolerance)."""
    try:
        lo, hi, step = (float(x) for x in spec.split(":"))
    except ValueError:
        raise SystemExit(f"--{name}: expected MIN:MAX:STEP, got '{spec}'")
    if step <= 0 or hi < lo:
        raise SystemExit(f"--{name}: need step>0 and max>=min, got '{spec}'")
    out, v = [], lo
    while v <= hi + step * 1e-6:
        out.append(round(v, 6))
        v += step
    return out


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--repo", required=True)
    p.add_argument("--reads", required=True, help="reads dir (one subdir per accuracy)")
    p.add_argument("--dataset", required=True, help="RAmpSim dataset dir with {acc}/truth.tsv")
    p.add_argument("--outdir", required=True)
    p.add_argument("--acc", default="acc090")
    p.add_argument("--barcodes", required=True)
    p.add_argument("--length-tol", required=True)
    p.add_argument("--jaccard", required=True)
    p.add_argument("--endpoint-ani", required=True)
    p.add_argument("--objective", default="pair_f1",
                   choices=["pair_f1", "read_f1", "mean_f1"])
    p.add_argument("--scope", default="overall", choices=["viral", "background", "overall"])
    p.add_argument("--max-passes", type=int, default=3)
    p.add_argument("--cores", type=int, default=16)
    p.add_argument("--tsv", required=True, help="append every evaluation here")
    return p.parse_args()


def clear(args, coord):
    """Delete exactly the artifacts the changed coordinate invalidates."""
    d = os.path.join(args.outdir, "work", "tune")
    acc = args.acc
    if not os.path.isdir(d):
        return
    endpoint_only = coord in ENDPOINT_ONLY
    for name in os.listdir(d):
        if not name.startswith(acc):
            continue
        # Trimmed reads never depend on any tuned parameter.
        if name in (f"{acc}_trimmed.fastq.gz", f"{acc}_trimmed.log"):
            continue
        if endpoint_only:
            # Keep everything up to and including the presplit clusters.
            keep = (name == f"{acc}_presplit_clusters.json"
                    or "merge" in name or "bin" in name or "length" in name
                    or name.endswith("_alignments.json"))
            if keep:
                continue
        path = os.path.join(d, name)
        shutil.rmtree(path, ignore_errors=True) if os.path.isdir(path) else os.remove(path)


def run_duplo(args, params):
    cfg = os.path.join(args.outdir, "config.yaml")
    with open(cfg, "w") as fh:
        fh.write(f'run_id: "tune"\noutput: "{args.outdir}/work/"\n'
                 f'reads: "{args.reads}"\nbarcodes: "{args.barcodes}"\ncrop_len: 37\n'
                 f'cpp_bin_dir: "cpp/bin"\n')
        for k, v in params.items():
            fh.write(f"{k}: {v}\n")
    target = f"{args.outdir}/work/tune/{args.acc}_clusters.json"
    cmd = ["snakemake", "--configfile", cfg, "--cores", str(args.cores), "--nolock", target]
    r = subprocess.run(cmd, cwd=args.repo, capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(target):
        sys.stderr.write(r.stdout[-1500:] + r.stderr[-1500:])
        return None
    return target


def evaluate(args, params, coord):
    clear(args, coord)
    t0 = time.time()
    target = run_duplo(args, params)
    if target is None:
        return None
    fam, ftype = sf.load_truth(os.path.join(args.dataset, args.acc, "truth.tsv"))
    pred = dict(sf.SCOPES)[args.scope]
    keep = lambda r: pred(ftype, r)          # noqa: E731
    size = sf.sizes(fam, keep)
    cl = sf.clusters_json(target)
    if cl is None:
        return None
    pl = sf.pair_level(cl, fam, size, keep)
    rl = sf.read_level(sf.marked_from_clusters(cl), fam, size, keep)
    obj = {"pair_f1": pl[2], "read_f1": rl[2], "mean_f1": (pl[2] + rl[2]) / 2}[args.objective]
    elapsed = time.time() - t0
    with open(args.tsv, "a") as fh:
        fh.write("\t".join([args.acc, args.scope,
                            *(f"{params[k]}" for k in ORDER),
                            *(f"{x:.4f}" for x in pl), *(f"{x:.4f}" for x in rl),
                            f"{obj:.4f}", f"{elapsed:.0f}"]) + "\n")
    print(f"      lt={params['length_tol']:<7} jac={params['seq_jaccard_threshold']:<7} "
          f"ani={params['endpoint_ani_threshold']:<7} -> pairF1={pl[2]:.4f} readF1={rl[2]:.4f} "
          f"[{args.objective}={obj:.4f}]  {elapsed/60:.1f}m", flush=True)
    return obj


def main():
    args = parse_args()
    grids = {"length_tol": parse_range(args.length_tol, "length-tol"),
             "seq_jaccard_threshold": parse_range(args.jaccard, "jaccard"),
             "endpoint_ani_threshold": parse_range(args.endpoint_ani, "endpoint-ani")}
    for k, g in grids.items():
        print(f"  {k:24} {len(g):2d} points: {g}")

    # Start at each grid's midpoint -- a neutral seed that does not presume the old defaults.
    params = {k: g[len(g) // 2] for k, g in grids.items()}
    if not os.path.exists(args.tsv):
        with open(args.tsv, "w") as fh:
            fh.write("accuracy\tscope\t" + "\t".join(ORDER) +
                     "\tpair_P\tpair_R\tpair_F1\tread_P\tread_R\tread_F1\tobjective\tseconds\n")

    # A coordinate with a single grid point can never change, so the stages it controls never
    # need rebuilding. If neither upstream coordinate varies, even the baseline is endpoint-only
    # -- which lets a pre-seeded presplit be reused instead of recomputed (~50 min on 1M).
    upstream_varies = any(len(grids[k]) > 1 for k in ORDER if k not in ENDPOINT_ONLY)
    base_coord = "length_tol" if upstream_varies else "endpoint_ani_threshold"
    print(f"\n[start] {params}")
    if not upstream_varies:
        print("[start] length_tol and seq_jaccard_threshold are fixed -> reusing any existing "
              "presplit; only the endpoint filter is rebuilt")
    best = evaluate(args, params, base_coord)
    if best is None:
        raise SystemExit("baseline evaluation failed - check the snakemake output above")
    print(f"[start] {args.objective}={best:.4f}\n")

    for p in range(1, args.max_passes + 1):
        print(f"=== pass {p}")
        improved = False
        for coord in ORDER:
            cur = params[coord]
            for val in grids[coord]:
                if val == cur:
                    continue
                trial = dict(params, **{coord: val})
                obj = evaluate(args, trial, coord)
                if obj is not None and obj > best + 1e-6:
                    best, params, improved = obj, trial, True
                    print(f"    -> new best {args.objective}={best:.4f} at {coord}={val}")
            if params[coord] != cur:
                print(f"  {coord}: {cur} -> {params[coord]}")
            else:
                print(f"  {coord}: unchanged at {cur}")
        if not improved:
            print(f"=== converged after pass {p}")
            break

    print("\n" + "=" * 70)
    print(f"BEST {args.objective} = {best:.4f}")
    for k in ORDER:
        print(f"  {k:24} {params[k]}")
    print("=" * 70)
    print(f"all evaluations -> {args.tsv}")


if __name__ == "__main__":
    main()
