#!/usr/bin/env python3
"""Select each tool's setting per accuracy tier from the development-data tuning runs, by the rule of
experiments/synthetic/TUNING_PLAN.md (written before any run):

  objective  B-cubed F1 on the viral reads (Clumpify, which reports no groups: readwise F1)
  ties       settings within 0.002 of the best: the one closest to the tool's default, distance measured
             in grid steps (summed over parameters for Duplo's joint grid)

Reads results/tuning/s<seed>/{duplo,telsvirus,baselines}/*.tsv (tune_score.py rows) and writes
results/tuning/s<seed>/ALL.tsv (every run) and SELECTED.tsv (one row per tool and tier), recording the plan's
md5 and its last commit.

  tune_select.py --seed 42
"""
import argparse
import glob
import hashlib
import os
import subprocess

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TIE = 0.002
GRIDS = {  # tool -> {param: (grid in order, default)}
    "Duplo": {"delta": ([0.15, 0.175, 0.20, 0.25, 0.30], 0.30), "phi_end": ([0.65, 0.70, 0.75, 0.80, 0.85], 0.70)},
    "TELSVirus": {"similarity": ([0.80, 0.85, 0.90, 0.95], 0.90)},
    "CD-HIT-DUP": {"e": ([0, 1, 2, 3, 4], 0)},
    "Fastq-dupaway": {"compare": (["tight", "loose"], "tight")},
    "Clumpify": {"subs": ([0, 1, 2, 3, 4, 6], 2)},
}


def parse(params):
    out = {}
    for kv in params.split(";"):
        k, v = kv.split("=")
        try:
            v = float(v) if "." in v else int(v)
        except ValueError:
            pass
        out[k] = v
    return out


def distance(tool, params):
    p = parse(params)
    d = 0
    for k, (grid, default) in GRIDS[tool].items():
        d += abs(grid.index(p[k]) - grid.index(default))
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", default="42")
    a = ap.parse_args()
    root = os.path.join(REPO, "results", "tuning", f"s{a.seed}")
    rows = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob(f"{root}/*/*.tsv")], ignore_index=True)
    rows.sort_values(["tool", "accuracy", "params"]).to_csv(f"{root}/ALL.tsv", sep="\t", index=False)
    plan = os.path.join(HERE, "TUNING_PLAN.md")
    md5 = hashlib.md5(open(plan, "rb").read()).hexdigest()
    commit = subprocess.run(["git", "-C", REPO, "log", "-1", "--format=%h %cI", "--", plan],
                            capture_output=True, text=True).stdout.strip() or "uncommitted"
    sel = []
    for (tool, acc), g in rows.groupby(["tool", "accuracy"]):
        obj = "read_F1" if tool == "Clumpify" else "b3_F1"
        best = g[obj].max()
        cand = g[g[obj] >= best - TIE].copy()
        cand["dist"] = [distance(tool, p) for p in cand.params]
        pick = cand.sort_values(["dist", obj], ascending=[True, False]).iloc[0]
        expected = 1
        for grid, _ in GRIDS[tool].values():
            expected *= len(grid)
        sel.append({"tool": tool, "accuracy": acc, "selected": pick.params, "objective": obj,
                    "value": round(pick[obj], 6), "best": round(best, 6), "runs": len(g), "grid_size": expected,
                    "tied": len(cand)})
    out = pd.DataFrame(sel)
    with open(f"{root}/SELECTED.tsv", "w") as f:
        f.write(f"# TUNING_PLAN.md md5 {md5}; last commit {commit}; tie tolerance {TIE}\n")
        out.to_csv(f, sep="\t", index=False)
    print(out.to_string(index=False))
    incomplete = out[out.runs < out.grid_size]
    if len(incomplete):
        print("\nWARNING: incomplete grids:\n" + incomplete[["tool", "accuracy", "runs", "grid_size"]].to_string(index=False))


if __name__ == "__main__":
    main()
