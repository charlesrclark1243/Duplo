#!/usr/bin/env python3
"""Compare a reference-implementation full-1M run against the standalone Duplo run.

Two independent checks, reported separately because they answer different questions:

  partitions  {acc}_clusters.json vs {acc}_clusters.json, compared as SETS OF MEMBER SETS.
              Cluster labels are arbitrary, so only membership is meaningful. This is the
              strong check: identical partitions mean the two implementations made exactly
              the same decisions, not merely decisions that happen to score alike.

  scores      the SCORES.tsv tables, row by row at the printed precision. Weaker -- two
              different partitions can score identically -- but it is the number that ends
              up in the paper, so it is checked too.

Exit status is non-zero if either check finds a difference.
"""
import argparse
import json
import math
import os
import sys
from collections import defaultdict

ACCS = ["acc090", "acc095", "acc099"]
# Compared at the precision the console table prints; the TSV carries 4dp, and re-rounding
# 4dp to 3dp double-rounds (0.8105 -> 0.810 instead of 0.811), which invents differences.
PRECISION = 4


def partition(path):
    """Cluster identity = the set of member sets. Singletons ("-1") are tracked separately."""
    with open(path) as fh:
        d = json.load(fh)
    groups = frozenset(frozenset(v) for k, v in d.items() if str(k) != "-1" and len(v) > 1)
    singles = frozenset(d.get("-1", []))
    return groups, singles


def compare_partitions(ref_dir, new_dir, accs):
    print("=" * 78)
    print("PARTITIONS  (clusters.json, compared as sets of member sets)")
    print("=" * 78)
    ok = True
    for acc in accs:
        a_p = os.path.join(ref_dir, f"{acc}_clusters.json")
        b_p = os.path.join(new_dir, f"{acc}_clusters.json")
        if not (os.path.exists(a_p) and os.path.exists(b_p)):
            print(f"  {acc:8} SKIP - missing "
                  f"{'reference' if not os.path.exists(a_p) else 'candidate'} clusters.json")
            ok = False
            continue
        a, b = partition(a_p), partition(b_p)
        same = a == b
        ok &= same
        print(f"  {acc:8} clusters ref={len(a[0]):7d} new={len(b[0]):7d}   "
              f"singletons ref={len(a[1]):7d} new={len(b[1]):7d}   "
              f"-> {'IDENTICAL' if same else 'DIFFERENT'}")
        if not same:
            only_ref, only_new = a[0] - b[0], b[0] - a[0]
            print(f"           clusters only in reference: {len(only_ref)}")
            print(f"           clusters only in candidate: {len(only_new)}")
            print(f"           singleton symmetric difference: {len(a[1] ^ b[1])}")
            for m in list(only_ref)[:3]:
                print(f"           e.g. reference-only cluster ({len(m)} reads): "
                      f"{sorted(m)[:4]}{' ...' if len(m) > 4 else ''}")
    return ok


def load_scores(path):
    rows = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            rows[(c[0], c[1], c[2])] = c[3:]
    return header, rows


def compare_scores(ref_tsv, new_tsv, only_method=None):
    print()
    print("=" * 78)
    print(f"SCORES  ({PRECISION}dp)" + (f"  [method: {only_method}]" if only_method else ""))
    print("=" * 78)
    hdr_a, a = load_scores(ref_tsv)
    hdr_b, b = load_scores(new_tsv)
    if hdr_a != hdr_b:
        print(f"  header mismatch:\n    ref: {hdr_a}\n    new: {hdr_b}")
        return False
    cols = hdr_a[3:]

    keys = sorted(set(a) | set(b))
    if only_method:
        keys = [k for k in keys if k[2] == only_method]
    ok, compared, diffs = True, 0, []
    for k in keys:
        if k not in a or k not in b:
            print(f"  {'/'.join(k):32} MISSING from {'candidate' if k in a else 'reference'}")
            ok = False
            continue
        va, vb = a[k], b[k]
        if "NA" in va or "NA" in vb:
            continue                    # a tool that did not run in one of the two runs
        compared += 1
        same = lambda x, y: ((math.isnan(float(x)) and math.isnan(float(y)))
                             or round(float(x), PRECISION) == round(float(y), PRECISION))
        bad = [(c, x, y) for c, x, y in zip(cols, va, vb) if not same(x, y)]
        if bad:
            ok = False
            diffs.append((k, bad))
    for k, bad in diffs:
        print(f"  {'/'.join(k):32} DIFFERENT")
        for c, x, y in bad:
            print(f"      {c:12} ref={float(x):.4f}  new={float(y):.4f}  "
                  f"(delta {float(y) - float(x):+.4f})")
    print(f"\n  {compared} comparable rows -> "
          f"{'ALL IDENTICAL' if not diffs else f'{len(diffs)} rows differ'}")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref-clusters", required=True,
                    help="dir of the STANDALONE Duplo {acc}_clusters.json")
    ap.add_argument("--new-clusters", required=True,
                    help="dir of the reference-implementation {acc}_clusters.json")
    ap.add_argument("--ref-scores", required=True, help="standalone Duplo SCORES.tsv")
    ap.add_argument("--new-scores", required=True, help="reference-implementation SCORES.tsv")
    ap.add_argument("--method", default="Duplo",
                    help="restrict the score comparison to this method (default: Duplo; "
                         "pass '' to compare every row)")
    ap.add_argument("--accs", nargs="+", default=ACCS)
    args = ap.parse_args()

    p_ok = compare_partitions(args.ref_clusters, args.new_clusters, args.accs)
    s_ok = compare_scores(args.ref_scores, args.new_scores, args.method or None)

    print()
    print("=" * 78)
    verdict = "PASS" if (p_ok and s_ok) else "FAIL"
    print(f"  partitions: {'identical' if p_ok else 'DIFFER'}")
    print(f"  scores    : {'identical' if s_ok else 'DIFFER'}")
    print(f"  VERDICT   : {verdict}")
    print("=" * 78)
    sys.exit(0 if verdict == "PASS" else 1)


if __name__ == "__main__":
    main()
