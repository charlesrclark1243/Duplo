#!/usr/bin/env python3
"""How often does a tie decide that a parent molecule is represented?

The parent-survival measure (main-text Section 5.4.5; Supplementary Tables S20, S23 and S32) counts a
parent as represented when it is the majority parent of at least one output sequence, ties included.
Two parents with five reads each in one ten-read cluster are then both represented, although the
cluster yields a single consensus (reviewer, 2026-10-24). This counts, per partition, the parents
represented only through a tie: no output sequence has them as its sole majority parent.

  heldout   Duplo's final clusters and the coordinate-based grouping on the three held-out libraries
            (the partitions of rare_parent_survival.py), on-target parents, as in Supplementary
            Table S20. Inputs are passed explicitly, since they live in the orange archive.
  hiv7      Duplo's clusters on the seven-strain PCR libraries (molecules_kept.py), every parent.
            Picard's units are single reads and cannot tie.

  tied_majority.py heldout --truth T.tsv --clusters C.json --bam B.bam --label s2026,acc090 --out o.tsv
  tied_majority.py hiv7 --root results/devider_hiv7 --out o.tsv
Rows are appended to --out (header written if new): label, partition, parents, represented,
tie_only, tie_only_pct (of represented).
"""
import argparse
import collections
import csv
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_full_1m import clusters_bam   # noqa: E402

COLS = ["label", "partition", "parents", "represented", "tie_only", "tie_only_pct"]


def count(units, parent, keep=lambda p: True):
    """units: lists of read names, one per output sequence."""
    sole, tied = set(), set()
    for u in units:
        cnt = collections.Counter(parent[r] for r in u if r in parent)
        if not cnt:
            continue
        top = max(cnt.values())
        maj = [p for p, n in cnt.items() if n == top]
        (sole if len(maj) == 1 else tied).update(maj)
    present = {p for u in units for r in u if r in parent for p in [parent[r]]}
    present = {p for p in present if keep(p)}
    rep = {p for p in sole | tied if keep(p)}
    tie_only = rep - sole
    return len(present), len(rep), len(tie_only)


def units_from_clusters(clusters):
    return [list(m) for k, m in clusters.items() if str(k) != "-1"] + [[r] for r in clusters.get("-1", [])]


def emit(out, rows):
    new = not os.path.exists(out)
    with open(out, "a", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        if new:
            w.writerow(COLS)
        for label, part, n, rep, tie in rows:
            w.writerow([label, part, n, rep, tie, f"{100 * tie / rep:.3f}" if rep else ""])
            print(label, part, n, rep, tie)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("heldout", "hiv7"))
    ap.add_argument("--truth"); ap.add_argument("--clusters"); ap.add_argument("--bam"); ap.add_argument("--label")
    ap.add_argument("--root", type=Path)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    if a.mode == "heldout":
        parent, ftype = {}, {}
        with open(a.truth) as f:
            next(f)
            for ln in f:
                c = ln.rstrip("\n").split("\t")
                parent[c[0]] = c[1]
                ftype[c[1]] = c[4]
        on = lambda p: ftype.get(p) == "TELSEQ"   # noqa: E731
        rows.append((a.label, "duplo", *count(units_from_clusters(json.load(open(a.clusters))), parent, on)))
        groups = clusters_bam(a.bam)
        grouped = {r for m in groups for r in m}
        units = [list(m) for m in groups] + [[r] for r in parent if r not in grouped]
        rows.append((a.label, "coord", *count(units, parent, on)))
    else:
        for d in sorted(a.root.glob("pcr_acc0*_s20*")):
            parent = {}
            with open(d / "truth.tsv") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    parent[r["read_id"]] = r["dup_family"]
            clusters = json.load(open(d / "duplo" / d.name / "sample_clusters.json"))
            rows.append((d.name, "duplo", *count(units_from_clusters(clusters), parent)))
    emit(a.out, rows)


if __name__ == "__main__":
    main()
