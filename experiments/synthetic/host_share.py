#!/usr/bin/env python3
"""Share of host (off-target) reads in each simulated dataset, from the truth tables.

Each read's truth row has an ftype: BG = host (Sus scrofa background), TELSEQ = on-target viral.
Prints one row per dataset x accuracy and the per-dataset share pooled over accuracies, as
quoted in the main text ("29.97%, 30.01%, 30.07% in Datasets 1, 2, and 3").

Usage: host_share.py [--data-dir ../data] [--seeds 2026 2027 2028]
"""
import argparse
import os
from collections import Counter

ACCS = ["acc090", "acc095", "acc099"]


def count(path):
    c = Counter()
    with open(path) as f:
        col = next(f).rstrip("\n").split("\t").index("ftype")
        for ln in f:
            c[ln.split("\t", col + 1)[col]] += 1
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                       "..", "..", "..", "data"))
    ap.add_argument("--seeds", nargs="+", default=["2026", "2027", "2028"])
    a = ap.parse_args()
    print("dataset\tseed\taccuracy\treads\thost\tviral\thost_pct")
    for i, seed in enumerate(a.seeds, 1):
        tot = Counter()
        for acc in ACCS:
            c = count(os.path.join(a.data_dir, f"Synth_heldout_s{seed}", acc, "truth.tsv"))
            tot += c
            n = sum(c.values())
            print(f"{i}\t{seed}\t{acc}\t{n}\t{c['BG']}\t{c['TELSEQ']}\t{100 * c['BG'] / n:.2f}")
        n = sum(tot.values())
        print(f"{i}\t{seed}\tpooled\t{n}\t{tot['BG']}\t{tot['TELSEQ']}\t{100 * tot['BG'] / n:.2f}")


if __name__ == "__main__":
    main()
