#!/usr/bin/env python3
"""Exact sequence duplicates in the simulated datasets (Supplementary Note S10).

For each dataset (<lib>/<acc>/dedup.fq.gz with its truth.tsv), reads are compared as sequences after
upper-casing and turning every non-ACGTN character into N, the normalization of the 2026-10-18 check on
the development dataset (sort | uniq -c on the normalized sequences). Reported per dataset:
  reads             reads in the dataset
  fragments         DNA fragments with at least one read (distinct dup_family in truth.tsv)
  duplicates        reads - fragments: what an ideal method deduplicates
  twin_reads        reads whose normalized sequence occurs more than once ("an identical twin exists")
  twin_pct          100 * twin_reads / reads
  collapsible       reads - distinct sequences: what collapsing identical reads removes
  recover_pct       100 * collapsible / duplicates, an upper bound on the duplicates that exact-sequence
                    collapsing can deduplicate (identical reads of different fragments count too)

  identical_reads.py <lib dir> [<lib dir> ...] > identical_reads.tsv
"""
import csv
import gzip
import hashlib
import re
import sys
from collections import Counter

NON_ACGTN = re.compile(r"[^ACGTN]")


def main():
    print("dataset\taccuracy\treads\tfragments\tduplicates\ttwin_reads\ttwin_pct\tcollapsible\trecover_pct")
    for lib in sys.argv[1:]:
        for acc in ("acc090", "acc095", "acc099"):
            counts, n = Counter(), 0
            with gzip.open(f"{lib}/{acc}/dedup.fq.gz", "rt") as fh:
                for i, line in enumerate(fh):
                    if i % 4 == 1:
                        seq = NON_ACGTN.sub("N", line.rstrip("\n").upper())
                        counts[hashlib.md5(seq.encode()).digest()] += 1
                        n += 1
            with open(f"{lib}/{acc}/truth.tsv") as fh:
                frags = len({r["dup_family"] for r in csv.DictReader(fh, delimiter="\t")})
            twins = sum(v for v in counts.values() if v > 1)
            collapsible = n - len(counts)
            dups = n - frags
            print(f"{lib.rstrip('/').split('/')[-1]}\t{acc}\t{n}\t{frags}\t{dups}\t{twins}\t{100 * twins / n:.3f}"
                  f"\t{collapsible}\t{100 * collapsible / dups:.3f}")


if __name__ == "__main__":
    main()
