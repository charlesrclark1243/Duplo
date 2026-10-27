#!/usr/bin/env python3
"""How many reads of the replicate 2 bc09 PCR jackpot survive deduplication, and in what form.

The jackpot family is defined as in Supplementary Note S9: primary alignments to MN073106.1 that
start within --win bp of --start and end within --win bp of --end (1-based), on either strand.
Reads of a deduplicated output in that window are split into consensus reads (name contains _cons)
and unclustered reads, and the number of distinct clusters the consensus reads come from is the
number of output sequences the family was left split into.

  minimap2 -ax map-ont --secondary=no MN073106.1.fna bc09_dedup.fastq.gz | jackpot_family_count.py --label M40000
"""
import argparse
import sys

import pysam


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sam", default="-")
    ap.add_argument("--start", type=int, default=14777)
    ap.add_argument("--end", type=int, default=15029)
    ap.add_argument("--win", type=int, default=5)
    ap.add_argument("--label", default="")
    a = ap.parse_args()
    total = cons = uncl = 0
    with pysam.AlignmentFile(a.sam) as sam:
        for r in sam:
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            s, e = r.reference_start + 1, r.reference_end
            if abs(s - a.start) <= a.win and abs(e - a.end) <= a.win:
                total += 1
                if "_cons" in r.query_name:
                    cons += 1
                else:
                    uncl += 1
    print(f"{a.label}\tfamily_reads\t{total}\tconsensus\t{cons}\tunclustered\t{uncl}")


if __name__ == "__main__":
    main()
