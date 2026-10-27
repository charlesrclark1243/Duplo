#!/usr/bin/env python3
"""Collect every minor-haplotype summary into one long TSV, one row per condition and measure.

Sources under results/minor_haplotypes (each a summary.tsv in score_minor.py's long format):
  runs/<cond>/summary.tsv                   forward-strand reads: Duplo (default) and coordinate-based
  mixed_strands/runs/<cond>/summary.tsv     strand-mixed reads: coordinate-based
  mixed_strands/runs/<cond>/summary_duplo.tsv  strand-mixed reads: Duplo (default), when present
  strict_endpoint/runs/<cond>/summary.tsv   forward-strand reads: Duplo with phi_end = 0.75 (25% share)
  mixed_strands/mixed_consensus.tsv         strand-mixed reads: Duplo output by origin (score_mixed_consensus.py, 25% share)

Two columns are added in front: reads (forward | strand_mixed) and setting (default | phi_end_0.75).

  collect_minor_results.py --root results/minor_haplotypes --out minor_haplotypes_all.tsv
"""
import argparse
import csv
import glob
import os


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sources = [("runs/*/summary.tsv", "forward", "default", None),
               ("mixed_strands/runs/*/summary.tsv", "strand_mixed", "default", "coord"),
               ("mixed_strands/runs/*/summary_duplo.tsv", "strand_mixed", "default", "duplo"),
               ("strict_endpoint/runs/*/summary.tsv", "forward", "phi_end_0.75", "duplo"),
               ("mixed_strands/mixed_consensus.tsv", "strand_mixed", "default", "duplo")]
    n = 0
    with open(a.out, "w") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n")
        w.writerow(["reads", "setting", "divergence_pct", "minor_frac", "accuracy", "method", "metric", "group", "value", "n"])
        for pat, reads, setting, only in sources:
            for p in sorted(glob.glob(os.path.join(a.root, pat))):
                for r in csv.DictReader(open(p), delimiter="\t"):
                    if only and r["partition"] != only:
                        continue
                    w.writerow([reads, setting, r["divergence"], r["minor_frac"], r["acc"], r["partition"],
                                r["metric"], r["group"], r["value"], r["n"]])
                    n += 1
    print(f"wrote {n} rows -> {a.out}")


if __name__ == "__main__":
    main()
