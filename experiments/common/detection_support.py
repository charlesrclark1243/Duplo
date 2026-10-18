#!/usr/bin/env python3
"""Virus detections kept by each deduplicator under stricter detection criteria.

Table 2 of the paper counts a virus as detected with at least one aligned read, the criterion of
the TELSVirus study. This repeats the count at stricter levels of support, from the same
abundance_profiles.py output (<prefix>_virus.tsv), so no tool is rerun:

  reads>=k     at least k reads aligned to any panel accession of the virus (k from --min-reads)
  cov>C%       at least one panel accession of the virus covered over C% of its length
               (TargetsAboveMinCov > 0; C is the --min-cov the prefix was built with, --cov-label)

For each criterion and tool: detections before deduplication (summed over samples), how many are
still detected after the tool under the same criterion, and the samples with at least one. A drop at
a read threshold can be the intended effect of deduplication (support that was PCR copies), so the
read thresholds are reported next to the coverage criteria, which duplicates cannot inflate.

  detection_support.py --prefix S/oral_cov80 --cov-label 80 [--prefix S/oral_cov20 --cov-label 20] \
      --tools picard,samtools --min-reads 1,5,10,50 --out detection_support.tsv
"""
import argparse
import csv
from collections import defaultdict


def load(path):
    reads, cov = defaultdict(dict), defaultdict(set)   # (tool, rep, sample) -> {virus: reads} / {virus}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = (r["Tool"], r["Replicate"], r["Titration"])
            reads[key][r["Virus"]] = float(r["Reads"] or 0)
            if float(r["TargetsAboveMinCov"] or 0) > 0:
                cov[key].add(r["Virus"])
    return reads, cov


def count(detected, tool):
    before = kept = samples = 0
    for (t, rep, s), viruses in list(detected.items()):
        if t != "pre_dedup" or not viruses:
            continue
        samples += 1
        before += len(viruses)
        kept += len(viruses & detected.get((tool, rep, s), set()))
    return samples, before, kept


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prefix", action="append", required=True, help="abundance_profiles.py --out-prefix")
    ap.add_argument("--cov-label", action="append", required=True, help="the --min-cov of each prefix")
    ap.add_argument("--tools", default="picard,samtools")
    ap.add_argument("--min-reads", default="1,5,10,50")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if len(a.prefix) != len(a.cov_label):
        ap.error("give one --cov-label per --prefix")

    criteria = []                                       # (label, {key: viruses})
    reads, _ = load(f"{a.prefix[0]}_virus.tsv")
    for k in (float(x) for x in a.min_reads.split(",")):
        criteria.append((f"reads>={k:g}", {key: {v for v, n in d.items() if n >= k} for key, d in reads.items()}))
    for p, c in zip(a.prefix, a.cov_label):
        criteria.append((f"cov>{c}%", load(f"{p}_virus.tsv")[1]))

    with open(a.out, "w") as o:
        o.write("criterion\ttool\tsamples_with_detection\tdetections_before\tdetections_kept\tkept_pct\n")
        for label, det in criteria:
            for t in a.tools.split(","):
                n, before, kept = count(det, t)
                row = [label, t, n, before, kept, f"{100 * kept / before:.1f}" if before else "nan"]
                o.write("\t".join(map(str, row)) + "\n")
                print(*row, sep="\t", flush=True)


if __name__ == "__main__":
    main()
