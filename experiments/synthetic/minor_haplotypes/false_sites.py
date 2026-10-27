#!/usr/bin/env python3
"""Trace every variable site RVHaplo reported on the two-haplotype libraries that is not a
substitution site (reviewer, 2026-10-26: is it an artifact of Duplo's consensus?).

For each run with such a site (score_rvhaplo.py: snv_precision < 1), and each such site (rvhaplo_snv.txt,
1-based; fragments.fa.snps.tsv, 0-based):
  depth          reads covering the site in RVHaplo's own count (rvhaplo_acgt.txt reads_all)
  alt, alt_reads the most frequent base other than var0's, and the reads in the arm's BAM carrying it
  consensus      of those reads, how many are Duplo consensus sequences (<representative>_cons<size>);
                 the rest passed through Duplo as single reads
  raw_alt_pct    the same base's share at that site in the reads before deduplication
  from_end       distance of the site from the nearer end of the 9,181 bp genome

  false_sites.py [--root results/minor_haplotypes] [--out <root>/rvhaplo_false_sites.tsv]
"""
import argparse
import collections
import csv
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[3] / "results/minor_haplotypes"


def pileup(bam, pos):
    bases = collections.defaultdict(list)
    with pysam.AlignmentFile(bam) as f:
        for col in f.pileup("var0", pos, pos + 1, truncate=True, stepper="nofilter",
                            max_depth=10**8, min_base_quality=0, ignore_overlaps=False):
            for r in col.pileups:
                b = "-" if (r.is_del or r.is_refskip) else r.alignment.query_sequence[r.query_position]
                bases[b].append(r.alignment.query_name)
    return bases


def rvhaplo_depth(run, pos):
    with open(run / "runs" / "var0" / "rvhaplo_acgt.txt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["pos"]) == pos:            # rvhaplo_acgt.txt is 0-based, like the BAM
                return int(r["reads_all"])
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    truth = list(csv.DictReader(open(a.root / "rvhaplo_truth.tsv"), delimiter="\t"))
    rows = []
    for t in truth:
        if t["status"] != "ok" or float(t["snv_precision"] or 1) >= 1:
            continue
        lib = f"div{float(t['divergence']):g}_minor{100 * float(t['minor_frac']):g}"
        name = f"{lib}_{t['acc']}"
        run = a.root / "rvhaplo" / t["arm"] / name
        with open(a.root / "data" / lib / "fragments.fa.snps.tsv") as f:
            snps = {int(x.split()[0]) for x in f if x.split()[0].isdigit()}
        with open(run / "runs" / "var0" / "rvhaplo_snv.txt") as f:
            called = {int(x) - 1 for x in f.readline().split() if x.isdigit()}
        ref = pysam.FastaFile(str(run / "refs" / "var0.fasta")).fetch("var0")
        for p in sorted(called - snps):
            here = pileup(run / "bam" / "var0.bam", p)
            alt = max((b for b in here if b != ref[p]), key=lambda b: len(here[b]))
            raw = pileup(a.root / "rvhaplo" / "pre_dedup" / name / "bam" / "var0.bam", p)
            raw_n = sum(len(v) for v in raw.values())
            rows.append(dict(arm=t["arm"], library=name, pos=p + 1, from_end=min(p, len(ref) - 1 - p),
                             depth=rvhaplo_depth(run, p), alt=alt, alt_reads=len(here[alt]),
                             consensus=sum("_cons" in n for n in here[alt]),
                             raw_alt_pct=round(100 * len(raw.get(alt, [])) / raw_n, 2) if raw_n else ""))
    out = a.out or a.root / "rvhaplo_false_sites.tsv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out}: {len(rows)} sites in {len({(r['arm'], r['library']) for r in rows})} runs")


if __name__ == "__main__":
    main()
