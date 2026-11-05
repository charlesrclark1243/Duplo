#!/usr/bin/env python3
"""One row per sample and arm of the oral haplotype comparison (oral_haplotypes.sh, oral_sizematched.sh;
  also Picard MarkDuplicates, SAMtools markdup and pbmarkdup where their runs exist;
user, 2026-10-31): Duplo, TELSVirus, and TELSVirus subsampled at random to Duplo's read count
(telsvirus_sub), each RVHaplo on the sample's accession alone.

  reads            reads RVHaplo was given (primary alignments to the accession; status file)
  status           RVHaplo's status (ok, failed, no_result:...)
  sites_candidate  candidate variable sites, and sites_final after RVHaplo's maximum conditional
                   probability step (the two numbers its log prints there)
  haplotypes       reconstructed haplotypes
  small            haplotypes below --small abundance (default 0.02)
  small_short      of those, haplotypes shorter than half the run's longest haplotype: likely fragments
  median_length, mean_depth  median haplotype length; mean depth over the accession (samtools depth -a)
  status not_done  stopped at its time limit (mark_oral_timeouts.py; note gives the limit): no result, all
                   other columns empty
A run is looked up in results/haplotypes_oral/<arm>_<sample>/, then results/haplotypes_pastv4/ (the first
sample's Duplo and TELSVirus runs). Rows for unfinished runs are left out.
  summarize_oral_haplotypes.py [--out results/haplotypes_oral/summary.tsv]
"""
import argparse
import csv
import re
import statistics
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ARMS = ("duplo", "telsvirus", "telsvirus_sub", "picard", "samtools", "pbmarkdup")   # extra arms: user, 2026-10-31


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tasks", default=str(REPO / "results/haplotypes_oral/tasks.tsv"))
    ap.add_argument("--small", type=float, default=0.02)
    ap.add_argument("--out", default=str(REPO / "results/haplotypes_oral/summary.tsv"))
    a = ap.parse_args()
    pairs = {}
    for r in csv.DictReader(open(a.tasks), delimiter="\t"):
        pairs.setdefault((r["sample"], r["accession"]), {})[r["arm"]] = r
    rows = []
    for (s, acc), arms in pairs.items():
        t = arms["duplo"]
        dirs = {arm: arms[arm]["dir"] for arm in arms}
        dirs["telsvirus_sub"] = dirs["telsvirus"].replace("telsvirus_", "telsvirus_sub_", 1)
        for arm in [x for x in ARMS if x in dirs]:
            d = next((b / dirs[arm] for b in (REPO / "results/haplotypes_oral", REPO / "results/haplotypes_pastv4")
                      if (b / dirs[arm] / f"runs/{acc}.status").exists()), None)
            if d is None:
                continue
            st = (d / f"runs/{acc}.status").read_text().split()
            if not st:   # status file not yet written (run in progress): unfinished, left out
                continue
            if st[0] == "not_done":   # stopped at the time limit (mark_oral_timeouts.py): no result, not zero
                rows.append(dict(sample=s, virus=t["virus"], accession=acc, arm=arm, reads="", status="not_done",
                                 sites_candidate="", sites_final="", haplotypes="", small="", small_short="",
                                 median_length="", mean_depth="", note=st[2] if len(st) > 2 else ""))
                continue
            log = d / f"logs/rvhaplo/{acc}.log"
            nums = []
            if log.exists():
                # bytes, split on \n only: text mode and splitlines() also break at the progress bars' \r
                lines = log.read_bytes().decode(errors="replace").split("\n")
                for i, line in enumerate(lines):
                    if "maximum conditional probability" in line:
                        nums = [x.strip() for x in lines[i + 1:i + 6] if x.strip().isdigit()][:2]
                        break
            fa = d / f"runs/{acc}/rvhaplo_haplotypes.fasta"
            hs = [x for x in open(fa) if x.startswith(">")] if fa.exists() else []
            ab = [float(re.search(r"abundance_([0-9.eE+-]+)", h).group(1)) for h in hs]
            ln = [int(re.search(r"length_(\d+)", h).group(1)) for h in hs]
            mx = max(ln) if ln else 0
            bam = d / f"runs/{acc}/alignment/rvhaplo_sorted.bam"
            depth = ""
            if bam.exists():
                out = subprocess.run(["samtools", "depth", "-a", str(bam)], capture_output=True, text=True).stdout
                dep = [int(x.split("\t")[2]) for x in out.splitlines()]
                depth = round(sum(dep) / len(dep), 1) if dep else ""
            rows.append(dict(sample=s, virus=t["virus"], accession=acc, arm=arm,
                             reads=st[1] if len(st) > 1 else "", status=st[0],
                             sites_candidate=nums[0] if nums else "", sites_final=nums[1] if len(nums) > 1 else "",
                             haplotypes=len(hs), small=sum(x < a.small for x in ab),
                             small_short=sum(x < a.small and y < 0.5 * mx for x, y in zip(ab, ln)),
                             median_length=round(statistics.median(ln)) if ln else "", mean_depth=depth, note=""))
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}: {len(rows)} runs")


if __name__ == "__main__":
    main()
