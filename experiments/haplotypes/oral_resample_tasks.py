#!/usr/bin/env python3
"""Task list of slurm/haplotypes/oral_resample.sh (user, 2026-11-02: root cause of the haplotype differences
between deduplicators, steps 1-2). For each sample (PAstV4 on MK460231.1, all four tools finished):
  step 1  rep1-rep3   Duplo's reads, all of them, 4 threads; thr2: the same, 2 threads. The original Duplo
                      run used 14 threads, so rep1 against it also tests the thread count.
  step 2  dsize_s1-s3 TELSVirus's reads, a random subset of Duplo's read count (seeds 1-3), 4 threads
          mid_s1-s3   TELSVirus's reads, a random subset halfway between Duplo's and TELSVirus's counts
Run on the investment QoS at 4 cores, one at a time (user, 2026-11-02).
Read counts are the status files' (reads RVHaplo was given). Writes results/haplotypes_oral/resample/tasks.tsv.
  oral_resample_tasks.py [--samples SRR28475878,SRR28475803,SRR28475868,SRR28475758]
"""
import argparse
import csv
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ACC = "MK460231.1"


def reads(sample, arm, dirs):
    for b in ("results/haplotypes_oral", "results/haplotypes_pastv4"):
        st = REPO / b / dirs[(sample, arm)] / "runs" / f"{ACC}.status"
        if st.exists():
            return int(st.read_text().split()[1])
    raise SystemExit(f"no {arm} run for {sample}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", default="SRR28475878,SRR28475803,SRR28475868,SRR28475758")
    a = ap.parse_args()
    dirs = {(r["sample"], r["arm"]): r["dir"] for r in csv.DictReader(open(REPO / "results/haplotypes_oral/tasks.tsv"), delimiter="\t")
            if r["accession"] == ACC}
    rows = []
    for s in a.samples.split(","):
        nd, nt = reads(s, "duplo", dirs), reads(s, "telsvirus", dirs)
        rows += [(s, "duplo", "all", 0, 4, f"rep{i}") for i in (1, 2, 3)] + [(s, "duplo", "all", 0, 2, "thr2")]
        rows += [(s, "telsvirus", nd, k, 4, f"dsize_s{k}") for k in (1, 2, 3)]
        rows += [(s, "telsvirus", (nd + nt) // 2, k, 4, f"mid_s{k}") for k in (1, 2, 3)]
    out = REPO / "results/haplotypes_oral/resample/tasks.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        f.write("task\tsample\taccession\tsource\tn\tseed\tthreads\tlabel\n")
        for i, (s, src, n, seed, t, lab) in enumerate(rows, 1):
            f.write(f"{i}\t{s}\t{ACC}\t{src}\t{n}\t{seed}\t{t}\t{lab}\n")
    print(f"wrote {out}: {len(rows)} tasks")


if __name__ == "__main__":
    main()
