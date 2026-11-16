#!/usr/bin/env python3
"""Mark oral haplotype runs stopped at their time limit as not done (user, 2026-11-01: "mark as not done").

A run killed at its time limit writes no status, so it would be missing from summarize_oral_haplotypes.py.
This finds every oral haplotype job Slurm records as TIMEOUT (sacct, job names --names, since --since),
reads the run it was doing from the job's stdout (slurm/haplotypes/oral_haplotypes.sh logs "task N: arm
sample accession"; the first runs, Jobs/oral_haplotypes.sh, log "job ... on host  arm sample accession"),
and writes runs/<accession>.status = "not_done  NA  time_limit_<limit>" in that run's directory
(results/haplotypes_oral/tasks.tsv). A run that has a status already is left alone. Rerun at any time.
  mark_oral_timeouts.py [--since 2026-10-31]
"""
import argparse
import csv
import os
import re
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
LOG_DIRS = [REPO / "logs", Path(os.environ.get("WORKSPACE", REPO.parent)) / "Jobs"]   # repo job logs; the first runs logged to <workspace>/Jobs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--since", default="2026-10-31")
    ap.add_argument("--names", default="hap_oral_haplotypes,oral_haplotypes,hap_oral_pastv4_picard_samtools")
    a = ap.parse_args()
    dirs = {(r["arm"], r["sample"], r["accession"]): r["dir"]
            for r in csv.DictReader(open(REPO / "results/haplotypes_oral/tasks.tsv"), delimiter="\t")}
    # With -s, sacct needs an explicit end time (-E now) or it returns nothing.
    out = subprocess.run(["sacct", "-n", "-P", "-X", "-S", a.since, "-E", "now", "--name", a.names, "-s", "TIMEOUT",
                          "-o", "JobID,JobName,Timelimit"], capture_output=True, text=True, check=True).stdout
    marked = 0
    for line in out.splitlines():
        jid, name, limit = line.split("|")
        arr, _, task = jid.partition("_")
        log = next((d / f"{name}_{arr}_{task}.out" for d in LOG_DIRS if (d / f"{name}_{arr}_{task}.out").exists()), None)
        if log is None:
            print(f"{jid}: no stdout found")
            continue
        text = log.read_text(errors="replace")
        m = re.search(r"task \d+: (\S+) (\S+) (\S+)", text) or re.search(r"^job \S+ on \S+\s+(\S+) (\S+) (\S+)", text, re.M)
        if not m or m.groups() not in dirs:
            print(f"{jid}: run not identified in {log}")
            continue
        arm, sample, acc = m.groups()
        st = REPO / "results/haplotypes_oral" / dirs[(arm, sample, acc)] / "runs" / f"{acc}.status"
        if st.exists():
            continue
        st.parent.mkdir(parents=True, exist_ok=True)
        st.write_text(f"not_done\tNA\ttime_limit_{limit}\n")
        marked += 1
        print(f"{jid}: {arm} {sample} {acc} -> not_done (time limit {limit})")
    print(f"marked {marked} run(s)")


if __name__ == "__main__":
    main()
