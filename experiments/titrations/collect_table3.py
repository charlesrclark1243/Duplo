#!/usr/bin/env python3
"""Collect the per-point RVHaplo cost runs behind main-text Table 3 (user, 2026-10-28).

Each serum dilution point and tool ran as one job (slurm table3_fixedref.sh: MN073106.1, 32 cores,
512 GB, 24 h, no requeue). For every task, from the scheduler (sacct) and the run's outputs:
  state          COMPLETED, TIMEOUT, OUT_OF_MEMORY, FAILED, NODE_FAIL, or PENDING/RUNNING if unfinished
  hours          wall time of the job (Elapsed); a TIMEOUT stopped at the 24-hour limit
  max_rss_gb     peak resident memory of the job (MaxRSS of its batch step), also when it stopped early
  reported_time  '>24 h' for TIMEOUT, otherwise hours
  reported_mem   '>512 GB' for OUT_OF_MEMORY, otherwise max_rss_gb
  haplotypes     haplotypes RVHaplo reconstructed, for a completed run whose status is ok
  reported_haplotypes  as main-text Table 3 shows it (user, 2026-10-31): the count, or N/A where the run
                 finished but RVHaplo reconstructed no haplotype (rvhaplo_reason below), explained in the
                 caption; empty while the run is unfinished or stopped by a limit
  rvhaplo_status RVHaplo's own status line (ok, failed, no_result:<reason>)
  rvhaplo_reason why a finished run gave no haplotype, from RVHaplo's log (user, 2026-10-31):
                 too_few_reads       "No enough reads with overlaps": too few reads overlap at candidate sites
                 no_cluster_ge50     every read cluster has fewer than lar_cluster (50) reads, so RVHaplo's
                                     hierarchical clustering gets an empty list and stops with an IndexError
                                     in contig_weight; no haplotype, not a resource failure
                 other               any other error (read the log)
Writes one row per task to --out. --job takes the array and, after it, any resubmission of some of its
tasks with the same task list (sbatch --array=<ids>, e.g. 48554035 for task 87 after a node failure,
user 2026-10-31); a later job's record of a task replaces the earlier one.

  collect_table3.py --job 48107638[,48554035,...] [--tasks <workspace>/Jobs/table3_tasks.txt]
                    [--out results/haplotypes_table3/table3_runs.tsv]
"""
import argparse
import csv
import os
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def rss_gb(v):
    if not v:
        return None
    unit = v[-1].upper()
    num = float(v[:-1]) if unit in "KMGT" else float(v)
    return num * {"K": 1 / 1024 ** 2, "M": 1 / 1024, "G": 1, "T": 1024}.get(unit, 1 / 1024 ** 3)


def hours(e):
    days, _, hms = e.partition("-") if "-" in e else ("0", "", e)
    h, m, s = (int(x) for x in hms.split(":"))
    return int(days) * 24 + h + m / 60 + s / 3600


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--job", required=True, help="array job id, then any resubmissions, comma-separated")
    ap.add_argument("--tasks", type=Path, default=Path(os.environ.get("WORKSPACE", REPO.parent)) / "Jobs/table3_tasks.txt")
    ap.add_argument("--out", type=Path, default=REPO / "results/haplotypes_table3/table3_runs.tsv")
    a = ap.parse_args()
    tasks = [line.split() for line in a.tasks.read_text().splitlines() if line.strip()]
    state, elapsed, rss = {}, {}, {}
    lines = []
    for job in a.job.split(","):          # in order, so a resubmission overrides the original task
        lines += subprocess.run(["sacct", "-j", job, "-P", "-n", "-o", "JobID,State,Elapsed,MaxRSS"],
                                capture_output=True, text=True, check=True).stdout.splitlines()
    for line in lines:
        jid, st, el, mr = line.split("|")
        task, _, step = jid.partition("_")[2].partition(".")
        if not task.isdigit():
            continue
        if step == "":
            state[int(task)], elapsed[int(task)] = st.split()[0], el
        elif step == "batch" and mr:
            rss[int(task)] = rss_gb(mr)
    rows = []
    for i, (arm, rep, bc, path) in enumerate(tasks, 1):
        pt = REPO / "results/haplotypes_table3" / f"{arm}_{rep}_{bc}" / "runs"
        status = (pt / "MN073106.1.status").read_text().split()[0] if (pt / "MN073106.1.status").exists() else ""
        fa = pt / "MN073106.1" / "rvhaplo_haplotypes.fasta"
        log = pt.parent / "logs" / "rvhaplo" / "MN073106.1.log"
        reason = ""
        if status and status != "ok":
            text = log.read_text(errors="replace") if log.exists() else ""
            reason = ("too_few_reads" if "No enough reads" in text else
                      "no_cluster_ge50" if "too many indices for array" in text else "other")
        st = state.get(i, "PENDING")
        h = hours(elapsed[i]) if i in elapsed and st not in ("PENDING",) else None
        haps = sum(1 for l in open(fa) if l.startswith(">")) if st == "COMPLETED" and status == "ok" and fa.exists() else ""
        if st == "COMPLETED" and status.startswith(("no_result", "failed")):
            haps = 0
        rows.append(dict(task=i, tool=arm, replicate=rep, dilution=bc, input_bytes=Path(REPO / path).stat().st_size,
                         state=st, hours=round(h, 3) if h is not None else "",
                         max_rss_gb=round(rss[i], 1) if rss.get(i) is not None else "",
                         reported_time=">24 h" if st == "TIMEOUT" else (round(h, 2) if h is not None else ""),
                         reported_mem=">512 GB" if st == "OUT_OF_MEMORY" else (round(rss[i], 1) if rss.get(i) is not None else ""),
                         haplotypes=haps,
                         reported_haplotypes="N/A" if st == "COMPLETED" and reason else haps,
                         rvhaplo_status=status, rvhaplo_reason=reason))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    done = sum(r["state"] not in ("PENDING", "RUNNING") for r in rows)
    print(f"wrote {a.out}: {len(rows)} tasks, {done} finished")


if __name__ == "__main__":
    main()
