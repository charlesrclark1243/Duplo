#!/usr/bin/env python3
"""Oral samples on degraded viral panels (slurm/haplotypes/oral_degraded.sh; user, 2026-11-03): do Picard's
and SAMtools' haplotypes change when the reference panel is degraded? RVHaplo runs of each tool on each
panel (every panel folder under results/haplotypes_oral/degraded/: rand50, no_suisvulgaris, and the graded
panels of oral_panel_gradient.py) are compared, with the categories and code of compare_haplotype_sets.py
(identical; share within 0.1% / 0.5%; median distance of the major haplotypes), against:
  full        the same tool on the full panel (oral_haplotypes.sh)
  duplo       Duplo's run
  telsvirus   TELSVirus's run (its reads are not deduplicated: every read)
Alongside, the read counts RVHaplo used (runs/<acc>.status) and the noise of random read subsets of one
sample (compare_haplotype_sets.py, step 2) from results/haplotypes_oral/resample/comparison.tsv.
Writes results/haplotypes_oral/degraded/comparison.tsv.
  compare_degraded_panels.py [--window 2631-4105]
"""
import argparse
import csv
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_haplotype_sets import REPO, fasta, nearest, placed  # noqa: E402

ACC = "MK460231.1"
D = REPO / "results/haplotypes_oral/degraded"
PANELS = tuple(sorted(p.name for p in D.iterdir() if p.is_dir() and p.name != "panels")) if D.exists() else ()
TOOLS = ("picard", "samtools")


def status(fa):
    p = fa.parents[1] / f"{ACC}.status"
    f = p.read_text().split() if p.exists() else []
    return (int(f[1]), int(f[2])) if len(f) >= 3 else ("", "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--window", default="2631-4105")
    ap.add_argument("--min-bases", type=int, default=50)
    a = ap.parse_args()
    s, e = (int(x) for x in a.window.split("-"))
    s -= 1
    ref = REPO / f"resources/{ACC}.fna"
    dirs = {(r["sample"], r["arm"]): r["dir"] for r in csv.DictReader(open(REPO / "results/haplotypes_oral/tasks.tsv"), delimiter="\t")
            if r["accession"] == ACC}
    samples = sorted({p.name for p in D.glob("*/SRR*")})
    rows = []
    for sample in samples:
        runs = {}
        for arm in ("duplo", "telsvirus") + TOOLS:
            for b in ("results/haplotypes_oral", "results/haplotypes_pastv4"):
                p = REPO / b / dirs[(sample, arm)] / "runs" / ACC / "rvhaplo_haplotypes.fasta"
                if p.exists():
                    runs[arm if arm in ("duplo", "telsvirus") else f"{arm}_full"] = p
                    break
        for panel in PANELS:
            for t in TOOLS:
                p = D / panel / f"{t}_{sample}" / "runs" / ACC / "rvhaplo_haplotypes.fasta"
                if p.exists():
                    runs[f"{t}_{panel}"] = p
        cache = {k: placed(v, ref, s, e, a.min_bases) for k, v in runs.items()}
        for panel in PANELS:
            for t in TOOLS:
                x = f"{t}_{panel}"
                if x not in runs:
                    continue
                for kind, y in (("vs same tool, full panel", f"{t}_full"), ("vs Duplo", "duplo"),
                                ("vs TELSVirus (every read)", "telsvirus")):
                    if y not in runs:
                        continue
                    pool = nearest(cache[x], cache[y]) + nearest(cache[y], cache[x])
                    major = [d for ab, d, _ in pool if ab >= 0.05]
                    rows.append(dict(sample=sample, panel=panel, tool=t, kind=kind, a=x, b=y,
                                     reads_a=status(runs[x])[0], reads_b=status(runs[y])[0],
                                     haps_a=status(runs[x])[1], haps_b=status(runs[y])[1],
                                     identical=int(sorted(fasta(runs[x]).values()) == sorted(fasta(runs[y]).values())),
                                     match_01=round(sum(d <= 0.001 for _, d, _ in pool) / len(pool), 3) if pool else "",
                                     match_05=round(sum(d <= 0.005 for _, d, _ in pool) / len(pool), 3) if pool else "",
                                     major_dist=round(statistics.median(major), 4) if major else ""))
        for kind, x, y in (("baseline: full panel, tool vs Duplo", "picard_full", "duplo"),
                           ("baseline: full panel, tool vs TELSVirus", "picard_full", "telsvirus")):
            if x in runs and y in runs:
                pool = nearest(cache[x], cache[y]) + nearest(cache[y], cache[x])
                major = [d for ab, d, _ in pool if ab >= 0.05]
                rows.append(dict(sample=sample, panel="full", tool="picard", kind=kind, a=x, b=y,
                                 reads_a=status(runs[x])[0], reads_b=status(runs[y])[0],
                                 haps_a=status(runs[x])[1], haps_b=status(runs[y])[1],
                                 identical=int(sorted(fasta(runs[x]).values()) == sorted(fasta(runs[y]).values())),
                                 match_01=round(sum(d <= 0.001 for _, d, _ in pool) / len(pool), 3) if pool else "",
                                 match_05=round(sum(d <= 0.005 for _, d, _ in pool) / len(pool), 3) if pool else "",
                                 major_dist=round(statistics.median(major), 4) if major else ""))
    with open(D / "comparison.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {D / 'comparison.tsv'}: {len(rows)} comparisons\n")
    print(f"{'sample':12s} {'panel':16s} {'tool':9s} {'kind':40s} {'reads a/b':>13s} {'haps':>6s} {'ident':>5s} "
          f"{'<=0.1%':>7s} {'<=0.5%':>7s} {'major':>7s}")
    for r in rows:
        md = f"{100 * r['major_dist']:.2f}%" if r["major_dist"] != "" else ""
        print(f"{r['sample']:12s} {r['panel']:16s} {r['tool']:9s} {r['kind']:40s} {r['reads_a']:>6}/{r['reads_b']:<6} "
              f"{r['haps_a']:>2}/{r['haps_b']:<3} {r['identical']:5d} {r['match_01']:7} {r['match_05']:7} {md:>7s}")
    rs = REPO / "results/haplotypes_oral/resample/comparison.tsv"
    if rs.exists():
        print("\nNoise of random read subsets (resample/comparison.tsv), mean over the four samples")
        res = list(csv.DictReader(open(rs), delimiter="\t"))
        for kind in dict.fromkeys(r["kind"] for r in res):
            if kind.startswith(("step2", "tools")):
                g = [float(r["match_01"]) for r in res if r["kind"] == kind and r["match_01"]]
                g5 = [float(r["match_05"]) for r in res if r["kind"] == kind and r["match_05"]]
                if g:
                    print(f"  {kind:47s} <=0.1% {statistics.mean(g):.2f}  <=0.5% {statistics.mean(g5):.2f}")


if __name__ == "__main__":
    main()
