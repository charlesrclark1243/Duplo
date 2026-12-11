#!/usr/bin/env python3
"""How often is one PCR duplicate family split across several output sequences?

Duplo clusters size-capped batches and rejoins them through a few representatives per cluster,
so a large family can end up in several clusters, or partly unclustered, and then counts as
several molecules. For each on-target family of two or more reads, a "unit" is one output
sequence its reads end up in: a cluster (Duplo's consensus, or a coordinate-based group's kept
read), or a read left on its own. A family is split if its reads occupy more than one unit.

Partitions: Duplo's final clusters at the default setting (clusters.json; cluster "-1" holds the
unclustered reads), and, for comparison, the coordinate-based tools' grouping from the alignment
to the complete reference (reads outside any group, unaligned reads included, are their own unit).

Reports per partition, library, and accuracy, overall and by family size: families, share split,
mean units per family, and extra units (units minus families), the overcount of molecules that
splitting causes, as a share of families. Pass --clusters to score another clustering (e.g. the
bin-size and representative sweeps) under its own label.

  split_families.py --out results/split_families/split_families.tsv
"""
import argparse
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.environ.get("DATA_DIR", os.path.join(os.path.dirname(REPO), "data"))
RES = os.path.join(REPO, "results", "heldout")
SIZE_BINS = [("2", 2, 2), ("3-5", 3, 5), ("6-20", 6, 20), (">20", 21, 10**9), ("all", 2, 10**9)]


def units_duplo(path):
    d = json.load(open(path))
    unit = {}
    for cid, members in d.items():
        if str(cid) == "-1":
            for r in members:
                unit[r] = ("s", r)
        else:
            for r in members:
                unit[r] = ("c", cid)
    return unit


def units_coord(bam, reads):
    from score_full_1m import clusters_bam
    unit = {}
    for i, m in enumerate(clusters_bam(bam)):
        for r in m:
            unit[r] = ("c", i)
    for r in reads:
        unit.setdefault(r, ("s", r))
    return unit


def tabulate(unit, fam, ftype):
    occ = defaultdict(set)
    size = Counter()
    for r, f in fam.items():
        if ftype[r] != "TELSEQ" or r not in unit:
            continue
        size[f] += 1
        occ[f].add(unit[r])
    out = []
    for lab, lo, hi in SIZE_BINS:
        fs = [f for f in size if lo <= size[f] <= hi]
        n = len(fs)
        u = [len(occ[f]) for f in fs]
        split = sum(1 for x in u if x > 1)
        out.append((lab, n, split, sum(u), sum(u) - n))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--libs", default="s2026,s2027,s2028")
    ap.add_argument("--accs", default="acc090,acc095,acc099")
    ap.add_argument("--partitions", default="duplo,coord")
    ap.add_argument("--clusters", default="", help="label=dir holding <acc>_clusters.json, comma-separated; "
                    "scored as extra Duplo partitions on the libraries given by --libs")
    ap.add_argument("--duplo-subdir", default="", help="subdirectory of results/heldout/<lib>/ holding full_1m_duplo, e.g. crop0/ for the crop-0 runs (default: the original runs)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    extra = [x.split("=", 1) for x in a.clusters.split(",") if x]
    skipped = []
    with open(a.out, "w") as o:
        o.write("partition\tlib\tacc\tfamily_size\tfamilies\tsplit\tsplit_pct\tmean_units\textra_units_pct\n")
        for lib in a.libs.split(","):
            for acc in a.accs.split(","):
                fam, ftype = {}, {}
                with open(f"{DATA}/Synth_heldout_{lib}/{acc}/truth.tsv") as f:
                    next(f)
                    for ln in f:
                        c = ln.rstrip("\n").split("\t")
                        fam[c[0]], ftype[c[0]] = c[3], c[4]
                jobs = []
                if "duplo" in a.partitions:
                    jobs.append(("duplo", lambda: units_duplo(
                        f"{RES}/{lib}/{a.duplo_subdir}full_1m_duplo/fullbench_moderate/{acc}_clusters.json")))
                if "coord" in a.partitions:
                    jobs.append(("coord", lambda: units_coord(
                        f"{RES}/{lib}/markdup_hostref/{acc}.sorted.bam", fam.keys())))
                for lab, d in extra:
                    jobs.append((lab, (lambda p: (lambda: units_duplo(p)))(f"{d}/{acc}_clusters.json")))
                for part, get in jobs:
                    try:
                        unit = get()
                    except FileNotFoundError as e:
                        print(f"skip {part} {lib} {acc}: {e}", flush=True)
                        skipped.append(f"{part} {lib} {acc}")
                        continue
                    for lab, n, split, units, extra_u in tabulate(unit, fam, ftype):
                        o.write("\t".join(map(str, [part, lib, acc, lab, n, split,
                                f"{100 * split / n:.2f}" if n else "nan",
                                f"{units / n:.3f}" if n else "nan",
                                f"{100 * extra_u / n:.2f}" if n else "nan"])) + "\n")
                    o.flush()
                    print(f"{part} {lib} {acc} done", flush=True)
    # The other units are still written; exit nonzero so a missing input fails the job.
    if skipped:
        sys.exit(f"skipped (missing input): {'; '.join(skipped)}")


if __name__ == "__main__":
    main()
