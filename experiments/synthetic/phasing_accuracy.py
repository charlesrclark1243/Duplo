#!/usr/bin/env python3
"""Haplotype accuracy beyond counts, on the two known-answer benchmarks (user, 2026-10-28): phasing
precision and recall, and haplotype precision and recall.

Phasing (the known-answer counterpart of the serum linkage check, haplotype_support.py). The variable
positions are, for the two-haplotype libraries, the known substitution sites (fragments.fa.snps.tsv) and,
for the seven-strain mixture, the 134 positions of OR483991.1 at which all seven strains have a base and
not all agree (as in devider_hiv/benchmark.py score). Each reconstructed haplotype is placed exactly as
the published scorers place it (minor_haplotypes/score_rvhaplo.site_calls on the major haplotype;
devider_hiv/benchmark.projected on OR483991.1). For every pair of adjacent variable positions at which a
haplotype carries a base (A, C, G or T) at both, its allele combination is a phasing call:
  phase_calls        such calls, summed over a run's haplotypes
  phase_correct      calls whose combination some true haplotype (strain) carries at that pair
  phase_precision    phase_correct / phase_calls
  phase_true         distinct true combinations over the adjacent pairs (2 per pair for two
                     haplotypes; the distinct strain combinations for seven strains)
  phase_recovered    true combinations carried by at least one reconstructed haplotype
  phase_recall       phase_recovered / phase_true
Two-haplotype runs also report the minor haplotype's combinations alone (minor_phase_recall). Phasing
does not depend on how haplotypes are fragmented or on any assignment threshold.

Haplotypes, from the published scores:
  two-haplotype   hap_recall = true haplotypes with at least one assigned haplotype / 2;
                  hap_precision = assigned haplotypes / reconstructed haplotypes (rvhaplo_truth_minsites80.tsv,
                  the 80%-coverage rule of main-text Figure 5),
                  so a second copy of a true haplotype counts as correct sequence
  seven-strain    hap_recall = strains recovered / 7; hap_precision = predictions matched to a strain /
                  predictions (rvhaplo_matches.tsv, one prediction per strain); seq_precision =
                  predictions within 10% of the closest strain at the positions they cover, with no
                  length requirement

Outputs: results/minor_haplotypes/phasing_accuracy.tsv and results/devider_hiv7/phasing_accuracy.tsv,
one row per run.
  phasing_accuracy.py
"""
import csv
import glob
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "minor_haplotypes"))
sys.path.insert(0, str(HERE / "devider_hiv"))
from score_rvhaplo import read_fasta, site_calls  # noqa: E402
import benchmark as hiv  # noqa: E402

RESULTS = HERE.parents[1] / "results"
BASES = set("ACGT")


def phase(calls_list, sites, true_combos):
    """calls_list: per haplotype {site: base}; true_combos: per adjacent pair index, the set of true combos."""
    calls = correct = 0
    found = set()
    for c in calls_list:
        for i in range(len(sites) - 1):
            a, b = c.get(sites[i]), c.get(sites[i + 1])
            if a in BASES and b in BASES:
                calls += 1
                if (a, b) in true_combos[i]:
                    correct += 1
                    found.add((i, a, b))
    true = sum(len(s) for s in true_combos)
    return calls, correct, len(found), true, found


def write(rows, out):
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out}: {len(rows)} runs")


def two_haplotype():
    mh = RESULTS / "minor_haplotypes"
    truth = {}
    with open(mh / "rvhaplo_truth_minsites80.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            lib = f"div{float(r['divergence']):g}_minor{100 * float(r['minor_frac']):g}_{r['acc']}"
            truth[(lib, r["arm"])] = r
    rows = []
    for d in sorted(glob.glob(str(mh / "rvhaplo" / "*" / "*_acc0*"))):
        arm, name = os.path.basename(os.path.dirname(d)), os.path.basename(d)
        lib = name.rsplit("_", 1)[0]
        data = mh / "data" / lib
        var0 = list(read_fasta(data / "fragments.fa.ref.fa").values())[0]
        snps = {}
        with open(data / "fragments.fa.snps.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                snps[int(r["pos"])] = (r["major"], r["minor"])
        sites = sorted(snps)
        combos = [{(snps[s][0], snps[t][0]), (snps[s][1], snps[t][1])} for s, t in zip(sites, sites[1:])]
        fa = Path(d) / "runs" / "var0" / "rvhaplo_haplotypes.fasta"
        haps = read_fasta(fa) if fa.exists() else {}
        calls_list = [site_calls(seq, var0, snps)[3] for seq in haps.values()]
        n, ok, rec, true, found = phase(calls_list, sites, combos)
        minor = {(i, snps[sites[i]][1], snps[sites[i + 1]][1]) for i in range(len(sites) - 1)}
        t = truth.get((name, arm), {})
        nh = int(t.get("haplotypes") or 0)
        v0, v1 = int(t.get("var0") or 0), int(t.get("var1") or 0)
        rows.append(dict(library=name, arm=arm, haplotypes=len(haps), phase_calls=n, phase_correct=ok,
                         phase_precision=round(ok / n, 4) if n else "", phase_true=true, phase_recovered=rec,
                         phase_recall=round(rec / true, 4) if true else "",
                         minor_phase_recall=round(len(found & minor) / len(minor), 4) if minor else "",
                         hap_recall=((v0 > 0) + (v1 > 0)) / 2,
                         hap_precision=round((v0 + v1) / nh, 4) if nh else ""))
    write(rows, mh / "phasing_accuracy.tsv")


def seven_strain():
    root = RESULTS / "devider_hiv7"
    ref = hiv.fasta(hiv.DATA / "reference.fasta")[hiv.REFERENCE]
    true = hiv.fasta(hiv.DATA / "truth.fasta")
    vec = {g: hiv.projected(s, ref)[0] for g, s in true.items()}
    sites = [p for p in range(len(ref)) if all(v.get(p) in BASES for v in vec.values())
             and len({v[p] for v in vec.values()}) > 1]
    combos = [{(vec[g][s], vec[g][t]) for g in hiv.GENOMES} for s, t in zip(sites, sites[1:])]
    matches = {}
    for f in ("rvhaplo_matches.tsv", "rvhaplo_depth_matches.tsv"):
        with open(root / f) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                matches.setdefault((r["condition"], r["arm"]), []).append(r)
    rows = []
    for d in sorted(root.glob("pcr_acc0*_s20*")):
        for run in sorted((d / "rvhaplo").glob("*/runs/" + hiv.REFERENCE)):
            arm = run.parents[1].name
            fa = run / "rvhaplo_haplotypes.fasta"
            haps = hiv.fasta(fa) if fa.exists() else {}
            calls_list = [hiv.projected(s, ref)[0] for s in haps.values()]
            n, ok, rec, ntrue, _ = phase(calls_list, sites, combos)
            m = matches.get((d.name, arm), [])
            matched = sum(1 for r in m if r["matched_truth"])
            seq_ok = sum(1 for r in m if float(r["snp_error"]) <= 0.10)
            rows.append(dict(condition=d.name, arm=arm, haplotypes=len(haps), phase_calls=n, phase_correct=ok,
                             phase_precision=round(ok / n, 4) if n else "", phase_true=ntrue, phase_recovered=rec,
                             phase_recall=round(rec / ntrue, 4) if ntrue else "",
                             hap_recall=round(matched / 7, 4), hap_precision=round(matched / len(m), 4) if m else "",
                             seq_precision=round(seq_ok / len(m), 4) if m else ""))
    write(rows, root / "phasing_accuracy.tsv")


if __name__ == "__main__":
    two_haplotype()
    seven_strain()
