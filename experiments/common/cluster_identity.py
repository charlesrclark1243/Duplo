#!/usr/bin/env python3
"""Within-cluster identity of each method's duplicate groups (advisor, 2026-11-03: "if you calculate the
average ANI over the clusters, do we win at all?"). For every group of two or more reads that a method
calls copies of one molecule, the identity of its member pairs is computed with edlib, and averaged per
group; groups are then averaged per method. Higher means the group's reads are more alike, i.e. more
plausibly copies of one molecule. No ground truth is needed, so it runs on real data.

Groups:
  duplo     Duplo's final clusters ({sample}_clusters.json; cluster -1, the unclustered reads, skipped)
  picard    the coordinate groups Picard MarkDuplicates and SAMtools markdup mark within: primary
            alignments sharing reference, strand and clipping-adjusted 5' position (as
            experiments/synthetic/score_full_1m.py reconstructs them from the sorted BAM)
Identity of a pair (both on the same strand: a read whose group mate aligned to the other strand is
compared reverse-complemented, the better of the two orientations kept):
  eq1       the paper's Equation 1: 1 - edit distance / longer length, global alignment (edlib NW): a
            length difference counts against it
  ani       the shorter read aligned within the longer (edlib HW): 1 - edit distance / shorter length, an
            identity over the aligned region only, as average nucleotide identity is
  samtools  (with --marked-dir) the groups SAMtools markdup made, from its own output: each flagged
            duplicate's do tag (samtools markdup -t) names the read kept for its group
With --marked-dir, each sample's BAMs marked by Picard MarkDuplicates ({s}.picard.bam) and by SAMtools
markdup -t ({s}.samtools.bam) are read instead of --bam-dir. Picard does not tag its duplicate sets for
single-end reads (TAG_DUPLICATE_SET_MEMBERS is ignored), so its groups stay the coordinate groups above,
checked against its flags: a coordinate group that is one of Picard's sets has exactly one read Picard did
not flag, and the groups failing that are counted and printed.
Scope: all of each method's groups, and only the groups whose reads all have a primary alignment in the
Picard BAM (the reads both methods could group). Every group is scored (--max-groups 0; a cap would weight
samples equally rather than by their groups, user, 2026-11-03). A group's identity is the mean over all its
pairs when it has at most --max-pairs of them (every group of up to 10 reads at the default 45), otherwise
over --max-pairs distinct pairs drawn at random (seeded), which estimates the same mean without bias.
Means are reported per group (each group once) and per read (each group weighted by its size).
Baseline: random pairs of aligned reads from one sample, not grouped by either method (the identity of
unrelated reads of the sample), up to --baseline-pairs pairs.
Writes <out>/groups.tsv (one row per group) and prints the mean by method, scope and group size.
  cluster_identity.py --samples SRR28475878,... [--duplo-dir results/oral_samples]
      [--bam-dir results/experiments/oral/oral_samples/picard] [--reads results/oral_samples/{s}_trimmed.fastq.gz]
      [--out results/cluster_identity/oral]
  cluster_identity.py --summarize results/cluster_identity/oral/part*/groups.tsv   (pool runs; adds the
      per-sample comparison: samples where Duplo's mean group identity is above Picard's)
"""
import argparse
import collections
import csv
import gzip
import json
import os
import random
import statistics

import edlib
import pysam

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rc(s):
    return s.translate(COMP)[::-1]


def coord_groups(bam, flagged=None):
    """(groups of two or more, aligned reads); the reads flagged 0x400 are added to flagged if given."""
    g, aligned = collections.defaultdict(list), set()
    with pysam.AlignmentFile(bam, "rb") as b:
        for r in b:
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            aligned.add(r.query_name)
            if flagged is not None and r.is_duplicate:
                flagged.add(r.query_name)
            cig = r.cigartuples
            if r.is_reverse:
                pos = r.reference_end + (cig[-1][1] if cig and cig[-1][0] in (4, 5) else 0)
                k = (r.reference_id, pos, "-")
            else:
                pos = r.reference_start - (cig[0][1] if cig and cig[0][0] in (4, 5) else 0)
                k = (r.reference_id, pos, "+")
            g[k].append(r.query_name)
    return [m for m in g.values() if len(m) >= 2], aligned


def samtools_groups(bam):
    """SAMtools markdup's groups: each flagged primary read's do tag names its group's kept read."""
    g = collections.defaultdict(list)
    with pysam.AlignmentFile(bam, "rb") as b:
        for r in b:
            if r.is_duplicate and not (r.is_unmapped or r.is_secondary or r.is_supplementary) and r.has_tag("do"):
                g[r.get_tag("do")].append(r.query_name)
    return [[k] + v for k, v in g.items()]


def pairs(m, k, rng):
    """Every pair of m if there are at most k, otherwise k distinct pairs drawn at random."""
    n = len(m)
    if n * (n - 1) // 2 <= k:
        return [(m[i], m[j]) for i in range(n) for j in range(i + 1, n)]
    out = set()
    while len(out) < k:
        i, j = rng.sample(range(n), 2)
        out.add((min(i, j), max(i, j)))
    return [(m[i], m[j]) for i, j in sorted(out)]


def identity(a, b):
    """(eq1, ani) of two reads, the better orientation of b."""
    best = None
    for bb in (b, rc(b)):
        nw = edlib.align(a, bb, mode="NW", task="distance")["editDistance"]
        s, l = (a, bb) if len(a) <= len(bb) else (bb, a)
        hw = edlib.align(s, l, mode="HW", task="distance")["editDistance"]
        v = (max(0.0, 1 - nw / max(len(a), len(bb))), max(0.0, 1 - hw / len(s)))
        if best is None or v[1] > best[1]:
            best = v
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples")
    ap.add_argument("--summarize", nargs="+", help="groups.tsv files to pool and summarize instead of computing")
    ap.add_argument("--duplo-dir", default="results/oral_samples")
    ap.add_argument("--bam-dir", default="results/experiments/oral/oral_samples/picard")
    ap.add_argument("--marked-dir", help="{s}.picard.bam and {s}.samtools.bam, marked by each tool (adds samtools)")
    ap.add_argument("--reads", default="results/oral_samples/{s}_trimmed.fastq.gz")
    ap.add_argument("--max-groups", type=int, default=0, help="groups per method and sample (0: all)")
    ap.add_argument("--max-pairs", type=int, default=45, help="pairs per group: all if it has at most this many")
    ap.add_argument("--baseline-pairs", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--out", default="results/cluster_identity/oral")
    a = ap.parse_args()
    if a.summarize:
        rows = []
        for p in a.summarize:
            for r in csv.reader(open(p), delimiter="\t"):
                if r[0] != "sample":
                    rows.append([r[0], r[1], int(r[2]), int(r[3]), int(r[4]), float(r[5]), float(r[6])])
        return report(rows)
    os.makedirs(a.out, exist_ok=True)
    out = open(os.path.join(a.out, "groups.tsv"), "w", newline="")
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "method", "all_aligned", "size", "pairs", "eq1", "ani"])
    rows = []
    for s in a.samples.split(","):
        rng = random.Random(f"{a.seed}{s}")
        d = json.load(open(os.path.join(a.duplo_dir, f"{s}_clusters.json")))
        groups = {"duplo": [m for c, m in d.items() if str(c) != "-1" and len(m) >= 2]}
        if a.marked_dir:
            flagged = set()
            groups["picard"], aligned = coord_groups(os.path.join(a.marked_dir, f"{s}.picard.bam"), flagged)
            bad = sum(sum(x not in flagged for x in m) != 1 for m in groups["picard"])
            groups["samtools"] = samtools_groups(os.path.join(a.marked_dir, f"{s}.samtools.bam"))
            print(f"{s}: Picard flagged {len(flagged)}; coordinate groups {len(groups['picard'])}, "
                  f"{sum(len(m) - 1 for m in groups['picard'])} reads beyond one per group, "
                  f"{bad} groups without exactly one unflagged read; SAMtools groups {len(groups['samtools'])}", flush=True)
        else:
            groups["picard"], aligned = coord_groups(os.path.join(a.bam_dir, f"{s}.sorted.bam"))
        grouped = {r for m in groups["duplo"] + groups["picard"] for r in m}
        pick = {}
        for meth, gs in groups.items():
            if a.max_groups:
                gs = rng.sample(gs, min(a.max_groups, len(gs)))
            pick[meth] = [(m, pairs(m, a.max_pairs, rng)) for m in gs]
        pool = sorted(aligned - grouped)
        base = [tuple(rng.sample(pool, 2)) for _ in range(a.baseline_pairs)] if len(pool) >= 2 else []
        need = {x for meth in pick for _, ps in pick[meth] for p in ps for x in p} | {x for p in base for x in p}
        seqs = {}
        with gzip.open(a.reads.format(s=s), "rt") as f:
            for i, line in enumerate(f):
                if i % 4 == 0:
                    name = line[1:].split()[0]
                elif i % 4 == 1 and name in need:
                    seqs[name] = line.strip()
        missing = need - set(seqs)
        if missing:
            print(f"{s}: {len(missing)} reads not in {a.reads.format(s=s)}; their pairs are skipped")
        for meth in pick:
            for m, ps in pick[meth]:
                v = [identity(seqs[x], seqs[y]) for x, y in ps if x in seqs and y in seqs]
                if not v:
                    continue
                r = [s, meth, int(all(x in aligned for x in m)), len(m), len(v),
                     round(statistics.mean(x for x, _ in v), 4), round(statistics.mean(y for _, y in v), 4)]
                w.writerow(r)
                rows.append(r)
        v = [identity(seqs[x], seqs[y]) for x, y in base if x in seqs and y in seqs]
        if v:
            r = [s, "random_pairs", 1, 2, len(v), round(statistics.mean(x for x, _ in v), 4),
                 round(statistics.mean(y for _, y in v), 4)]
            w.writerow(r)
            rows.append(r)
        out.flush()
        print(f"{s}: groups " + ", ".join(f"{k} {len(v)}" for k, v in groups.items()) + "; scored "
              + " / ".join(str(len(v)) for v in pick.values()), flush=True)
    out.close()
    report(rows)


def report(rows):
    def summary(sel, label):
        g = [r for r in rows if sel(r)]
        if not g:
            return
        w = sum(r[3] for r in g)
        print(f"{label:44s} {len(g):8d} groups {w:9d} reads  per group: eq1 {statistics.mean(r[5] for r in g):.3f} "
              f"ani {statistics.mean(r[6] for r in g):.3f}  per read: eq1 {sum(r[3] * r[5] for r in g) / w:.3f} "
              f"ani {sum(r[3] * r[6] for r in g) / w:.3f}  (median {statistics.median(r[5] for r in g):.3f} / "
              f"{statistics.median(r[6] for r in g):.3f})")
    methods = [m for m in ("duplo", "picard", "samtools") if any(r[1] == m for r in rows)]
    print()
    for meth in methods:
        summary(lambda r: r[1] == meth, f"{meth}, all groups")
        summary(lambda r: r[1] == meth and r[2] == 1, f"{meth}, groups of aligned reads")
        for lo, hi, lab in ((2, 2, "2"), (3, 5, "3-5"), (6, 20, "6-20"), (21, 10 ** 9, ">20")):
            summary(lambda r: r[1] == meth and r[2] == 1 and lo <= r[3] <= hi, f"  {meth}, aligned, size {lab}")
    summary(lambda r: r[1] == "random_pairs", "random pairs of ungrouped aligned reads")
    for other in methods[1:]:
        per_sample(rows, other)


def per_sample(rows, other):
    print(f"\nPer sample (groups of aligned reads): samples where Duplo's mean group identity is above / below {other}'s")
    for k, lab in ((5, "eq1"), (6, "ani")):
        by = collections.defaultdict(dict)
        for meth in ("duplo", other):
            per = collections.defaultdict(list)
            for r in rows:
                if r[1] == meth and r[2] == 1:
                    per[r[0]].append(r[k])
            for smp, v in per.items():
                if len(v) >= 10:
                    by[smp][meth] = statistics.mean(v)
        both = [v for v in by.values() if len(v) == 2]
        if both:
            diff = [v["duplo"] - v[other] for v in both]
            print(f"  {lab}: {len(both)} samples, Duplo above in {sum(d > 0 for d in diff)}, below in "
                  f"{sum(d < 0 for d in diff)}; median difference {statistics.median(diff):+.3f}")


if __name__ == "__main__":
    main()
