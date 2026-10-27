#!/usr/bin/env python3
"""Distinct molecules each arm keeps, and the surplus sequences from split families, on the nine
PCR libraries of the seven-strain mixture (reviewer, 2026-10-22: measure, from the truth labels,
why Duplo keeps two to four times as many reads as Picard MarkDuplicates).

Output sequences ("units") follow score_minor.py and the main text's Section 5.4.5: a Duplo cluster
(its consensus) or an unclustered read (key "-1" of sample_clusters.json), each read Picard
MarkDuplicates kept, or each read before deduplication. A unit stands for its majority parent
molecule (truth.tsv dup_family), ties shared. Per arm and library:
  molecules    parents sequenced (reads in the library)
  represented  parents that at least one unit stands for
  merged       molecules - represented: parents whose every read sits in a unit another parent
               dominates, or, for Picard, whose every read was flagged
  units        output sequences
  surplus      units - represented: sequences beyond one per represented parent, from split families
  surplus_same_strand
               units - (parent, strand) pairs the units stand for: the surplus that would remain if
               each parent's units on opposite strands were merged; surplus - surplus_same_strand is
               the surplus from copies read from the opposite strand. A unit's strand is that of the
               majority of its parent's reads in it, from mix_strands.py's flipped_ids.txt
  unclustered  units that are single reads Duplo placed in no cluster (Duplo arms only)
  mixed_strand units holding reads of both strands (Duplo arms only)
The *_aligned columns repeat these over the units RVHaplo was
given: those with a primary alignment to OR483991.1 in its BAM (rvhaplo/<arm>/bam). A Duplo cluster
is matched to its consensus record by name (<representative>_cons<size>).

Two further arms are the depth control's seeded random subsamples (slurm/synthetic/depth_control.sh):
raw_at_duplo, reads before deduplication at the size of Duplo's output, and duplo_at_picard, Duplo's
output sequences at the size of the reads Picard MarkDuplicates kept.

Inputs per library directory <root>/<library>/: truth.tsv, reads.fq.gz.tmp.flipped_ids.txt,
duplo/<library>/sample_clusters.json and sample_dedup.fastq.gz, picard_kept.fq.gz,
rvhaplo/<arm>/subsample.fq.gz for the two subsampled arms, and rvhaplo/<arm>/bam/OR483991.1.bam
(benchmark.py and slurm/synthetic/devider_hiv_{prepare,rvhaplo}.sh, depth_control.sh). Supplementary Table S32 reads the *_aligned columns
(make_supplement_tables.py table_hiv7).

  molecules_kept.py [--root results/devider_hiv7] [--out <root>/molecules_kept.tsv]
"""
import argparse
import collections
import csv
import gzip
import json
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[3] / "results/devider_hiv7"
REFERENCE = "OR483991.1"


def fastq_names(path):
    with gzip.open(path, "rt") as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                yield line[1:].split()[0]


def aligned_names(bam):
    with pysam.AlignmentFile(bam) as f:
        return {r.query_name for r in f if not (r.is_secondary or r.is_supplementary or r.is_unmapped)}


def strand_pairs(units, parent, flipped):
    pairs = set()
    for u in units:
        counts = collections.Counter(parent[r] for r in u)
        top = max(counts.values())
        for p in (p for p, n in counts.items() if n == top):
            st = collections.Counter(r in flipped for r in u if parent[r] == p)
            pairs.add((p, st.most_common(1)[0][0]))
    return pairs


def represented(units, parent):
    rep = set()
    for u in units:
        counts = collections.Counter(parent[r] for r in u)
        top = max(counts.values())
        rep.update(p for p, n in counts.items() if n == top)
    return rep


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=ROOT, help="results directory of the seven-strain benchmark")
    ap.add_argument("--out", type=Path, help="output TSV (default <root>/molecules_kept.tsv)")
    a = ap.parse_args()
    rows = []
    libs = sorted(a.root.glob("pcr_acc0*_s20*"))
    assert libs, f"no pcr_* libraries under {a.root}"
    for d in libs:
        c = d.name
        parent = {}
        with open(d / "truth.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                parent[r["read_id"]] = r["dup_family"]
        flipped = set(open(d / "reads.fq.gz.tmp.flipped_ids.txt").read().split())
        clusters = json.load(open(d / "duplo" / c / "sample_clusters.json"))
        duplo_units = ([list(m) for k, m in clusters.items() if str(k) != "-1"]
                       + [[r] for r in clusters.get("-1", [])])
        out_names = set(fastq_names(d / "duplo" / c / "sample_dedup.fastq.gz"))
        assert len(duplo_units) == len(out_names), (c, len(duplo_units), len(out_names))
        duplo_names = []
        for u in duplo_units:
            hit = [f"{r}_cons{len(u)}" for r in u if f"{r}_cons{len(u)}" in out_names] if len(u) > 1 else u
            assert len(hit) == 1, (c, u[:3])
            duplo_names.append(hit[0])
        by_name = dict(zip(duplo_names, duplo_units))
        unclustered = set(clusters.get("-1", []))
        raw_sub = list(fastq_names(d / "rvhaplo" / "raw_at_duplo" / "subsample.fq.gz"))
        duplo_sub = list(fastq_names(d / "rvhaplo" / "duplo_at_picard" / "subsample.fq.gz"))
        arms = {  # arm: (units, output name of each unit)
            "pre_dedup": ([[r] for r in parent], list(parent)),
            "raw_at_duplo": ([[r] for r in raw_sub], raw_sub),
            "duplo": (duplo_units, duplo_names),
            "duplo_at_picard": ([by_name[n] for n in duplo_sub], duplo_sub),
            "picard": ([[r] for r in fastq_names(d / "picard_kept.fq.gz")], None),
        }
        arms["picard"] = (arms["picard"][0], [u[0] for u in arms["picard"][0]])
        molecules = len(set(parent.values()))
        for arm, (units, names) in arms.items():
            al = aligned_names(d / "rvhaplo" / arm / "bam" / f"{REFERENCE}.bam")
            kept = [u for u, n in zip(units, names) if n in al]
            row = dict(library=c, arm=arm, molecules=molecules)
            for suffix, us in (("", units), ("_aligned", kept)):
                rep = represented(us, parent)
                duplo_arm = arm.startswith("duplo")
                row.update({f"represented{suffix}": len(rep), f"merged{suffix}": molecules - len(rep),
                            f"units{suffix}": len(us), f"surplus{suffix}": len(us) - len(rep),
                            f"surplus_same_strand{suffix}": len(us) - len(strand_pairs(us, parent, flipped)),
                            f"unclustered{suffix}": sum(len(u) == 1 and u[0] in unclustered for u in us)
                            if duplo_arm else "",
                            f"mixed_strand{suffix}": sum(len({r in flipped for r in u}) > 1 for u in us)
                            if duplo_arm else ""})
            rows.append(row)
    out = a.out or a.root / "molecules_kept.tsv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out}: {len(libs)} libraries x {len(rows) // len(libs)} arms")


if __name__ == "__main__":
    main()
