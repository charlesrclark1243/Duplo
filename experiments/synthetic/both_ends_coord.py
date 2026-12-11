#!/usr/bin/env python3
"""Coordinate-based grouping by BOTH fragment ends of the actual alignment.

Reviewer question (2026-10): the oracle (oracle_coord.py, Supplementary Table S22) shows that grouping
by both TRUE fragment ends is far more precise than grouping by the 5' end alone. Would grouping by
both ends of the ACTUAL alignment, which needs no new tool, do as well? Three groupings of the primary
alignments in one BAM, each scored on on-target reads exactly as the benchmark scores the
coordinate-based tools (score_full_1m.read_level / pair_level):

  5prime     reference, strand and clipping-adjusted 5' position: the key Picard MarkDuplicates and
             SAMtools markdup use for single-end reads (a check: it should reproduce Table S2b-S4b)
  both_exact reference, strand, and both clipping-adjusted ends
  both_w5    reference and strand, with both ends within 5 bp, grouped greedily as the serum
             fragment-end classes are (read_metrics.distinct_ends, main-text Section 5.5)
  both_w5_anystrand  the same without the strand (added 2026-10-14 for the mixed-strand test)

Unaligned reads, and reads outside any group, are kept as themselves. Appends one row per grouping to
--tsv, with duplicate classification (score_full_1m.dup_class_level, dup_* columns, added 2026-12-01);
a --tsv written before then lacks those columns and is not appended to.

  both_ends_coord.py --truth acc090/truth.tsv --bam acc090.sorted.bam --label "s2026 acc090 complete" --tsv out.tsv
"""
import argparse
import os
import sys
from collections import defaultdict

import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_full_1m import dup_class_level, load_truth, pair_level, read_level, sizes  # noqa: E402


def unclipped_ends(r):
    cig = r.cigartuples or []
    s, e = r.reference_start, r.reference_end
    if cig and cig[0][0] in (4, 5):
        s -= cig[0][1]
    if cig and cig[-1][0] in (4, 5):
        e += cig[-1][1]
    return s, e


def read_alignments(bam):
    recs = []
    with pysam.AlignmentFile(bam, "rb") as b:
        for r in b:
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            s, e = unclipped_ends(r)
            strand = "-" if r.is_reverse else "+"
            five = e if r.is_reverse else s
            recs.append((r.query_name, r.reference_id, strand, s, e, five))
    return recs


def groups_by_key(recs, keyf):
    g = defaultdict(list)
    for rec in recs:
        g[keyf(rec)].append(rec[0])
    return [m for m in g.values() if len(m) >= 2]


def groups_window(recs, w, by_strand=True):
    """Greedy: reads sorted by start; a read joins the first open group (same reference, and strand
    unless by_strand is False, first start within w) whose end is within w of its own; otherwise it
    opens a group. A molecule's two ends are the same on either strand, so by_strand=False is the
    variant a both-ends rule would naturally use on reads from both strands."""
    by = defaultdict(list)
    for name, ref, strand, s, e, _ in recs:
        by[(ref, strand) if by_strand else ref].append((s, e, name))
    out = []
    for lst in by.values():
        lst.sort()
        opened = []                      # [first_start, first_end, members]
        for s, e, name in lst:
            while opened and s - opened[0][0] > w:
                g = opened.pop(0)
                if len(g[2]) >= 2:
                    out.append(g[2])
            for g in opened:
                if abs(e - g[1]) <= w:
                    g[2].append(name)
                    break
            else:
                opened.append([s, e, [name]])
        out.extend(g[2] for g in opened if len(g[2]) >= 2)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--label", required=True, help="space-separated: library accuracy reference")
    ap.add_argument("--tsv", required=True)
    a = ap.parse_args()

    fam, ftype = load_truth(a.truth)
    keep = lambda r: ftype.get(r) == "TELSEQ"          # noqa: E731  on-target reads, as Table S2b-S4b
    size = sizes(fam, keep)
    recs = read_alignments(a.bam)
    groupings = {
        "5prime": groups_by_key(recs, lambda x: (x[1], x[2], x[5])),
        "both_exact": groups_by_key(recs, lambda x: (x[1], x[2], x[3], x[4])),
        "both_w5": groups_window(recs, 5),
        "both_w5_anystrand": groups_window(recs, 5, by_strand=False),
    }
    hdr = ("library\taccuracy\treference\tgrouping\tread_P\tread_R\tread_F1\tpair_P\tpair_R\tpair_F1"
           "\tdup_P\tdup_R\tdup_F1\n")
    new = not os.path.exists(a.tsv)
    if not new:
        with open(a.tsv) as f:
            if f.readline() != hdr:
                raise SystemExit(f"{a.tsv} has an older header (no dup_* columns); write to a new file")
    with open(a.tsv, "a") as o:
        if new:
            o.write(hdr)
        for name, cl in groupings.items():
            marked = {r for m in cl for r in m[1:]}
            rp, rr, rf = read_level(marked, fam, size, keep)
            pp, pr, pf = pair_level(cl, fam, size, keep)
            dp, dr, df = dup_class_level(cl, fam, size, keep)
            o.write("\t".join(a.label.split() + [name] + [f"{v:.4f}" for v in (rp, rr, rf, pp, pr, pf, dp, dr, df)]) + "\n")
            print(a.label, name, f"read F1 {rf:.3f}  pair P {pp:.3f} F1 {pf:.3f}", flush=True)


if __name__ == "__main__":
    main()
