#!/usr/bin/env python3
"""Score Picard MarkDuplicates run with its both-ends rule for single-end reads (reviewer, 2026-10-26:
Picard can use the 3' end of unpaired reads, so "no tested tool groups single-end reads by both
ends" holds only for the defaults we ran).

Picard 3.5.0 uses the end of a single-end read only in flow mode (FLOW_MODE=true
FLOW_USE_END_IN_UNPAIRED_READS=true), with FLOW_UNPAIRED_START_UNCERTAINTY and
FLOW_UNPAIRED_END_UNCERTAINTY as position tolerances; slurm/synthetic/picard_flow_ends.sh runs it with both at
5 bp, the tolerance of both_ends_coord.py's both_w5 grouping, and with both at 0 (exact ends).
Picard writes its duplicate-set tags (DS/DI) only for read pairs, so its groups cannot be read back
and only read-level scores are available from its flags. To carry over the pair-level scores of
Supplementary Table S25, this also compares the reads Picard flagged with the reads
both_ends_coord.py marks on the same input alignment: exact ends against both_exact, and 5 bp
against both_w5. On a test alignment (2026-10-26), default Picard flagged exactly the reads of the
5' key, exact-ends flow mode exactly those of both_exact, and the 5 bp variant 0.90 of both_w5's
by Jaccard index, since Picard groups within the tolerance differently.

Per (library, accuracy, reference), one row per marker, scored on on-target reads exactly as the
benchmark scores the coordinate-based tools (score_full_1m.read_level):
  picard_default      Picard at its defaults (5' position and strand), from its 0x400 flags
  picard_flow_both0   Picard in flow mode with both ends, exact, from its 0x400 flags
  picard_flow_both5   Picard in flow mode with both ends, 5 bp tolerance, from its 0x400 flags
  both_exact, both_w5 both_ends_coord.py's same-strand both-ends groupings on the input alignment
and, for each flow-mode run against its both_ends_coord.py counterpart, the Jaccard index of the two
sets of marked on-target reads.

  picard_flow_ends.py --truth acc090/truth.tsv --input acc090.sorted.bam --default acc090.default.bam \\
      --flow0 acc090.flow0.bam --flow acc090.flow.bam --label "s2026 acc090 complete" --tsv out.tsv
"""
import argparse
import os
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from both_ends_coord import groups_by_key, groups_window, read_alignments  # noqa: E402
from score_full_1m import load_truth, read_level, sizes  # noqa: E402


def flagged(bam):
    """Primary records Picard marked as duplicates (0x400)."""
    with pysam.AlignmentFile(bam, "rb") as b:
        return {r.query_name for r in b
                if r.is_duplicate and not (r.is_secondary or r.is_supplementary or r.is_unmapped)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--input", required=True, help="the sorted alignment Picard was given")
    ap.add_argument("--default", required=True, help="Picard's output at its defaults")
    ap.add_argument("--flow0", required=True, help="Picard's output in flow mode with both ends, exact")
    ap.add_argument("--flow", required=True, help="Picard's output in flow mode with both ends, 5 bp")
    ap.add_argument("--label", required=True, help="space-separated: library accuracy reference")
    ap.add_argument("--tsv", required=True)
    a = ap.parse_args()

    fam, ftype = load_truth(a.truth)
    keep = lambda r: ftype.get(r) == "TELSEQ"          # noqa: E731  on-target reads, as Tables S2-S4
    size = sizes(fam, keep)
    recs = read_alignments(a.input)
    marked = {
        "picard_default": flagged(a.default),
        "picard_flow_both0": flagged(a.flow0),
        "picard_flow_both5": flagged(a.flow),
        "both_exact": {r for m in groups_by_key(recs, lambda x: (x[1], x[2], x[3], x[4])) for r in m[1:]},
        "both_w5": {r for m in groups_window(recs, 5) for r in m[1:]},
    }
    on = {k: {r for r in v if keep(r)} for k, v in marked.items()}
    jac = {}
    for flow, ours in (("picard_flow_both0", "both_exact"), ("picard_flow_both5", "both_w5")):
        f, b = on[flow], on[ours]
        jac[flow] = len(f & b) / len(f | b) if f | b else float("nan")
    new = not os.path.exists(a.tsv)
    with open(a.tsv, "a") as o:
        if new:
            o.write("library\taccuracy\treference\tmarker\tmarked_ontarget\tread_P\tread_R\tread_F1\t"
                    "jaccard_vs_ours\n")
        for name, m in marked.items():
            rp, rr, rf = read_level(m, fam, size, keep)
            j = f"{jac[name]:.4f}" if name in jac else ""
            o.write("\t".join(a.label.split() + [name, str(len(on[name]))]
                              + [f"{v:.4f}" for v in (rp, rr, rf)] + [j]) + "\n")
            print(a.label, name, f"marked {len(on[name])}  read P {rp:.3f} R {rr:.3f} F1 {rf:.3f} {j}", flush=True)


if __name__ == "__main__":
    main()
