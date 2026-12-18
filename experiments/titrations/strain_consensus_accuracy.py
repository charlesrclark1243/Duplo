#!/usr/bin/env python3
"""Sequencing accuracy of the serum reads against a consensus of each replicate's own strain
(Supplementary Note S9), so that the strain's divergence from MN073106.1 does not count as read error.

  pick     <primary.bam> <n_cons> <n_reads> <seed> <out prefix>
           seeded random, disjoint choice of read names: <prefix>.cons.txt (reads for samtools consensus)
           and <prefix>.reads.txt (reads to score)
  score    <MN073106.1 fasta> <out tsv> <label>=<consensus fasta>:<primary.bam>:<reads.txt> ...
           per replicate: the consensus's divergence from MN073106.1 (edlib global edit distance over the
           reference length, and the share of edits that are substitutions), and the median identity of the
           chosen reads to the consensus, 1 - edit distance / read length (edlib infix, the paper's
           Equation 2 as in consensus_vs_members_ed.py, which counts any unaligned read end as error), and
           the median sequencing accuracy of the same reads realigned to the consensus with minimap2
           (matches over alignment columns, 1 - NM / (M + I + D), the aligned part only); between
           replicates, the pairwise divergence of the consensus sequences.
Written 2026-12-18; the numbers were first computed by hand.
"""
import random
import statistics
import sys

import edlib
import pysam


def fasta(path):
    return "".join(l.strip().upper() for l in open(path) if not l.startswith(">"))


def pick(bam, n_cons, n_reads, seed, prefix):
    names = sorted({r.query_name for r in pysam.AlignmentFile(bam) if not (r.is_secondary or r.is_supplementary or r.is_unmapped)})
    rng = random.Random(int(seed))
    chosen = rng.sample(names, int(n_cons) + int(n_reads))
    open(f"{prefix}.cons.txt", "w").write("\n".join(sorted(chosen[:int(n_cons)])) + "\n")
    open(f"{prefix}.reads.txt", "w").write("\n".join(sorted(chosen[int(n_cons):])) + "\n")


def divergence(a, b):
    r = edlib.align(a, b, mode="NW", task="path")
    ops = edlib.getNiceAlignment(r, a, b)["matched_aligned"]
    subs = ops.count(".")
    return r["editDistance"] / len(b), (subs / r["editDistance"]) if r["editDistance"] else 0.0


def score(ref_path, out, specs):
    ref = fasta(ref_path)
    cons, rows = {}, []
    for spec in specs:
        label, rest = spec.split("=", 1)
        cfa, bam, names, realn = rest.split(":")
        cons[label] = fasta(cfa)
        keep = set(open(names).read().split())
        ident = []
        for r in pysam.AlignmentFile(bam):
            if r.is_secondary or r.is_supplementary or r.query_name not in keep:
                continue
            seq = r.query_sequence.upper()  # as aligned to the + strand of the reference
            ed = edlib.align(seq, cons[label], mode="HW", task="distance")["editDistance"]
            ident.append(max(0.0, 1.0 - ed / len(seq)))
        acc = []
        for r in pysam.AlignmentFile(realn):
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            cols = sum(n for op, n in r.cigartuples if op in (0, 1, 2, 7, 8))
            acc.append(1.0 - r.get_tag("NM") / cols)
        div, sub = divergence(cons[label], ref)
        rows.append((label, len(cons[label]), f"{div:.4f}", f"{sub:.3f}", len(ident), f"{statistics.median(ident):.4f}",
                     len(acc), f"{statistics.median(acc):.4f}"))
    with open(out, "w") as fh:
        fh.write("replicate\tconsensus_length\tdivergence_from_MN073106.1\tsubstitution_share\treads_scored\tmedian_identity\treads_realigned\tmedian_aligned_accuracy\n")
        for row in rows:
            fh.write("\t".join(map(str, row)) + "\n")
        labels = sorted(cons)
        for i, a in enumerate(labels):
            for b in labels[i + 1:]:
                fh.write(f"# between {a} and {b}: divergence {divergence(cons[a], cons[b])[0]:.4f}\n")


if __name__ == "__main__":
    if sys.argv[1] == "pick":
        pick(*sys.argv[2:7])
    elif sys.argv[1] == "score":
        score(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        sys.exit(__doc__)
