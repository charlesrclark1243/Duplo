#!/usr/bin/env python3
"""Score the coordinate-based deduplicators under one reference-degradation tier.

Uses the scoring functions of experiments/synthetic/score_full_1m.py unchanged, so the numbers
are directly comparable with the main benchmark: Picard, samtools markdup and FastDup share the
position-group partition from the sorted BAM (pair level), and each is scored on its own flagged
reads (read level).

It also records WHERE each scope's reads ended up, which is what degradation actually changes:
the fraction whose primary alignment is on the viral panel, on the host, or absent.

  score_degraded.py --dataset LIB --tier-dir DIR --tier NAME --panel-fai panel.fasta.fai \
      --accs acc090,acc095,acc099 --tsv out.tsv
  score_degraded.py --summarize tier1.tsv tier2.tsv ...     # print a combined table
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "synthetic"))
from score_full_1m import (SCOPES, clusters_bam, load_truth, marked_txt,  # noqa: E402
                           pair_level, read_level, sizes)

MARKERS = [("Picard", "picard"), ("samtools", "smdup"), ("FastDup", "fastdup")]
HDR = ["tier", "accuracy", "scope", "method", "pair_P", "pair_R", "pair_F1",
       "read_P", "read_R", "read_F1", "frac_viral", "frac_host", "frac_unmapped"]


def placement(bam, panel_ids):
    """read -> 'viral' | 'host' | 'unmapped', from primary records only."""
    import pysam
    out = {}
    with pysam.AlignmentFile(bam, "rb") as b:
        for r in b.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary:
                continue
            if r.is_unmapped:
                out[r.query_name] = "unmapped"
            else:
                out[r.query_name] = "viral" if r.reference_name in panel_ids else "host"
    return out


def score(a):
    panel_ids = {ln.split("\t")[0] for ln in open(a.panel_fai)}
    rows = []
    for acc in a.accs.split(","):
        fam, ftype = load_truth(os.path.join(a.dataset, acc, "truth.tsv"))
        bam = os.path.join(a.tier_dir, f"{acc}.sorted.bam")
        if not os.path.exists(bam):
            print(f"WARNING: {bam} missing, {acc} skipped", file=sys.stderr)
            continue
        groups = clusters_bam(bam)
        where = placement(bam, panel_ids)
        for scope, pred in SCOPES:
            keep = (lambda p: (lambda r: p(ftype, r)))(pred)
            size = sizes(fam, keep)
            reads = [r for r in fam if keep(r)]
            n = len(reads) or 1
            fr = {k: sum(1 for r in reads if where.get(r, "unmapped") == k) / n
                  for k in ("viral", "host", "unmapped")}
            pl = pair_level(groups, fam, size, keep)
            for label, infix in MARKERS:
                marked = marked_txt(os.path.join(a.tier_dir, f"{acc}.{infix}_dups.txt"))
                if marked is None:
                    continue
                rl = read_level(marked, fam, size, keep)
                rows.append([a.tier, acc, scope, label, *pl, *rl,
                             fr["viral"], fr["host"], fr["unmapped"]])
    with open(a.tsv, "w") as fh:
        fh.write("\t".join(HDR) + "\n")
        for r in rows:
            fh.write("\t".join(f"{x:.6f}" if isinstance(x, float) else str(x) for x in r) + "\n")
    print(f"wrote {len(rows)} rows -> {a.tsv}", file=sys.stderr)


def summarize(paths):
    rows = []
    for p in paths:
        with open(p) as fh:
            next(fh)
            rows += [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    # Picard, samtools and FastDup share one pair-level partition; show Picard's row per block.
    rows = [r for r in rows if r[3] == "Picard"]
    print(f"\n{'tier':6} {'acc':7} {'scope':10} {'pairP':>6} {'pairR':>6} {'pairF1':>6} "
          f"{'readP':>6} {'readR':>6} {'readF1':>6} {'viral':>6} {'host':>6} {'unmap':>6}")
    for r in rows:
        v = [float(x) for x in r[4:]]
        print(f"{r[0]:6} {r[1]:7} {r[2]:10} " + " ".join(f"{x:6.3f}" for x in v))
    print("\nPicard shown; samtools and FastDup share its pair-level partition and differ from it"
          "\nat read level only marginally (see the per-tier TSVs). viral/host/unmap: fraction of"
          "\nthe scope's reads whose primary alignment is on the viral panel, on the host, or absent.")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summarize", nargs="+", metavar="TSV")
    ap.add_argument("--dataset")
    ap.add_argument("--tier-dir")
    ap.add_argument("--tier")
    ap.add_argument("--panel-fai")
    ap.add_argument("--accs", default="acc090,acc095,acc099")
    ap.add_argument("--tsv")
    a = ap.parse_args()
    if a.summarize:
        summarize(a.summarize)
        return
    for k in ("dataset", "tier_dir", "tier", "panel_fai", "tsv"):
        if not getattr(a, k):
            ap.error(f"--{k.replace('_', '-')} is required unless --summarize")
    score(a)


if __name__ == "__main__":
    main()
