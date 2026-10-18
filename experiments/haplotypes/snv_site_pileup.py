#!/usr/bin/env python3
"""Do the variable sites RVHaplo finds only after Duplo carry a real minor allele?

RVHaplo found more variable (SNV) sites on Duplo's serum output than on size-matched subsets of the
other tools' output. A real low-frequency variant should be present in the reads before
deduplication, carry the same alternative base at every dilution of one sample, and do so on both
strands; a systematic nanopore error is often strand-specific. For each dilution point this piles up
a BAM at four classes of position on the reference RVHaplo used:

  duplo_only    sites in Duplo's rvhaplo_snv.txt but not the size-matched Picard arm's
  shared        sites in both
  other_only    sites in the size-matched Picard arm's only
  random        --random positions drawn uniformly (background)

and writes, per site: depth and the share of the most frequent non-reference base, on each strand.
With --split-reads (Duplo's own output), consensus reads (name ending in _consN) and unclustered reads
are reported separately, to show which of them carry the alternative base. RVHaplo's site positions
are written at 1-based and 0-based offsets (column `offset`), since the file does not state its
convention.

  snv_site_pileup.py --bam rep_bc.bam --ref MN073102.1.fasta --duplo-snv D/rvhaplo_snv.txt \
      --other-snv P/rvhaplo_snv.txt --label "apr03 bc01 raw" --out sites.tsv [--split-reads]
"""
import argparse
import os
import random
from collections import Counter

import pysam


def read_ref(path):
    name, seq = None, []
    for ln in open(path):
        if ln.startswith(">"):
            name = ln[1:].split()[0]
        else:
            seq.append(ln.strip().upper())
    return name, "".join(seq)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--duplo-snv", required=True)
    ap.add_argument("--other-snv", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--random", type=int, default=300)
    ap.add_argument("--min-bq", type=int, default=0)
    ap.add_argument("--split-reads", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ref_name, ref = read_ref(a.ref)
    d = set(map(int, open(a.duplo_snv).read().split()))
    o = set(map(int, open(a.other_snv).read().split()))
    rnd = set(random.Random(1).sample(range(200, len(ref) - 200), a.random))
    classes = {"duplo_only": d - o, "shared": d & o, "other_only": o - d, "random": rnd}
    groups = ("consensus", "unclustered") if a.split_reads else ("all",)
    new = not os.path.exists(a.out)
    with pysam.AlignmentFile(a.bam) as bam, open(a.out, "a") as out:
        if new:
            out.write("label\treads\tclass\tsite\toffset\tref_base\talt_base\tdepth_fwd\tdepth_rev\t"
                      "alt_frac_fwd\talt_frac_rev\talt_frac\n")
        for cls, sites in classes.items():
            for site in sorted(sites):
                for offset in ((1, 0) if cls != "random" else (0,)):
                    pos = site - offset                       # 0-based reference position
                    if not 0 <= pos < len(ref):
                        continue
                    cnts = {g: {False: Counter(), True: Counter()} for g in groups}
                    for col in bam.pileup(ref_name, pos, pos + 1, truncate=True, min_base_quality=a.min_bq,
                                          stepper="nofilter", max_depth=10 ** 8):
                        for pr in col.pileups:
                            if pr.is_del or pr.is_refskip:
                                continue
                            name = pr.alignment.query_name
                            g = ("consensus" if "_cons" in name else "unclustered") if a.split_reads else "all"
                            cnts[g][pr.alignment.is_reverse][pr.alignment.query_sequence[pr.query_position]] += 1
                    rb = ref[pos]
                    for g, cnt in cnts.items():
                        alt = Counter()
                        for strand in (False, True):
                            for b, n in cnt[strand].items():
                                if b != rb:
                                    alt[b] += n
                        ab = alt.most_common(1)[0][0] if alt else "N"
                        df, dr = sum(cnt[False].values()), sum(cnt[True].values())
                        ff = cnt[False][ab] / df if df else float("nan")
                        fr = cnt[True][ab] / dr if dr else float("nan")
                        ft = (cnt[False][ab] + cnt[True][ab]) / (df + dr) if df + dr else float("nan")
                        out.write(f"{a.label}\t{g}\t{cls}\t{site}\t{'1-based' if offset else '0-based'}\t{rb}\t{ab}\t"
                                  f"{df}\t{dr}\t{ff:.4f}\t{fr:.4f}\t{ft:.4f}\n")
    print(a.label, {k: len(v) for k, v in classes.items()})


if __name__ == "__main__":
    main()
