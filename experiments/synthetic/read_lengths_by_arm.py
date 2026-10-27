#!/usr/bin/env python3
"""Length and identity of the reads RVHaplo was given, per arm, on both known-answer haplotype tests
(reviewer, 2026-10-26: at equal read count RVHaplo did better on the reads Picard MarkDuplicates kept
than on Duplo's output, although both represented about as many molecules).

For every primary alignment in an arm's RVHaplo BAM: aligned length (query bases in the alignment,
clips excluded) and identity (1 - NM over match, insertion and deletion columns). One row per
(library, arm) with the read count and the medians.

  two-haplotype libraries   results/minor_haplotypes/rvhaplo/<arm>/<library>_<acc>/bam/var0.bam
                            -> results/minor_haplotypes/read_lengths.tsv
  seven-strain libraries    results/devider_hiv7/<condition>/rvhaplo/<arm>/bam/OR483991.1.bam
                            -> results/devider_hiv7/read_lengths.tsv

Arms: pre_dedup, raw_at_duplo, duplo, duplo_crop0, duplo_at_picard, picard (raw_at_duplo and
duplo_at_picard are the subsampled arms of slurm/synthetic/depth_control.sh; duplo_crop0 is Duplo with crop_len=0,
slurm/synthetic/crop0_ablation.sh, two-haplotype libraries only). An arm without a BAM is skipped.

  read_lengths_by_arm.py [--root <Duplo>/results]
"""
import argparse
import csv
import statistics
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2] / "results"
ARMS = ("pre_dedup", "raw_at_duplo", "duplo", "duplo_crop0", "duplo_at_picard", "picard")


def bam_stats(bam):
    lengths, ids = [], []
    with pysam.AlignmentFile(bam) as f:
        for r in f:
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            ops = r.get_cigar_stats()[0]
            lengths.append(r.query_alignment_length)
            ids.append(1 - r.get_tag("NM") / (ops[0] + ops[1] + ops[2]))
    return dict(reads=len(lengths), median_aligned_length=statistics.median(lengths),
                median_identity=round(statistics.median(ids), 4))


def write(rows, out):
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out}: {len(rows)} rows")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=ROOT)
    a = ap.parse_args()
    mh = a.root / "minor_haplotypes"
    libs = sorted(p.name for p in (mh / "rvhaplo" / "picard").iterdir())
    write([dict(library=lib, arm=arm, **bam_stats(mh / "rvhaplo" / arm / lib / "bam" / "var0.bam"))
           for lib in libs for arm in ARMS if (mh / "rvhaplo" / arm / lib / "bam" / "var0.bam").exists()],
          mh / "read_lengths.tsv")
    hv = a.root / "devider_hiv7"
    conds = sorted(p.name for p in hv.glob("pcr_acc0*_s20*"))
    write([dict(library=c, arm=arm, **bam_stats(hv / c / "rvhaplo" / arm / "bam" / "OR483991.1.bam"))
           for c in conds for arm in ARMS if (hv / c / "rvhaplo" / arm / "bam" / "OR483991.1.bam").exists()],
          hv / "read_lengths.tsv")


if __name__ == "__main__":
    main()
