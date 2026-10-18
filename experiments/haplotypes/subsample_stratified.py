#!/usr/bin/env python3
"""Exact-size random subsample of a FASTQ, matched separately on target-aligned and other reads.

Size-matched control for the RVHaplo comparison. Matching only the total read count leaves the
number of reads on the haplotyping target free to differ several-fold between arms, and RVHaplo's
cost and output depend on that number. Here a tool's deduplicated reads are split by whether they
have a primary alignment to the target (the read IDs given by --aligned-ids, from
minimap2 -ax map-ont --secondary=no against MN073106.1, as in read_metrics.py), and exactly
--n-aligned reads are drawn from the aligned stratum and --n-other from the rest, without
replacement. A stratum smaller than its target is kept whole and reported as a shortfall.
Reads are written in their original order.

  subsample_stratified.py --in picard/bc01_dedup.fastq.gz --aligned-ids bc01.aligned.txt \
      --n-aligned 287660 --n-other 255884 --seed 1 --out sub.fastq.gz

Prints one tab-separated line: input, aligned available, other available, aligned drawn, other
drawn, seed, output, note.
"""
import argparse
import gzip
import random


def fastq_records(path):
    with gzip.open(path, "rt") as fh:
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                return
            if not rec[3]:
                raise ValueError(f"truncated FASTQ record in {path}")
            yield rec


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--aligned-ids", required=True, help="one read ID per line: reads with a primary target alignment")
    ap.add_argument("--n-aligned", type=int, required=True)
    ap.add_argument("--n-other", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    aligned = {l.strip() for l in open(a.aligned_ids) if l.strip()}
    idx_al, idx_ot = [], []
    for i, rec in enumerate(fastq_records(a.inp)):
        (idx_al if rec[0][1:].split()[0] in aligned else idx_ot).append(i)
    rng = random.Random(a.seed)
    k_al, k_ot = min(a.n_aligned, len(idx_al)), min(a.n_other, len(idx_ot))
    keep = set(rng.sample(idx_al, k_al)) | set(rng.sample(idx_ot, k_ot))

    written = 0
    with gzip.open(a.out, "wt", compresslevel=6) as out:
        for i, rec in enumerate(fastq_records(a.inp)):
            if i in keep:
                out.writelines(rec)
                written += 1
    assert written == k_al + k_ot, (written, k_al, k_ot)
    notes = []
    if k_al < a.n_aligned:
        notes.append(f"aligned shortfall: {len(idx_al)} available, Duplo {a.n_aligned}")
    if k_ot < a.n_other:
        notes.append(f"other shortfall: {len(idx_ot)} available, Duplo {a.n_other}")
    print("\t".join(map(str, [a.inp, len(idx_al), len(idx_ot), k_al, k_ot, a.seed, a.out,
                              "; ".join(notes) or "matched"])))


if __name__ == "__main__":
    main()
