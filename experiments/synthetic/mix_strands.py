#!/usr/bin/env python3
"""Reverse-complement a seeded random half of the reads in a FASTQ (quality strings reversed too).

Every synthetic read lies on the forward strand of its source, while real nanopore reads of one
molecule's PCR copies come from either strand. Coordinate-based markers key single-end reads on 5'
position AND strand, so mixing strands is the realistic case for them, and it exercises Duplo's
orientation step. Read IDs are unchanged, so the library's truth table applies as is. Writes the
IDs of the flipped reads alongside.

  mix_strands.py --in dedup.fq.gz --out mixed.fq.gz --seed 2026
"""
import argparse
import gzip
import random

COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, required=True)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    n = flipped = 0
    with gzip.open(a.inp, "rt") as fi, gzip.open(a.out, "wt", compresslevel=6) as fo, \
            open(a.out + ".flipped_ids.txt", "w") as fl:
        while True:
            h = fi.readline()
            if not h:
                break
            s, p, q = fi.readline().rstrip("\n"), fi.readline(), fi.readline().rstrip("\n")
            n += 1
            if rng.random() < 0.5:
                s, q = s.translate(COMP)[::-1], q[::-1]
                flipped += 1
                fl.write(h[1:].split()[0] + "\n")
            fo.write(f"{h}{s}\n{p}{q}\n")
    print(f"mix_strands: {flipped} of {n} reads reverse-complemented ({100 * flipped / n:.1f}%)")


if __name__ == "__main__":
    main()
