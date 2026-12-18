#!/usr/bin/env python3
"""Draw an exact-size uniform random subsample of a FASTQ, without replacement.

Size-matched random subsamples (slurm/haplotypes/make_subsamples.sh): each subsample has exactly as
many reads as Duplo's deduplicated output for the same barcode, so the two arms differ only in WHICH
reads are kept. Also draws the runtime benchmark's subsamples (slurm/runtime/prep.sh). Reads are written in their original order. seqtk is not installed and `seqkit sample -n`
draws by proportion (approximate count), hence this script.

  subsample_reads.py --in trimmed.fastq.gz --n 295356 --seed 1 --out sub.fastq.gz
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
    ap.add_argument("--in", dest="inp", required=True, help="input FASTQ(.gz)")
    ap.add_argument("--n", type=int, required=True, help="exact number of reads to draw")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True, help="output FASTQ.gz")
    a = ap.parse_args()

    n_in = sum(1 for _ in fastq_records(a.inp))
    if a.n > n_in:
        raise SystemExit(f"--n {a.n} exceeds the {n_in} reads in {a.inp}")
    keep = set(random.Random(a.seed).sample(range(n_in), a.n))

    written = 0
    with gzip.open(a.out, "wt", compresslevel=6) as out:
        for i, rec in enumerate(fastq_records(a.inp)):
            if i in keep:
                out.writelines(rec)
                written += 1
    assert written == a.n, (written, a.n)
    print(f"{a.inp}\t{n_in}\t{a.n}\t{a.seed}\t{a.out}")


if __name__ == "__main__":
    main()
