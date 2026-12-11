#!/usr/bin/env python3
"""Nested seeded subsamples of a FASTQ: every size contains every smaller size.

One random permutation of the read indices per seed; the subsample of size 2^k is the first 2^k
reads of that permutation, so 2^k is a subset of 2^(k+1) by construction. One streaming pass over
the input writes all sizes at once; reads keep their original order within each output. Used by
slurm/runtime/prep_nested.sh for the runtime and memory benchmark.

  nested_subsample.py --in pool.fastq.gz --n 20943608 --seed 2026 --ks 17 18 19 20 21 22 23 24 \
      --outdir results/runtime_bench_nested/s2026/reads
writes <outdir>/k<k>/bench/bench.fastq.gz (the per-sample folder Duplo and TELSVirus expect) and
prints one line per size: input, reads in input, reads drawn, seed, output.
"""
import argparse
import os
import subprocess

import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True, help="input FASTQ.gz")
    ap.add_argument("--n", type=int, required=True, help="number of reads in the input (checked)")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--ks", type=int, nargs="+", required=True, help="exponents: sizes are 2^k")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", type=int, default=2, help="pigz threads per output")
    a = ap.parse_args()

    ks = sorted(set(a.ks), reverse=True)  # largest first: a read below a size's limit is in all larger ones
    if 2 ** ks[0] > a.n:
        raise SystemExit(f"2^{ks[0]} exceeds the {a.n} reads in {a.inp}")
    perm = np.random.default_rng(a.seed).permutation(a.n)
    rank = np.empty(a.n, dtype=np.int64)
    rank[perm] = np.arange(a.n)  # rank[i] < 2^k  <=>  read i is in the subsample of size 2^k
    del perm

    outs = []
    for k in ks:
        path = os.path.join(a.outdir, f"k{k:02d}", "bench", "bench.fastq.gz")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        fh = open(path + ".tmp", "wb")
        p = subprocess.Popen(["pigz", "-p", str(a.threads), "-6", "-c"], stdin=subprocess.PIPE, stdout=fh)
        outs.append([k, 2 ** k, path, fh, p, 0])

    reader = subprocess.Popen(["pigz", "-dc", a.inp], stdout=subprocess.PIPE, bufsize=1 << 20)
    src = reader.stdout
    i = 0
    while True:
        rec = [src.readline() for _ in range(4)]
        if not rec[0]:
            break
        if not rec[3]:
            raise SystemExit(f"truncated FASTQ record {i} in {a.inp}")
        if i >= a.n:
            raise SystemExit(f"{a.inp} has more than --n {a.n} reads")
        r = rank[i]
        data = b"".join(rec)
        for o in outs:  # largest size first
            if r >= o[1]:
                break
            o[4].stdin.write(data)
            o[5] += 1
        i += 1
    if reader.wait() != 0:
        raise SystemExit(f"pigz -dc {a.inp} failed")
    if i != a.n:
        raise SystemExit(f"{a.inp} has {i} reads, not --n {a.n}")

    for k, size, path, fh, p, written in outs:
        p.stdin.close()
        if p.wait() != 0:
            raise SystemExit(f"pigz failed for {path}")
        fh.close()
        assert written == size, (k, written, size)
        os.replace(path + ".tmp", path)
    for k, size, path, *_ in sorted(outs):
        print(f"{a.inp}\t{a.n}\t{size}\t{a.seed}\t{path}", flush=True)


if __name__ == "__main__":
    main()
