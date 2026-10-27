#!/usr/bin/env python3
"""Does Duplo's preprocessing return the same reads as TELSVirus's on the serum series?

Duplo's preprocessing (Supplementary Note S1) is adapted from TELSVirus. Every serum arm except
TELSVirus starts from Duplo's trimmed reads (results/titrations/<apr>/<bc>_trimmed.fastq.gz), and
TELSVirus from its own (results/titrations/tls/<rep>/<bc>_trimmed.fastq.gz, after the barcode-file
fix of 2026-10-17). If the two are identical, every serum arm started from the same reads
(reviewer, 2026-10-24, on "only the deduplication step differed").

Per dilution point: reads in each file, reads with the same identifier in both, and of those, the
number with identical sequence and identical quality string. Identifiers are compared on their
first word, since TELSVirus keeps the original header description.
  compare_preprocessing.py [--root results/titrations] --out results/titrations/preprocessing_comparison.tsv
"""
import argparse
import csv
import gzip
import hashlib
import os

REPS = {"apr03": "rep1", "apr07": "rep2", "apr15": "rep3"}


def records(path):
    with gzip.open(path, "rt") as f:
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline().rstrip("\n"); f.readline(); q = f.readline().rstrip("\n")
            yield h[1:].split()[0], s, q


def digest(x):
    return hashlib.blake2b(x.encode(), digest_size=8).digest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default="results/titrations")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cols = ["titration", "barcode", "duplo_reads", "telsvirus_reads", "shared_ids", "same_seq", "same_qual"]
    rows = []
    for apr, rep in REPS.items():
        for i in range(1, 10):
            bc = f"bc0{i}"
            d = os.path.join(a.root, apr, f"{bc}_trimmed.fastq.gz")
            t = os.path.join(a.root, "tls", rep, f"{bc}_trimmed.fastq.gz")
            if not (os.path.exists(d) and os.path.exists(t)):
                continue
            ours = {n: (digest(s), digest(q)) for n, s, q in records(d)}
            n_t = shared = seq = qual = 0
            for n, s, q in records(t):
                n_t += 1
                o = ours.get(n)
                if o is None:
                    continue
                shared += 1
                seq += o[0] == digest(s)
                qual += o[1] == digest(q)
            rows.append(dict(zip(cols, [apr, bc, len(ours), n_t, shared, seq, qual])))
            print("\t".join(str(v) for v in rows[-1].values()), flush=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    same = sum(r["duplo_reads"] == r["telsvirus_reads"] == r["shared_ids"] == r["same_seq"] == r["same_qual"] for r in rows)
    print(f"{same} of {len(rows)} dilution points identical")


if __name__ == "__main__":
    main()
