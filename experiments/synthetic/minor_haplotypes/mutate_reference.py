#!/usr/bin/env python3
"""A degraded alignment reference for the two-haplotype libraries (user, 2026-11-03: does Picard
MarkDuplicates' haplotyping hold up without the exact reference?). No real HIV-1 genome lies near
95% identity to the libraries' major haplotypes (the closest, devider strain OR484012.1, is about
92% identical and lacks the first 216 bp), so the major haplotype is mutated instead: substitutions at
--sub, and 1-3 bp insertions and deletions at --indel each, at uniformly random positions (seeded).
Identity to the input is then about 1 - sub - 2 * indel * 2 (default about 95%).
  mutate_reference.py --in fragments.fa.ref.fa --out degraded95.fa [--sub 0.042 --indel 0.002 --seed 2026]
"""
import argparse
import random


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sub", type=float, default=0.042)
    ap.add_argument("--indel", type=float, default=0.002)
    ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args()
    lines = open(a.inp).read().split("\n")
    name = lines[0][1:].split()[0]
    seq = "".join(l.strip().upper() for l in lines[1:] if l and not l.startswith(">"))
    rng = random.Random(a.seed)
    out, n_sub, n_ins, n_del = [], 0, 0, 0
    i = 0
    while i < len(seq):
        b = seq[i]
        r = rng.random()
        if r < a.indel:                      # insertion before this base
            out.append("".join(rng.choice("ACGT") for _ in range(rng.randint(1, 3))))
            n_ins += 1
        elif r < 2 * a.indel:                # deletion of 1-3 bases
            k = rng.randint(1, 3)
            i += k
            n_del += 1
            continue
        if rng.random() < a.sub:
            out.append(rng.choice([x for x in "ACGT" if x != b]))
            n_sub += 1
        else:
            out.append(b)
        i += 1
    s = "".join(out)
    with open(a.out, "w") as f:
        f.write(f">{name}_degraded sub={a.sub} indel={a.indel} seed={a.seed}\n")
        f.writelines(s[j:j + 80] + "\n" for j in range(0, len(s), 80))
    print(f"{a.out}: {len(s)} bp from {len(seq)}; {n_sub} substitutions, {n_ins} insertions, {n_del} deletions")


if __name__ == "__main__":
    main()
