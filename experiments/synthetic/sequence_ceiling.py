#!/usr/bin/env python3
"""Sequence-level ceiling: the best pair- and read-level scores any UMI-free method can reach.

A method that sees only read sequence cannot separate two parent molecules whose sequences are
identical: their PCR copies are indistinguishable from copies of one molecule. On a library where
many parents are identical over their whole length -- fragments sheared at the same position from
near-identical genomes -- every UMI-free method loses pair-level precision, whatever its algorithm.
This script measures how much, so a library's difficulty can be reported next to the tools' scores.

Method. Parents (founders) are merged into indistinguishable groups:

    exact   identical sequence over the whole fragment
    id99    identity >= 0.99, as matching bases / longer length (as the paper's pairwise identity),
            from a minimap2 all-vs-all alignment; merging is transitive (union-find)

and the oracle partition -- every read placed with all reads of its group -- is scored with the
same functions as the benchmark (score_full_1m.py), per accuracy tier and scope. Its pair
precision is the most a sequence-only method can achieve; its read-level scores show the reads a
perfect sequence-only method must still wrongly remove. The 'truth' row (groups = parents) is
included as a check: it must score 1.0 everywhere.

  python3 sequence_ceiling.py --library /path/to/library --tsv ceiling.tsv [--threads 16]
"""
import argparse
import gzip
import hashlib
import os
import subprocess
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_full_1m import SCOPES, load_truth, pair_level, read_level, sizes  # noqa: E402


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name is not None:
                    yield name, "".join(buf).upper()
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if name is not None:
        yield name, "".join(buf).upper()


class UnionFind:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


def exact_groups(seqs):
    """founder -> group id, merging founders with identical sequence."""
    by_hash = {}
    group = {}
    for f, s in seqs.items():
        h = hashlib.blake2b(s.encode(), digest_size=16).digest()
        group[f] = by_hash.setdefault(h, f)
    return group


def near_identical_groups(fasta, seqs, threshold, threads, paf):
    """founder -> group id, merging founders with identity >= threshold (transitively)."""
    if not os.path.exists(paf):
        with open(paf + ".tmp", "w") as out:
            subprocess.run(["minimap2", "-c", "-x", "ava-ont", "-t", str(threads), fasta, fasta],
                           stdout=out, stderr=subprocess.DEVNULL, check=True)
        os.replace(paf + ".tmp", paf)
    matches = defaultdict(int)
    lens = {}
    with open(paf) as fh:
        for ln in fh:
            c = ln.split("\t")
            q, t = c[0], c[5]
            if q == t:
                continue
            key = (q, t) if q < t else (t, q)
            matches[key] += int(c[9])
            lens[q], lens[t] = int(c[1]), int(c[6])
    uf = UnionFind()
    for f in seqs:
        uf.find(f)
    # Exact duplicates first, so identical sequences are merged even without an alignment record.
    for f, g in exact_groups(seqs).items():
        uf.union(g, f)
    for (a, b), nm in matches.items():
        if nm / max(lens[a], lens[b]) >= threshold:
            uf.union(a, b)
    return {f: uf.find(f) for f in seqs}


def score_partition(group, fam, ftype):
    """Score the oracle partition that places each read with every read of its founder group."""
    rows = []
    reads_by_group = defaultdict(list)
    for r, f in fam.items():
        reads_by_group[group.get(f, f)].append(r)
    clusters = [m for m in reads_by_group.values() if len(m) >= 2]
    marked = {r for m in clusters for r in m[1:]}
    for scope, pred in SCOPES:
        keep = (lambda p: (lambda r: p(ftype, r)))(pred)
        size = sizes(fam, keep)
        rows.append((scope, pair_level(clusters, fam, size, keep),
                     read_level(marked, fam, size, keep)))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--library", required=True,
                    help="library dir with founders.fa and acc0*/truth.tsv")
    ap.add_argument("--accs", default="acc090,acc095,acc099")
    ap.add_argument("--threshold", type=float, default=0.99,
                    help="identity for the near-identical ceiling (default 0.99)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--workdir", default=None, help="where to cache the all-vs-all PAF")
    ap.add_argument("--tsv", required=True)
    a = ap.parse_args()

    fasta = os.path.join(a.library, "founders.fa")
    seqs = dict(read_fasta(fasta))
    print(f"{len(seqs)} parents", file=sys.stderr)
    workdir = a.workdir or os.path.dirname(os.path.abspath(a.tsv))
    os.makedirs(workdir, exist_ok=True)

    groupings = {
        "truth": {f: f for f in seqs},
        "exact": exact_groups(seqs),
        f"id{int(round(a.threshold * 100))}": near_identical_groups(
            fasta, seqs, a.threshold, a.threads, os.path.join(workdir, "founders_ava.paf")),
    }
    for name, g in groupings.items():
        n_groups = len(set(g.values()))
        merged = sum(1 for f in g if g[f] != f)
        print(f"{name:6}: {n_groups} groups from {len(g)} parents ({merged} parents merged into another)",
              file=sys.stderr)

    out = []
    for acc in a.accs.split(","):
        fam, ftype = load_truth(os.path.join(a.library, acc, "truth.tsv"))
        for name, g in groupings.items():
            for scope, pl, rl in score_partition(g, fam, ftype):
                out.append((acc, scope, name, *pl, *rl))

    with open(a.tsv, "w") as fh:
        fh.write("accuracy\tscope\tceiling\tpair_P\tpair_R\tpair_F1\tread_P\tread_R\tread_F1\n")
        for r in out:
            fh.write("\t".join(f"{x:.6f}" if isinstance(x, float) else str(x) for x in r) + "\n")

    print(f"\n{'acc':7} {'scope':10} {'ceiling':7} {'pairP':>7} {'pairR':>7} {'pairF1':>7} "
          f"{'readP':>7} {'readR':>7} {'readF1':>7}")
    for r in out:
        print(f"{r[0]:7} {r[1]:10} {r[2]:7} " + " ".join(f"{x:7.3f}" for x in r[3:]))


if __name__ == "__main__":
    main()
