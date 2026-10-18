#!/usr/bin/env python3
"""Edit fraction between copies of one molecule, the quantity Duplo's delta must exceed.

Duplo joins two reads when their edit distance over the longer read is at most delta. Copies of one
molecule each carry their own sequencing errors, so their distance grows with error rate (roughly
additively in the two reads' errors; Berlin et al. 2015). This measures it directly:

  simulated   true duplicate pairs (same dup_family) of a held-out library, on-target reads, each read
              cropped by --crop bases at both ends as Duplo's preprocessing does, kept only when their
              lengths differ by at most --length-tol of the longer (Duplo's length bins)
  serum       probable duplicate pairs: reads aligned to MN073106.1 with the same strand, start, and
              end within --window bp (the fragment-end classes of the paper), on the trimmed reads

Edit fraction = edlib global (NW) distance / longer length, exactly Duplo's measure. Writes one row
per set: quantiles and the share of pairs above each delta of --deltas.

  duplicate_pair_distance.py simulated --dataset LIB --accs acc090,acc095,acc099 --out sim.tsv
  duplicate_pair_distance.py serum --bam rep1_bc01.bam --reads rep1_bc01_trimmed.fastq.gz \
      --label "apr03 bc01" --out serum.tsv
"""
import argparse
import collections
import gzip
import os
import random

import edlib


def read_fastq(path, keep=None):
    seqs = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        while True:
            h = f.readline()
            if not h:
                break
            s = f.readline().strip(); f.readline(); f.readline()
            name = h[1:].split()[0]
            if keep is None or name in keep:
                seqs[name] = s
    return seqs


def edit_fraction(a, b):
    r = edlib.align(a, b, mode="NW", task="distance")
    return r["editDistance"] / max(len(a), len(b))


def summarize(label, dists, deltas):
    dists = sorted(dists)
    n = len(dists)
    q = lambda p: dists[min(n - 1, int(p * n))]
    row = [label, n] + [f"{q(p):.3f}" for p in (0.05, 0.25, 0.5, 0.75, 0.95)]
    row += [f"{sum(d > t for d in dists) / n:.4f}" for t in deltas]
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("simulated", "serum"))
    ap.add_argument("--dataset"); ap.add_argument("--accs", default="acc090,acc095,acc099")
    ap.add_argument("--bam"); ap.add_argument("--reads"); ap.add_argument("--label", default="")
    ap.add_argument("--pairs", type=int, default=20000)
    ap.add_argument("--crop", type=int, default=37)
    ap.add_argument("--length-tol", type=float, default=0.05)
    ap.add_argument("--window", type=int, default=5)
    ap.add_argument("--max-clip", type=float, default=1.0,
                    help="serum: keep reads whose soft-clipped share of the read is at most this")
    ap.add_argument("--match-clips", action="store_true",
                    help="serum: also require both soft-clip lengths in the same --window bin, so a pair shares the "
                         "whole read extent, not only the aligned span")
    ap.add_argument("--deltas", default="0.15,0.175,0.20,0.25,0.30")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    deltas = [float(x) for x in a.deltas.split(",")]
    rng = random.Random(a.seed)
    rows = []
    if a.mode == "simulated":
        for acc in a.accs.split(","):
            fam = collections.defaultdict(list)
            with open(os.path.join(a.dataset, acc, "truth.tsv")) as f:
                ix = {k: i for i, k in enumerate(f.readline().rstrip("\n").split("\t"))}
                for ln in f:
                    c = ln.rstrip("\n").split("\t")
                    if c[ix["ftype"]] != "BG":            # on-target reads only
                        fam[c[ix["dup_family"]]].append(c[ix["read_id"]])
            fams = [v for v in fam.values() if len(v) >= 2]
            cand = [tuple(rng.sample(rng.choice(fams), 2)) for _ in range(a.pairs * 3)]
            seqs = read_fastq(os.path.join(a.dataset, acc, "dedup.fq.gz"), {r for p in cand for r in p})
            dists = []
            for x, y in cand:
                s, t = seqs[x][a.crop:-a.crop], seqs[y][a.crop:-a.crop]
                if not s or not t or abs(len(s) - len(t)) > a.length_tol * max(len(s), len(t)):
                    continue
                dists.append(edit_fraction(s, t))
                if len(dists) >= a.pairs:
                    break
            rows.append(summarize(f"simulated {os.path.basename(os.path.normpath(a.dataset))} {acc}", dists, deltas))
    else:
        import pysam
        ends = collections.defaultdict(list)
        with pysam.AlignmentFile(a.bam) as b:
            for r in b:
                if r.is_unmapped or r.is_secondary or r.is_supplementary:
                    continue
                clip = sum(n for op, n in (r.cigartuples or []) if op == 4)
                if clip > a.max_clip * r.infer_read_length():
                    continue
                key = (r.is_reverse, r.reference_start // a.window, r.reference_end // a.window)
                if a.match_clips:
                    cig = r.cigartuples or []
                    lc = cig[0][1] if cig and cig[0][0] == 4 else 0
                    rc = cig[-1][1] if cig and cig[-1][0] == 4 else 0
                    key += (lc // a.window, rc // a.window)
                ends[key].append(r.query_name)
        classes = [v for v in ends.values() if len(v) >= 2]
        cand = [tuple(rng.sample(rng.choice(classes), 2)) for _ in range(a.pairs * 3)]
        seqs = read_fastq(a.reads, {r for p in cand for r in p})
        dists = []
        for x, y in cand:
            if x not in seqs or y not in seqs:
                continue
            s, t = seqs[x], seqs[y]
            if abs(len(s) - len(t)) > a.length_tol * max(len(s), len(t)):
                continue
            dists.append(edit_fraction(s, t))
            if len(dists) >= a.pairs:
                break
        rows.append(summarize(f"serum {a.label}", dists, deltas))
    new = not os.path.exists(a.out)
    with open(a.out, "a") as o:
        if new:
            o.write("set\tpairs\tq05\tq25\tmedian\tq75\tq95\t" + "\t".join(f"above_{t:g}" for t in deltas) + "\n")
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")
            print(*r, sep="\t", flush=True)


if __name__ == "__main__":
    main()
