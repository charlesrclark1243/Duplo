#!/usr/bin/env python3
"""Are the haplotypes RVHaplo reconstructs after deduplication real, or fragments or chimeras?

On the serum series, RVHaplo on MN073106.1 often reconstructs more haplotypes after deduplication
than before it (main-text Figure 7). In the simulated mixtures the extras were fragments of true
haplotypes, but a Duplo consensus that merges molecules of different variants can also combine their
alleles (Supplementary Note S11). Three checks per arm and dilution point, from the fixed-reference
runs (results/haplotypes_fixedref/<arm>_<rep>_<bc>/runs/MN073106.1/rvhaplo_haplotypes.fasta):

  1 span        each haplotype's span on MN073106.1 (edlib infix alignment, better orientation). RVHaplo's
                haplotypes are local (a fifth to a third of the genome), so the per-point summary is
                the number of haplotypes covering each genome position (coverage layers), not a count
                of full-length haplotypes.
  2 baseline    each haplotype compared, on MN073106.1 coordinates, with every haplotype of a baseline
                arm at the same point that overlaps it by at least --min-overlap bp: the reads before
                deduplication, or pbmarkdup's output, which removed at most 13 reads of any point.
                Identity = share of the overlapping positions at which both carry the same base (A, C,
                G, or T; positions where either is deleted are skipped). A chimera would follow one
                baseline haplotype in one half of its span and another in the other: half_switch = the
                halves' best matches differ and each half matches its own better than the
                whole-haplotype best match does, by at least 0.002. No baseline overlap leaves these empty.
  3 linkage     raw-read support for the allele combinations a haplotype carries. Informative sites
                are positions where an arm's haplotypes at that point carry different bases (A, C, G,
                or T; deletions are ignored, since consensus homopolymer errors would dominate). For each
                pair of consecutive informative sites a haplotype covers, no more than --pair-span bp
                apart, the share of raw reads (before deduplication, primary alignments to
                MN073106.1 with MAPQ > 0, up to --max-reads sampled at random) covering both sites that
                carry the haplotype's two bases. A combination is unsupported when fewer than
                --min-reads reads carry it. Consensus chimeras would carry combinations the raw reads
                lack; the baseline arms' haplotypes give the background rate. zero_support_pairs and
                single_read_pairs count combinations carried by no raw read and by exactly one
                (user, 2026-10-27: with every raw read, --max-reads above the point's read count, a
                combination no read carries cannot come from any molecule in the sample, whereas one
                carried by one read may be a real molecule sequenced once).

Writes one row per haplotype to --out (appended; header if new).
  haplotype_support.py --point apr03_bc02 --bam raw.bam --out haplotype_support.tsv
"""
import argparse
import collections
import csv
import os
import random
import re

import edlib
import pysam

ARMS = ("pre_dedup", "duplo", "picard", "samtools", "pbmarkdup", "telsvirus")
BASELINES = ("pre_dedup", "pbmarkdup")
COLS = ["point", "arm", "haplotype", "abundance", "length", "start", "end", "span_frac",
        "baseline", "overlap", "best_identity", "best_hap", "half_switch", "pairs", "unsupported_pairs",
        "median_support", "zero_support_pairs", "single_read_pairs"]
BASES = set("ACGT")
COMP = str.maketrans("ACGTN", "TGCAN")


def fasta(path):
    seqs, name = {}, None
    for ln in open(path):
        ln = ln.strip()
        if ln.startswith(">"):
            name = ln[1:]; seqs[name] = []
        elif name:
            seqs[name].append(ln.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def place(seq, ref):
    """Infix alignment of seq within ref, better orientation: start, end, {ref pos: base or '-'}."""
    best = None
    for s in (seq, seq.translate(COMP)[::-1]):
        r = edlib.align(s, ref, mode="HW", task="path")
        if best is None or r["editDistance"] < best[0]["editDistance"]:
            best = (r, s)
    r, s = best
    t, q, calls = r["locations"][0][0], 0, {}
    for n, op in re.findall(r"(\d+)([=XID])", r["cigar"]):
        n = int(n)
        if op in "=X":
            for k in range(n):
                calls[t + k] = s[q + k]
            t += n; q += n
        elif op == "I":
            q += n
        else:
            for k in range(n):
                calls[t + k] = "-"
            t += n
    return r["locations"][0][0], r["locations"][0][1] + 1, calls


def overlap_identity(ca, cb, lo=None, hi=None):
    """Identity of two placed haplotypes over the reference positions where both carry a base."""
    shared = [p for p in ca if p in cb and ca[p] in BASES and cb[p] in BASES
              and (lo is None or lo <= p < hi)]
    if not shared:
        return 0, None
    return len(shared), sum(ca[p] == cb[p] for p in shared) / len(shared)


def read_pairs(bam, sites, span, max_reads, seed):
    """{(i, j): Counter((base_i, base_j))} over raw reads covering consecutive informative sites."""
    pos = sorted(sites)
    pairs = [(a, b) for a, b in zip(pos, pos[1:]) if b - a <= span]
    want = {p for ab in pairs for p in ab}
    counts = collections.defaultdict(collections.Counter)
    rng = random.Random(seed)
    with pysam.AlignmentFile(bam) as f:
        n_all = f.mapped
        keep = min(1.0, max_reads / n_all) if n_all else 1.0
        for r in f.fetch():
            if r.is_secondary or r.is_supplementary or r.is_unmapped or r.mapping_quality == 0:
                continue
            if keep < 1 and rng.random() > keep:
                continue
            seq = r.query_sequence
            alle = {}
            for qp, rp in r.get_aligned_pairs():
                if rp in want:
                    alle[rp] = seq[qp] if qp is not None else "-"
            for a, b in pairs:
                if a in alle and b in alle:
                    counts[(a, b)][(alle[a], alle[b])] += 1
    return pairs, counts


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--point", required=True, help="<rep>_<bc>, e.g. apr03_bc02")
    ap.add_argument("--dir", default="results/haplotypes_fixedref")
    ap.add_argument("--ref", default="resources/MN073106.1.fna")
    ap.add_argument("--bam", required=True, help="raw reads before deduplication aligned to MN073106.1")
    ap.add_argument("--min-overlap", type=int, default=500)
    ap.add_argument("--pair-span", type=int, default=400)
    ap.add_argument("--min-reads", type=int, default=2)
    ap.add_argument("--max-reads", type=int, default=200000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ref = list(fasta(a.ref).values())[0]
    L = len(ref)

    haps = {}
    for arm in ARMS:
        f = os.path.join(a.dir, f"{arm}_{a.point}", "runs", "MN073106.1", "rvhaplo_haplotypes.fasta")
        if os.path.exists(f):
            haps[arm] = fasta(f)
    placed = {arm: {n: place(s, ref) for n, s in h.items()} for arm, h in haps.items()}

    # informative sites per arm: positions where its haplotypes carry different bases
    informative = {}
    for arm, pl in placed.items():
        bases = collections.defaultdict(set)
        for _, _, calls in pl.values():
            for p, b in calls.items():
                if b in BASES:
                    bases[p].add(b)
        informative[arm] = {p for p, bs in bases.items() if len(bs) > 1}
    all_sites = set().union(*informative.values()) if informative else set()
    pairs, counts = read_pairs(a.bam, all_sites, a.pair_span, a.max_reads, seed=1) if all_sites else ([], {})

    rows = []
    for arm, h in haps.items():
        base_arm = next((b for b in BASELINES if b in haps and b != arm), None)
        arm_pairs = [(x, y) for x, y in pairs if x in informative[arm] and y in informative[arm]]
        for name, seq in h.items():
            start, end, calls = placed[arm][name]
            ab = re.search(r"abundance_([0-9.eE-]+)", name)
            row = dict(point=a.point, arm=arm, haplotype=name.split("_length")[0], abundance=ab.group(1) if ab else "",
                       length=len(seq), start=start, end=end, span_frac=round((end - start) / L, 3),
                       baseline=base_arm or "")
            if base_arm:
                mid = (start + end) // 2
                whole, half1, half2 = {}, {}, {}
                for bn, (_, _, bc) in placed[base_arm].items():
                    n, idn = overlap_identity(calls, bc)
                    if n >= a.min_overlap:
                        whole[bn] = (n, idn)
                    for d, lo, hi in ((half1, start, mid), (half2, mid, end)):
                        n, idn = overlap_identity(calls, bc, lo, hi)
                        if n >= a.min_overlap // 2:
                            d[bn] = idn
                if whole:
                    bn = max(whole, key=lambda k: whole[k][1])
                    row.update(overlap=whole[bn][0], best_identity=round(whole[bn][1], 4), best_hap=bn.split("_length")[0])
                    if half1 and half2:
                        b1, b2 = max(half1, key=half1.get), max(half2, key=half2.get)
                        ref1, ref2 = half1.get(bn, 0), half2.get(bn, 0)
                        row["half_switch"] = int(b1 != b2 and half1[b1] - ref1 >= 0.002 and half2[b2] - ref2 >= 0.002)
            sup = []
            for x, y in arm_pairs:
                if x in calls and y in calls:
                    c = counts.get((x, y), {})
                    tot = sum(c.values())
                    if tot and calls[x] in BASES and calls[y] in BASES:
                        sup.append((c.get((calls[x], calls[y]), 0), tot))
            row.update(pairs=len(sup), unsupported_pairs=sum(1 for k, _ in sup if k < a.min_reads),
                       median_support=round(sorted(k / t for k, t in sup)[len(sup) // 2], 4) if sup else "",
                       zero_support_pairs=sum(1 for k, _ in sup if k == 0),
                       single_read_pairs=sum(1 for k, _ in sup if k == 1))
            rows.append(row)

    new = not os.path.exists(a.out)
    with open(a.out, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        if new:
            w.writeheader()
        w.writerows(rows)
    print(f"{a.point}: {len(rows)} haplotypes, {len(all_sites)} informative sites, {len(pairs)} site pairs")


if __name__ == "__main__":
    main()
