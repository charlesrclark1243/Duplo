#!/usr/bin/env python3
"""Score one minor-haplotype library: does deduplication keep the minor haplotype's molecules, and
does it keep the haplotype's share of the molecules?

Partitions scored, as in Supplementary Tables S20 and S24:
  duplo  Duplo's final clusters ({acc}_clusters.json; "-1" holds unclustered reads, each its own
         output sequence). Reads Duplo dropped in preprocessing are not in the output.
  coord  the coordinate-based tools' grouping: reads sharing reference, clipping-adjusted 5'
         position and strand in the alignment to the major haplotype (score_full_1m.clusters_bam,
         the partition Picard MarkDuplicates, SAMtools markdup and FastDup share); every other
         read, unaligned reads included, is its own output sequence.

Per partition, every output sequence ("unit") stands for its majority parent molecule (ties
shared). A parent is lost when it stands for no unit: all of its reads sit in units another
parent dominates (the Table S20 definition). Reported for the minor haplotype's molecules overall,
by the substitutions separating the molecule from the major haplotype inside the part of the
fragment Duplo sees (37 bp trimmed from each end), and by how close the ends of the nearest major
molecule are (larger of the two end offsets). Output sequences per molecule, by haplotype, over all
molecules and over represented ones only, separate the effect of splitting families from that of
merging molecules on the haplotype's output share. Also reported: the minor haplotype's share of the
output units against its share of the molecules (truth) and of the reads (input), the share of
minor reads that sit in major-dominated units, and read- and pair-level F1 as in the benchmark.

Appends rows to --summary (long format) and writes one row per minor molecule to
<prefix>_<partition>_minor_parents.tsv.
"""
import argparse
import bisect
import json
import os
import sys
from collections import Counter, defaultdict

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from score_full_1m import clusters_bam, pair_level, read_level  # noqa: E402

TRIM = 37
SNP_BINS = [("0", 0, 0), ("1", 1, 1), ("2-4", 2, 4), ("5-9", 5, 9), (">=10", 10, 10**9)]
END_BINS = [("<=5", 0, 5), ("6-25", 6, 25), (">25", 26, 10**9)]


def load_truth(path):
    parent, info = {}, {}
    with open(path) as f:
        hdr = next(f).rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            p = c[ix["dup_family"]]
            parent[c[ix["read_id"]]] = p
            if p not in info:
                info[p] = (c[ix["seq_id"]], int(c[ix["frag_start"]]), int(c[ix["frag_end"]]))
    return parent, info


def units_from(partition, path, parent):
    """List of read lists, one per output sequence."""
    if partition == "duplo":
        d = json.load(open(path))
        units = []
        for cid, m in d.items():
            if str(cid) == "-1":
                units.extend([r] for r in m)
            else:
                units.append(list(m))
        return units
    groups = clusters_bam(path) or []
    grouped = {r for m in groups for r in m}
    return [list(m) for m in groups] + [[r] for r in parent if r not in grouped]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--snps", required=True, help="make_fragments.py <out>.snps.tsv")
    ap.add_argument("--partition", choices=("duplo", "coord"), required=True)
    ap.add_argument("--input", required=True, help="clusters JSON (duplo) or sorted BAM (coord)")
    ap.add_argument("--major", default="var0")
    ap.add_argument("--minor", default="var1")
    ap.add_argument("--label", required=True, help="tab-separated condition columns for the summary rows")
    ap.add_argument("--summary", required=True)
    ap.add_argument("--prefix", required=True)
    a = ap.parse_args()

    parent, info = load_truth(a.truth)
    snps = [int(l.split("\t")[0]) for l in list(open(a.snps))[1:]]
    units = units_from(a.partition, a.input, parent)

    present, represented = set(), Counter()
    out_share = Counter()                      # haplotype -> output units it dominates (ties split)
    minor_reads_in_major = minor_reads_out = 0
    for m in units:
        ps = Counter(parent[r] for r in m if r in parent)
        if not ps:
            continue
        present.update(ps)
        top = max(ps.values())
        maj = [p for p, v in ps.items() if v == top]
        for p in maj:
            represented[p] += 1
            out_share[info[p][0]] += 1 / len(maj)
        hap_reads = Counter()
        for p, v in ps.items():
            hap_reads[info[p][0]] += v
        n_minor = hap_reads.get(a.minor, 0)
        minor_reads_out += n_minor
        if hap_reads.get(a.major, 0) > n_minor:
            minor_reads_in_major += n_minor

    # Truth: molecules (parents with at least one read) and reads, by haplotype.
    mol = Counter(info[p][0] for p in set(parent.values()))
    reads = Counter(info[p][0] for p in parent.values())
    major_ends = sorted((info[p][1], info[p][2]) for p in set(parent.values()) if info[p][0] == a.major)
    major_starts = [s for s, _ in major_ends]

    def nearest_major(s, e):
        best = 10**9
        lo = bisect.bisect_left(major_starts, s - 200)
        hi = bisect.bisect_right(major_starts, s + 200)
        for ms, me in major_ends[lo:hi]:
            best = min(best, max(abs(ms - s), abs(me - e)))
        return best

    rows = []
    for p in sorted(p for p in present if info[p][0] == a.minor):
        _, s, e = info[p]
        k = bisect.bisect_left(snps, s + TRIM)
        n_snp = bisect.bisect_left(snps, e - TRIM) - k if e - s > 2 * TRIM else 0
        rows.append((p, s, e, n_snp, nearest_major(s, e), int(represented[p] == 0)))
    with open(f"{a.prefix}_{a.partition}_minor_parents.tsv", "w") as o:
        o.write("parent\tfrag_start\tfrag_end\tsnps_seen\tnearest_major_end_offset\tlost\n")
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")

    keep = lambda r: True                                                    # noqa: E731
    size = Counter(parent.values())
    clusters = [m for m in units if len(m) >= 2]
    marked = {r for m in clusters for r in m[1:]}
    _, _, read_f1 = read_level(marked, parent, size, keep)
    pair_p, pair_r, pair_f1 = pair_level(clusters, parent, size, keep)

    new = not os.path.exists(a.summary)
    with open(a.summary, "a") as o:
        if new:
            o.write("divergence\tminor_frac\tacc\tpartition\tmetric\tgroup\tvalue\tn\n")

        def row(metric, group, value, n):
            o.write(f"{a.label}\t{a.partition}\t{metric}\t{group}\t{value:.6g}\t{n}\n")

        n_out = sum(out_share.values())
        row("minor_share_molecules", "truth", mol[a.minor] / sum(mol.values()), sum(mol.values()))
        row("minor_share_reads", "input", reads[a.minor] / sum(reads.values()), sum(reads.values()))
        row("minor_share_output", "all", out_share[a.minor] / n_out if n_out else float("nan"), round(n_out))
        row("minor_reads_in_major_units", "all", minor_reads_in_major / minor_reads_out if minor_reads_out else float("nan"), minor_reads_out)
        row("minor_lost", "all", np.mean([r[5] for r in rows]) if rows else float("nan"), len(rows))
        for lab, lo, hi in SNP_BINS:
            sel = [r[5] for r in rows if lo <= r[3] <= hi]
            row("minor_lost", f"snps:{lab}", np.mean(sel) if sel else float("nan"), len(sel))
        for lab, lo, hi in END_BINS:
            sel = [r[5] for r in rows if lo <= r[4] <= hi]
            row("minor_lost", f"end_offset:{lab}", np.mean(sel) if sel else float("nan"), len(sel))
        maj_rows = [p for p in present if info[p][0] == a.major]
        row("major_lost", "all", np.mean([represented[p] == 0 for p in maj_rows]) if maj_rows else float("nan"), len(maj_rows))
        # Splitting vs merging: the output share of a haplotype is its molecules x (1 - lost) x
        # output sequences per represented molecule. The last factor is splitting alone.
        for hap in (a.minor, a.major):
            ps = [p for p in present if info[p][0] == hap]
            rep = [p for p in ps if represented[p] > 0]
            row("units_per_molecule", hap, out_share[hap] / len(ps) if ps else float("nan"), len(ps))
            row("units_per_represented_molecule", hap, out_share[hap] / len(rep) if rep else float("nan"), len(rep))
        row("read_f1", "all", read_f1, len(parent))
        row("pair_precision", "all", pair_p, len(parent))
        row("pair_recall", "all", pair_r, len(parent))
        row("pair_f1", "all", pair_f1, len(parent))
    print(f"{a.label.replace(chr(9), ' ')} {a.partition}: {len(rows)} minor molecules, "
          f"{sum(r[5] for r in rows)} lost; minor share truth {mol[a.minor] / sum(mol.values()):.4f} "
          f"output {out_share[a.minor] / n_out if n_out else float('nan'):.4f}")


if __name__ == "__main__":
    main()
