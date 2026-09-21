#!/usr/bin/env python3
"""Remove exact-duplicate sequences from a reference panel.

A panel assembled from public records routinely carries the same sequence twice under two
accessions -- most often a RefSeq `NC_` record alongside the GenBank original it was derived
from. In `allvirusgenomes_poly-a_removed_hand_edit.fasta` two such pairs are byte-identical:

    JF713713.1  == NC_023675.1
    NC_022787.1 == JQ860350.1

That is not a cosmetic problem. minimap2 cannot prefer either copy, so every read landing on the
pair gets MAPQ 0, and RVHaplo's read-graph edge weight is

    (1 - 10**(-MAPQ_i/10)) * (1 - 10**(-MAPQ_j/10)) * (1 - (0.1 + d)/(N + 0.1))

whose first two factors are exactly zero at MAPQ 0. No edge can ever clear `weight_read`, the
read graph comes out empty, and rvhaplo.sh exits 0 with "No enough reads with overlaps". On the
SRR28475757 panel those four accessions were 99.7%, 99.7%, 96.9% and 91.9% MAPQ 0 and produced
zero edges apiece -- four of the eight failed accessions, from two redundant records.

Method: identical sequences must first be the same length, so bucket by length. Within a bucket,
every candidate is compared against the representatives found so far by scanning both sequences
in parallel and stopping at the first mismatching character -- a pair that differs early costs a
few character reads rather than a full pass. No digest or checksum is involved anywhere: a drop
happens only when a full scan has compared every position and found no mismatch, so there is no
collision to reason about.

Reverse-complement duplicates are NOT removed. They are a different question -- an RC pair is not
interchangeable to an aligner the way an exact pair is -- and collapsing them would silently
change which strand reads report against.

Usage:
    derep_panel.py --panel in.fasta --outfile out.fasta [--mapping dropped.tsv]
"""
import argparse
import sys
from collections import defaultdict


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True, help="input reference panel FASTA")
    ap.add_argument("--outfile", required=True, help="dereplicated FASTA to write")
    ap.add_argument("--mapping",
                    help="TSV of dropped<TAB>kept, so a dropped accession can still be traced "
                         "back to the sequence that now represents it")
    return ap.parse_args()


def read_fasta(path):
    """(accession, defline, sequence, uppercased sequence) in file order.

    The accession is the first whitespace-delimited token, matching how run_rvhaplo.sh keys
    `samtools faidx` and how the strain db is keyed. The uppercased copy is built once here so
    the scan below is a plain character comparison: panels mix soft-masked lower case with upper
    case, and a masking decision is not a sequence difference.
    """
    out, defline, seq = [], None, []

    def flush():
        s = "".join(seq)
        out.append((defline.split()[0], defline, s, s.upper()))

    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if defline is not None:
                    flush()
                defline, seq = ln[1:].rstrip("\n"), []
            else:
                seq.append(ln.strip())
    if defline is not None:
        flush()
    return out


def identical(a, b):
    """Scan both sequences in parallel, stopping at the first mismatch.

    This is the only comparison the dereplication makes. `a` and `b` are the uppercased copies,
    so a mismatch here is a real sequence difference, not a masking difference.
    """
    if len(a) != len(b):
        return False
    for ca, cb in zip(a, b):
        if ca != cb:
            return False
    return True


def main():
    args = parse_args()
    records = read_fasta(args.panel)
    if not records:
        sys.exit(f"error: no sequences read from {args.panel}")

    # Length first: sequences of different lengths cannot be identical, so this removes almost
    # every pair from consideration without looking at a single base.
    by_length = defaultdict(list)
    for i, rec in enumerate(records):
        by_length[len(rec[3])].append(i)

    drop = {}                                   # dropped index -> kept index
    scans = 0
    for idxs in by_length.values():
        if len(idxs) < 2:
            continue
        keep = []                               # representatives confirmed distinct by scan
        for i in idxs:
            for k in keep:
                scans += 1
                if identical(records[i][3], records[k][3]):
                    drop[i] = k                 # first occurrence in file order is kept
                    break
            else:
                keep.append(i)

    with open(args.outfile, "w") as out:
        for i, (_, defline, seq, _u) in enumerate(records):
            if i in drop:
                continue
            out.write(f">{defline}\n")
            for j in range(0, len(seq), 60):
                out.write(seq[j:j + 60] + "\n")

    if args.mapping:
        with open(args.mapping, "w") as out:
            out.write("Dropped\tKept\n")
            for i, k in sorted(drop.items(), key=lambda kv: records[kv[0]][0]):
                out.write(f"{records[i][0]}\t{records[k][0]}\n")

    kept = len(records) - len(drop)
    print(f"{args.panel}: {len(records)} sequences", file=sys.stderr)
    print(f"  {scans} pairwise scan(s)", file=sys.stderr)
    print(f"  dropped {len(drop)} exact duplicate(s)", file=sys.stderr)
    print(f"  wrote   {kept} to {args.outfile}", file=sys.stderr)
    if args.mapping:
        print(f"  mapping {args.mapping}", file=sys.stderr)

    # The duplicates that actually cost accessions on this dataset, named explicitly: a silent
    # "dropped N" is not enough to confirm the fix landed where the failures were.
    for i, k in sorted(drop.items(), key=lambda kv: records[kv[0]][0])[:20]:
        print(f"    {records[i][0]} -> {records[k][0]}", file=sys.stderr)
    if len(drop) > 20:
        print(f"    ... and {len(drop) - 20} more", file=sys.stderr)


if __name__ == "__main__":
    main()
