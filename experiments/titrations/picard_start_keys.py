#!/usr/bin/env python3
"""Count the duplicate keys Picard MarkDuplicates uses for single-end reads, from SAM on stdin.

For an unpaired read Picard's duplicate key is (library, reference, unclipped 5' coordinate,
strand): the alignment start minus leading clips for a forward read, the alignment end plus
trailing clips for a reverse read. Reads sharing a key are duplicates and one is kept, so on a
single reference of length L Picard can keep at most ~2L reads (one per coordinate per strand;
clipping can push a few coordinates outside [1, L]). One library per input is assumed, as in
picard_singleref.sh (one read group per barcode).

Feed it primary alignments only (samtools view -F 0x904, or -F 0xD04 for Picard's survivors).
Prints one tab-separated line: reads, distinct keys, keys held by more than one read, and the
largest number of reads sharing one key.
"""
import collections
import re
import sys

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def key(flag, pos, cigar):
    ops = [(int(n), op) for n, op in CIGAR_RE.findall(cigar)]
    if flag & 16:
        span = sum(n for n, op in ops if op in "MDN=X")
        clip = 0
        for n, op in reversed(ops):
            if op not in "SH":
                break
            clip += n
        return ("-", pos + span - 1 + clip)
    clip = 0
    for n, op in ops:
        if op not in "SH":
            break
        clip += n
    return ("+", pos - clip)


def main():
    counts = collections.Counter()
    for line in sys.stdin:
        f = line.split("\t", 6)
        counts[key(int(f[1]), int(f[3]), f[5])] += 1
    reads = sum(counts.values())
    multi = sum(1 for v in counts.values() if v > 1)
    print(reads, len(counts), multi, max(counts.values(), default=0), sep="\t")


if __name__ == "__main__":
    main()
