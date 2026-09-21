#!/usr/bin/env python3
"""Per-accession genome fraction and mean depth, plus a per-position depth track.

Replaces the `samtools mpileup | awk` step that used to feed find_viral_targets.py.

Why not mpileup
---------------
mpileup builds its pileup out of SEQ/QUAL. minimap2 writes secondary alignments with
SEQ="*" unless given -Y, so mpileup cannot count them -- and un-filtering them with
`--ff 0` changes nothing, because the records carry no bases. On a panel of
near-identical accessions that matters: a read matching several of them contributes
its primary alignment to one and nothing to the rest, so per-accession coverage is
computed from a shard of the data, and which shard varies along the genome. Measured
on apr07/bc01 against MN073108.1: 84.84% genome fraction primary-only against 98.23%
counting every record.

The TELSVirus paper specifies secondary alignments be included for exactly this
calculation ("...enforced secondary alignment inclusion in the output SAM file"), and
the pipeline's author has confirmed they should be. Counting POS+CIGAR spans, as here,
uses every record whether or not it carries SEQ.

Two mpileup defaults are also gone as a side effect, both of which moved the numbers:
`-d 8000` (a depth cap that discards reads, not a clamp on the reported value) and
`--min-BQ 13` (drops low-quality ONT bases before counting; worth ~3.2 points of
genome fraction on the sample above).

    genome fraction = 100 * (reference positions covered >= 1x) / genome length
    mean depth      = (total aligned reference bases) / genome length

Outputs
-------
--outfile      Accession GenomeLength CoveredBases AlignedBases GenomeFraction MeanDepth
--depth-track  accession <TAB> position <TAB> depth, covered positions only, 1-based.
               Same shape as the old `awk '{print $1, $2, $4}'` pileup split, so the
               coverage-profile plots read it unchanged.

Input must be coordinate-sorted. A reference reappearing after its block has ended is
a hard error rather than a silent undercount.
"""

from argparse import ArgumentParser, RawDescriptionHelpFormatter
import sys

import numpy as np
import pysam


def parse_args():
    parser = ArgumentParser(description=__doc__,
                            formatter_class=RawDescriptionHelpFormatter)
    parser.add_argument('--bam', required=True,
                        help='Coordinate-sorted BAM of reads aligned to the viral panel.')
    parser.add_argument('--outfile', required=True,
                        help='Per-accession coverage TSV.')
    parser.add_argument('--depth-track', default=None,
                        help='Optional per-position depth TSV for coverage profiles.')
    parser.add_argument('--include', choices=['all', 'primary', 'unique'], default='all',
                        help='Which alignment records to count. all = primary + secondary + '
                             'supplementary (default). primary = mpileup\'s record set. '
                             'unique = primary only.')
    return parser.parse_args()


def keep(aln, mode):
    if aln.is_unmapped or aln.reference_id < 0:
        return False
    if aln.is_qcfail or aln.is_duplicate:
        return False
    if mode == 'all':
        return True
    if aln.is_secondary:
        return False
    if mode == 'primary':
        return True
    return not aln.is_supplementary


def accumulate(bam, mode, track):
    """Stream a coordinate-sorted BAM, summarising each reference as its block ends."""
    lengths = dict(zip(bam.references, bam.lengths))
    rows = []
    seen = set()
    ref = None
    diff = None
    aligned_bases = 0

    def flush():
        if ref is None:
            return
        length = lengths[ref]
        depth = np.cumsum(diff[:length])
        covered = int(np.count_nonzero(depth))
        if not covered:
            return
        rows.append((ref, length, covered, aligned_bases))
        if track is not None:
            hits = np.flatnonzero(depth)
            for pos in hits:
                track.write(f'{ref}\t{pos + 1}\t{depth[pos]}\n')

    for aln in bam.fetch(until_eof=True):
        if not keep(aln, mode):
            continue
        if aln.reference_name != ref:
            flush()
            ref = aln.reference_name
            if ref in seen:
                raise SystemExit(
                    f'{ref} reappears after its block ended -- the BAM is not '
                    'coordinate-sorted, so coverage would be undercounted. Sort it first.')
            seen.add(ref)
            diff = np.zeros(lengths[ref] + 1, dtype=np.int32)
            aligned_bases = 0
        start, end = aln.reference_start, aln.reference_end
        if end is None or end <= start:
            continue
        diff[start] += 1
        diff[end] -= 1
        aligned_bases += end - start
    flush()
    return rows


def write_table(rows, outfile):
    rows.sort(key=lambda r: (-(r[2] / r[1]), r[0]))
    with open(outfile, 'w') as out:
        out.write('Accession\tGenomeLength\tCoveredBases\tAlignedBases\t'
                  'GenomeFraction\tMeanDepth\n')
        for accession, length, covered, aligned in rows:
            out.write(f'{accession}\t{length}\t{covered}\t{aligned}\t'
                      f'{100.0 * covered / length:.6f}\t{aligned / length:.6f}\n')


def main():
    args = parse_args()
    track = open(args.depth_track, 'w') if args.depth_track else None
    try:
        with pysam.AlignmentFile(args.bam, 'rb') as bam:
            rows = accumulate(bam, args.include, track)
    finally:
        if track is not None:
            track.close()
    write_table(rows, args.outfile)
    print(f'{len(rows)} accessions with coverage written to {args.outfile}', file=sys.stderr)


if __name__ == '__main__':
    main()
