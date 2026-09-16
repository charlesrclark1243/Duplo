#!/usr/bin/env python3

from argparse import ArgumentParser

def parse_args():
    parser = ArgumentParser()
    parser.add_argument('--coverage', required = True)
    parser.add_argument('--bed', required = True)
    parser.add_argument('--strains', required = True)
    parser.add_argument('--logfile', required = True)
    parser.add_argument('--outfile', required = True)
    parser.add_argument('--default-strain', default = None,
                        help = 'strain name for panel sequences absent from --strains; '
                               'if unset, such a sequence is its own strain')
    return parser.parse_args()

def parse_bed(bed_file):
    bed = (row.split('\t') for row in open(bed_file))
    return dict([(row[0], row[2]) for row in bed])

def parse_strains(strain_db):
    strains = (row.split('\t') for row in open(strain_db))
    return dict([(row[0], row[1]) for row in strains])

def strain_of(strains, accession, default_strain):
    # A reference panel other than the pipeline's own viral panel has no entries in the strain
    # database -- the PRRSV-only titration reference, for instance, names its sequences
    # MVDL-PRRSv-N, none of which appear in strain_db.tsv. Look the accession up when it is
    # there and fall back when it is not, instead of raising KeyError on the first pileup row.
    #
    # The fallback is a real choice, because this string is get_viral_targets' grouping key:
    # a shared --default-strain pools the whole panel into one virus, so the >80% survivors
    # collapse to a single selected target; without one, each sequence is its own group and
    # every survivor is reported separately.
    if accession in strains:
        return strains[accession].strip()
    elif default_strain is not None:
        return default_strain
    else:
        return accession

def get_counts(coverage_tsv, strains, default_strain):
    # coverage_stats.py has already summed the pileup this function used to walk: one row per
    # accession carrying CoveredBases and AlignedBases, in place of one row per covered
    # position. The shape below is unchanged -- [strain, summed_depth, covered_positions] --
    # so genome_fraction and mean_depth still divide by the bed length exactly as before.
    covered_counts = {}
    with open(coverage_tsv) as fh:
        for line in fh:
            row = line.rstrip('\n').split('\t')
            if len(row) < 4 or row[0] == 'Accession':
                continue
            accession, covered, aligned = row[0], int(row[2]), int(row[3])
            covered_counts[accession] = [
                strain_of(strains, accession, default_strain), aligned, covered]
    return covered_counts

def genome_fraction(key, cc, tc):
    return (cc[key][2]/int(tc[key])) * 100

def mean_depth(key, cc, tc):
    return cc[key][1]/int(tc[key])

def high_match(key, cc, tc):
    return genome_fraction(key, cc, tc) > 80.0

def get_viral_targets(cc, tc): # write logfile here?
    global log_lines
    best_matches = {}
    log_lines = [(key, cc[key][0], genome_fraction(key, cc, tc), mean_depth(key, cc, tc)) for key in cc.keys()]
    [best_matches.setdefault(cc[key][0], []).append((genome_fraction(key, cc, tc), mean_depth(key, cc, tc), key)) for key in cc.keys() if high_match(key, cc, tc)]
    [best_matches[key].sort(reverse=True) for key in best_matches.keys()]
    return [best_matches[key][0] for key in best_matches.keys()]

def write_viral_targets(targets, tc, outfile):
    with open(outfile, "w") as o:
        [o.write(f'{t[2]}\t0\t{tc[t[2]]}') for t in targets]

def write_log(logfile):
    with open(logfile,'w') as o:
        o.write(f'Accession\tStrain\tHorizontalCov\tMeanDepth\n')
        [o.write(f'{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}\n') for line in log_lines]

def main():
    args = parse_args()
    total_counts = parse_bed(args.bed) # length of the virus
    strains = parse_strains(args.strains)
    covered_counts = get_counts(args.coverage, strains, args.default_strain)
    targets = get_viral_targets(covered_counts, total_counts)
    write_viral_targets(targets, total_counts, args.outfile)
    write_log(args.logfile)

if __name__ == '__main__':
    main()