import argparse
import glob
import os
from datetime import date
from typing import Dict, List

import matplotlib.pyplot as plt
import numpy as np


def parse_args() -> argparse.Namespace:
    parser: argparse.ArgumentParser = argparse.ArgumentParser()

    parser.add_argument('--indir', required=True, type=str)
    parser.add_argument('--outfile', required=True, type=str)
    parser.add_argument('--logfile', required=True, type=str)
    parser.add_argument('--standardize', action='store_true', default=False)

    return parser.parse_args()


def get_pairwise_csvs(indir: str) -> List[str]:
    """Find all jaccard_sparse.csv files in bin subdirectories."""
    return glob.glob(os.path.join(indir, '**/jaccard_sparse.csv'), recursive=True)


def calc_stats_from_pairwise(csvs: List[str], sample_rate: float = 0.01) -> tuple[Dict[str, float], List[float]]:
    """
    Calculate statistics from sourmash pairwise.csv files (sparse format).

    Pairwise CSV format:
    query_name,query_md5,match_name,match_md5,containment,max_containment,jaccard,...

    Args:
        csvs: List of pairwise.csv file paths
        sample_rate: Fraction of values to sample for histogram (default: 0.1 = 10%)

    Returns:
        Tuple of (statistics dict, sampled values list)
    """
    running_minimum = float('inf')
    running_maximum = float('-inf')
    running_n = 0
    running_mean = 0.0
    running_M = 0.0  # sum of squared differences (Welford's algorithm)
    sampled_values: List[float] = []

    for csv_path in csvs:
        try:
            with open(csv_path, 'r') as f:
                header = f.readline().strip().split(',')

                # Find column indices
                jaccard_idx = None
                query_idx = None
                ref_idx = None
                for i, col in enumerate(header):
                    col_lower = col.lower()
                    if col_lower == 'jaccard':
                        jaccard_idx = i
                    elif col_lower == 'query_id':
                        query_idx = i
                    elif col_lower == 'ref_id':
                        ref_idx = i

                if jaccard_idx is None:
                    continue

                for line in f:
                    parts = line.strip().split(',')
                    if len(parts) <= jaccard_idx:
                        continue

                    # Deduplicate directional pairs (A->B and B->A):
                    # only keep the pair where query_id < ref_id
                    if query_idx is not None and ref_idx is not None:
                        if len(parts) > max(query_idx, ref_idx):
                            if parts[query_idx] >= parts[ref_idx]:
                                continue

                    try:
                        value = float(parts[jaccard_idx])
                    except ValueError:
                        continue

                    # Update min/max
                    if value < running_minimum:
                        running_minimum = value
                    if value > running_maximum:
                        running_maximum = value

                    # Update mean and variance using Welford's algorithm
                    running_n += 1
                    delta = value - running_mean
                    running_mean += delta / running_n
                    delta2 = value - running_mean
                    running_M += delta * delta2

                    # Reservoir sampling
                    if np.random.random() < sample_rate:
                        sampled_values.append(value)
        except Exception as e:
            print(f"Warning: Could not read {csv_path}: {e}")
            continue

    if running_n == 0:
        return {'mean': 0.0, 'std_dev': 0.0, 'min': 0.0, 'max': 0.0, 'count': 0}, []

    running_std_dev = np.sqrt(running_M / running_n) if running_n > 0 else 0.0

    stats = {
        'mean': float(running_mean),
        'std_dev': float(running_std_dev),
        'min': float(running_minimum),
        'max': float(running_maximum),
        'count': running_n
    }

    return stats, sampled_values


def standardize(values: List[float], mean: float, std_dev: float) -> List[float]:
    if std_dev == 0:
        return values
    return [(v - mean) / std_dev for v in values]


def generate_histogram(values: List[float], outfile: str, stats: Dict[str, float]) -> None:
    plt.figure(figsize=(10, 10))
    plt.grid(True)

    n, bins, _ = plt.hist(values, bins=25, edgecolor='k')
    bin_centers: np.ndarray = 0.5 * (bins[1:] + bins[:-1])
    labels: List[str] = [f'{bins[i]:.2f}-{bins[i + 1]:.2f}' for i in range(len(bins) - 1)]

    plt.xticks(bin_centers, labels, rotation=90)
    plt.xlabel('Jaccard Similarity Bin')
    plt.ylabel('Number of Occurrences')
    plt.title('Jaccard Similarity Count Histogram')

    plt.savefig(outfile)
    plt.close()


def write_log(logfile: str, stats: Dict[str, float]) -> None:
    with open(logfile, 'w') as log:
        log.write(f'{date.today()}\n\n')

        for stat, value in stats.items():
            log.write(f'{stat}: {round(value, 4)}\n')


def main(indir: str, outfile: str, logfile: str, stdize: bool = False) -> None:
    csvs: List[str] = get_pairwise_csvs(indir)

    # Handle empty case - no clusters to visualize
    if not csvs:
        plt.figure(figsize=(10, 10))
        plt.text(0.5, 0.5, 'No clusters to visualize', ha='center', va='center', fontsize=14)
        plt.title('Jaccard Similarity Count Histogram')
        plt.savefig(outfile)
        plt.close()

        with open(logfile, 'w') as log:
            log.write(f'{date.today()}\n\n')
            log.write('No clusters found - no Jaccard similarities to compute\n')
        return

    stats, values = calc_stats_from_pairwise(csvs)

    if not values:
        plt.figure(figsize=(10, 10))
        plt.text(0.5, 0.5, 'No Jaccard values found', ha='center', va='center', fontsize=14)
        plt.title('Jaccard Similarity Count Histogram')
        plt.savefig(outfile)
        plt.close()
        write_log(logfile, stats)
        return

    if stdize:
        values = standardize(values, stats['mean'], stats['std_dev'])

    generate_histogram(values, outfile, stats)
    write_log(logfile, stats)


if __name__ == '__main__':
    args: argparse.Namespace = parse_args()
    main(args.indir, args.outfile, args.logfile, args.standardize)
