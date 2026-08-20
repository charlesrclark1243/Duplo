#!/usr/bin/env python3

import argparse
import gzip
import json
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Extract the N smallest non-singleton clusters as individual FASTA files."
    )
    parser.add_argument('--clusters', required=True, type=str,
                        help='Path to clusters JSON file')
    parser.add_argument('--reads', required=True, type=str,
                        help='Path to trimmed FASTQ(.gz) file')
    parser.add_argument('--outdir', required=True, type=str,
                        help='Output directory for per-cluster FASTA files')
    parser.add_argument('--max-msas', required=True, type=int,
                        help='Number of smallest clusters to extract')
    return parser.parse_args()


def load_clusters(clusters_path: str, max_msas: int) -> dict[str, list[str]]:
    """Load clusters JSON, filter out singletons and size-1 clusters,
    return the max_msas smallest by member count."""
    with open(clusters_path) as f:
        all_clusters: dict[str, list[str]] = json.load(f)

    # Exclude singleton bucket and clusters with <= 1 member
    multi_clusters = {
        cid: members for cid, members in all_clusters.items()
        if cid != "-1" and len(members) > 1
    }

    # Sort by cluster size ascending, take the smallest
    sorted_ids = sorted(multi_clusters, key=lambda cid: len(multi_clusters[cid]))
    selected = sorted_ids[:max_msas]

    return {cid: multi_clusters[cid] for cid in selected}


def load_reads(reads_path: str, needed_ids: set[str]) -> dict[str, str]:
    """Read a FASTQ(.gz) and return {read_id: sequence} for needed IDs."""
    sequences: dict[str, str] = {}
    opener = gzip.open if reads_path.endswith('.gz') else open

    with opener(reads_path, 'rt') as fh:
        while True:
            header = fh.readline().strip()
            if not header:
                break
            seq = fh.readline().strip()
            fh.readline()  # +
            fh.readline()  # quality

            read_id = header[1:].split()[0]  # strip @ and anything after first space
            if read_id in needed_ids:
                sequences[read_id] = seq
                if len(sequences) == len(needed_ids):
                    break

    return sequences


def write_cluster_fastas(
    clusters: dict[str, list[str]],
    sequences: dict[str, str],
    outdir: Path,
) -> None:
    """Write one FASTA file per cluster."""
    outdir.mkdir(parents=True, exist_ok=True)

    for cid, members in clusters.items():
        fasta_path = outdir / f"{cid}.fasta"
        with open(fasta_path, 'w') as fh:
            for read_id in members:
                if read_id in sequences:
                    fh.write(f">{read_id}\n{sequences[read_id]}\n")


def main() -> None:
    args = parse_args()

    clusters = load_clusters(args.clusters, args.max_msas)
    if not clusters:
        Path(args.outdir).mkdir(parents=True, exist_ok=True)
        print("No multi-member clusters found; nothing to extract.")
        return

    # Collect all read IDs we need
    needed_ids: set[str] = set()
    for members in clusters.values():
        needed_ids.update(members)

    sequences = load_reads(args.reads, needed_ids)

    write_cluster_fastas(clusters, sequences, Path(args.outdir))

    print(f"Extracted {len(clusters)} clusters ({len(needed_ids)} reads) to {args.outdir}")
    for cid in sorted(clusters, key=lambda c: len(clusters[c])):
        found = sum(1 for r in clusters[cid] if r in sequences)
        print(f"  cluster {cid}: {len(clusters[cid])} members ({found} sequences found)")


if __name__ == '__main__':
    main()
