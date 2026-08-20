import argparse
import gzip
import json
from datetime import date
from functools import partial
from multiprocessing import Pool
from pathlib import Path
from typing import Tuple

import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
from Bio import AlignIO


def parse_args() -> argparse.Namespace:
    parser: argparse.ArgumentParser = argparse.ArgumentParser()

    parser.add_argument('--indir', required=True, type=str)
    parser.add_argument('--selected-fastas', required=False, type=str,
                        help='Directory of selected cluster FASTAs; only matching cluster IDs are visualized')
    parser.add_argument('--clusters', required=False, type=str,
                        help='Clusters JSON used to map cluster IDs to consensus read IDs')
    parser.add_argument('--cons-fastq', required=False, type=str,
                        help='Consensus FASTQ from Stage 8 (e.g., sample_dedup.fastq.gz)')
    parser.add_argument('--aln-format', required=False, type=str, default='fasta',
                        choices=['fasta', 'clustal'],
                        help='Alignment format for .aln files (default: fasta)')
    parser.add_argument('--logfile', required=True, type=str)
    parser.add_argument('--outdir', required=True, type=str)
    parser.add_argument('--threads', type=int, default=1,
                        help='Number of parallel processes for visualization (default: 1)')

    return parser.parse_args()

def _load_fastq_sequences(fastq_path: Path, needed_ids: set[str]) -> dict[str, str]:
    """Load only requested read sequences from FASTQ(.gz)."""
    sequences: dict[str, str] = {}
    if not needed_ids:
        return sequences

    opener = gzip.open if str(fastq_path).endswith('.gz') else open
    with opener(fastq_path, 'rt') as handle:
        while True:
            header = handle.readline().strip()
            if not header:
                break
            seq = handle.readline().strip()
            handle.readline()
            handle.readline()

            read_id = header[1:].split()[0]
            if read_id in needed_ids:
                sequences[read_id] = seq
                if len(sequences) == len(needed_ids):
                    break

    return sequences


def _build_cluster_consensus_lookup(
    clusters_path: Path,
    cons_fastq_path: Path,
    cluster_ids: set[str],
) -> dict[str, str]:
    """Map cluster_id -> consensus sequence from Stage 8 dedup FASTQ output."""
    with clusters_path.open('r') as handle:
        clusters: dict[str, list[str]] = json.load(handle)

    cluster_to_consensus_id: dict[str, str] = {}
    for cluster_id in cluster_ids:
        members = clusters.get(cluster_id, [])
        if cluster_id == '-1' or len(members) < 2:
            continue
        rep_id = members[0]
        cluster_to_consensus_id[cluster_id] = f"{rep_id}_cons{len(members)}"

    needed_ids = set(cluster_to_consensus_id.values())
    consensus_by_id = _load_fastq_sequences(cons_fastq_path, needed_ids)

    result: dict[str, str] = {}
    for cluster_id, cons_id in cluster_to_consensus_id.items():
        if cons_id in consensus_by_id:
            result[cluster_id] = consensus_by_id[cons_id]
    return result


def _read_alignment(msa_file: Path, aln_format: str):
    """Read alignment with requested format and fallback to the other supported format."""
    try:
        return AlignIO.read(msa_file, aln_format)
    except Exception:
        fallback = 'clustal' if aln_format == 'fasta' else 'fasta'
        return AlignIO.read(msa_file, fallback)


def visualize_msa(
    msa_file: Path,
    visualizations_dir: Path,
    aln_format: str,
    consensus_seq: str | None = None,
) -> Path | None:
    """
    Generate matplotlib visualization of MSA
    
    Args:
        msa_file: Path to MSA file
        visualizations_dir: Directory to save visualizations
        aln_format: Input alignment format (fasta or clustal)
        consensus_seq: Optional consensus sequence row from Stage 8 output
        
    Returns:
        Path to generated visualization PNG file, or None if failed
    """
    # Read the MSA
    alignment = _read_alignment(msa_file, aln_format)
    
    if len(alignment) == 0:
        return None

    # Filter out spoa's "Consensus" record (present with -r 2) to avoid
    # duplicating the consensus row we add ourselves from Stage 8 output
    sequence_rows = [(record.id, str(record.seq), False) for record in alignment
                     if record.id != "Consensus"]

    if consensus_seq:
        sequence_rows.append(("CONSENSUS", consensus_seq, True))
    
    # Create color map for nucleotides
    color_map = {
        'A': '#FF6B6B',  # Red
        'T': '#4ECDC4',  # Teal
        'G': '#45B7D1',  # Blue
        'C': '#96CEB4',  # Green
        'N': '#DDD3D3',  # Gray
        '-': '#FFFFFF',  # White for gaps
    }
    
    # Set up the plot
    fig, ax = plt.subplots(figsize=(20, max(6, len(sequence_rows) * 0.3)))
    
    # Get alignment dimensions
    num_seqs = len(sequence_rows)
    seq_length = max(len(seq) for _, seq, _ in sequence_rows)
    
    # Show entire sequence (no length limit)
    max_display_length = seq_length
    
    # Plot each sequence
    has_consensus = any(is_consensus for _, _, is_consensus in sequence_rows)

    for i, (_, sequence, is_consensus) in enumerate(sequence_rows):
        
        for j, nucleotide in enumerate(sequence):
            color = color_map.get(nucleotide.upper(), '#CCCCCC')
            
            # Create rectangle for each nucleotide
            rect = patches.Rectangle(
                (j, num_seqs - i - 1), 1, 1,
                linewidth=0.1,
                edgecolor='black',
                facecolor=color,
                alpha=0.55 if is_consensus else 0.8
            )
            ax.add_patch(rect)
            
            # Add text for nucleotide (only if visualization isn't too crowded)
            if max_display_length <= 100:
                ax.text(j + 0.5, num_seqs - i - 0.5, nucleotide.upper(),
                        ha='center', va='center', fontsize=8, fontweight='bold')
    
    # Set plot properties
    ax.set_xlim(0, max_display_length)
    ax.set_ylim(0, num_seqs)
    ax.set_xlabel('Position', fontsize=12)
    ax.set_ylabel('Read IDs (truncated)', fontsize=12)

    if has_consensus and num_seqs > 1:
        # The consensus row is appended last and rendered at y=[0,1].
        ax.axhline(y=1, color='black', linewidth=1.2, linestyle='--')

    # Create title with verification info
    title = f'Multiple Sequence Alignment: {msa_file.stem}\n{num_seqs} sequences, {seq_length} bp total'

    # Set sequence labels on y-axis - use actual read IDs
    sequence_labels = [row_id for row_id, _, _ in sequence_rows]
    
    # Add full read IDs to title for verification (if not too many sequences)
    if num_seqs <= 5:
        title += '\nRead IDs: ' + ', '.join(sequence_labels)

    ax.set_title(title, fontsize=14)
    
    # Add legend
    legend_elements = [patches.Patch(color=color, label=nucleotide) 
                        for nucleotide, color in color_map.items() if nucleotide != '-']
    legend_elements.append(patches.Patch(color='white', label='Gap', edgecolor='black'))
    ax.legend(handles=legend_elements, loc='center left', bbox_to_anchor=(1, 0.5))

    # Truncate long IDs for display (keep first 20 chars + last 8 chars if UUID format)
    display_labels = []
    for seq_id in sequence_labels:
        if seq_id == 'CONSENSUS':
            display_id = seq_id
        elif len(seq_id) > 30 and '_' in seq_id:
            # For UUIDs like "15f6c0ff-9a58-4c7e-833b-e50fda784106_B"
            # Show "15f6c0ff-...-784106_B"
            parts = seq_id.split('-')
            if len(parts) >= 4:
                display_id = f"{parts[0]}-...-{parts[-1].split('_')[-2]}_{seq_id.split('_')[-1]}" if '_' in seq_id else f"{parts[0]}-...-{parts[-1]}"
            else:
                display_id = seq_id[:20] + '...' + seq_id[-8:]
        else:
            display_id = seq_id
        display_labels.append(display_id)

    ax.set_yticks(np.arange(num_seqs) + 0.5)
    ax.set_yticklabels(display_labels[::-1])  # Reverse to match plot order
    
    # Adjust layout and save
    plt.tight_layout()
    
    # Save visualization
    output_file = visualizations_dir / f"{msa_file.stem}_visualization.png"
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    return output_file

def _visualize_msa_worker(
    msa_file: Path,
    visualizations_dir: Path,
    aln_format: str,
    cluster_consensus: dict[str, str],
) -> bool:
    """Worker function for multiprocessing - returns True if successful."""
    result = visualize_msa(
        msa_file,
        visualizations_dir,
        aln_format,
        cluster_consensus.get(msa_file.stem),
    )
    return result is not None


def visualize(
    indir: str,
    outdir: str,
    threads: int = 1,
    selected_fastas: str | None = None,
    clusters: str | None = None,
    cons_fastq: str | None = None,
    aln_format: str = 'fasta',
) -> Tuple[int, int]:
    indir: Path = Path(indir)

    outdir: Path = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    msa_files = sorted(indir.glob("*.aln"))

    if selected_fastas:
        selected_ids = {p.stem for p in Path(selected_fastas).glob("*.fasta")}
        msa_files = [p for p in msa_files if p.stem in selected_ids]

    if not msa_files:
        # No clusters/MSAs to visualize - exit gracefully
        return 0, 0

    cluster_consensus: dict[str, str] = {}
    if clusters and cons_fastq:
        cluster_ids = {p.stem for p in msa_files}
        cluster_consensus = _build_cluster_consensus_lookup(
            Path(clusters), Path(cons_fastq), cluster_ids
        )

    num_attempts: int = len(msa_files)

    if threads > 1:
        # Parallel processing
        worker_func = partial(
            _visualize_msa_worker,
            visualizations_dir=outdir,
            aln_format=aln_format,
            cluster_consensus=cluster_consensus,
        )
        with Pool(processes=threads) as pool:
            results = pool.map(worker_func, msa_files)
        num_vizs = sum(results)
    else:
        # Sequential processing (original behavior)
        num_vizs: int = 0
        for msa_file in msa_files:
            _viz: Path = visualize_msa(
                msa_file,
                outdir,
                aln_format,
                cluster_consensus.get(msa_file.stem),
            )
            if _viz is not None:
                num_vizs += 1

    return num_vizs, num_attempts

def write_log(logfile: str, stats: Tuple[int, int]) -> None:
    with open(logfile, 'w') as log:
        log.write(f'{date.today()}\n\n')

        log.write(f'number of visualizations: {stats[0]}\n')
        log.write(f'number of attempts: {stats[1]}\n')

def main() -> None:
    args: argparse.Namespace = parse_args()

    stats: Tuple[int, int] = visualize(
        args.indir,
        args.outdir,
        args.threads,
        args.selected_fastas,
        args.clusters,
        args.cons_fastq,
        args.aln_format,
    )
    write_log(args.logfile, stats)

if __name__ == '__main__':
    main()