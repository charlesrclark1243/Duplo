#!/usr/bin/env python3
"""Merge isolated TELSVirus replicate results, preserving all other arms."""
import csv
import shutil
from datetime import datetime
from pathlib import Path

ROOT = Path('results/experiments/titrations/tls_bcfix_replicates')
REPS = ('apr03', 'apr07', 'apr15')

def read(path):
    with path.open() as f:
        reader = csv.DictReader(f, delimiter='\t')
        return reader.fieldnames, list(reader)

def merge(target, relative, arm_column, arm):
    if not target.exists():     # results/read_metrics/ (no consensus split) is not written by the current jobs
        print(f'{target}: not present, skipped')
        return
    header, old = read(target)
    rows = []
    for rep in REPS:
        h, part = read(ROOT / rep / relative)
        if h != header:
            raise ValueError(f'header mismatch: {rep}/{relative}')
        rows.extend(part)
    if any(row[arm_column] != arm for row in rows):
        raise ValueError(f'unexpected arm in {relative}')
    kept = [row for row in old if row[arm_column] != arm]
    backup = target.with_name(target.name + '.before_replicate_merge_' + datetime.now().strftime('%Y%m%d_%H%M%S'))
    shutil.copy2(target, backup)
    tmp = target.with_name(target.name + '.replicate_merge.tmp')
    with tmp.open('w') as f:
        writer = csv.DictWriter(f, fieldnames=header, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(kept + rows)
    tmp.replace(target)
    print(f'{target}: preserved {len(kept)}, merged {len(rows)} rows')

if __name__ == '__main__':
    for rep in REPS:
        if not (ROOT / rep / 'complete').exists():
            raise ValueError(f'incomplete replicate {rep}')
    for mode in ('read_metrics', 'read_metrics_split'):
        for table in ('read_metrics.tsv', 'identity_hist.tsv'):
            merge(Path('results') / mode / table, Path(mode) / table, 'arm', 'telsvirus')
    merge(Path('results/experiments/titrations/quality_filter/quality_filter.tsv'),
          Path('quality_filter/quality_filter.tsv'), 'arm', 'blat')
