#!/usr/bin/env python3
"""Merge per-point support TSVs by column name; absent fields remain blank."""
import argparse
import csv
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir', required=True, type=Path)
    ap.add_argument('--out', required=True, type=Path)
    args = ap.parse_args()
    files = sorted(args.input_dir.glob('*.tsv'))
    if not files:
        raise ValueError('No support TSV files found')
    columns, rows = [], []
    for path in files:
        with path.open(newline='') as f:
            reader = csv.DictReader(f, delimiter='\t')
            header = reader.fieldnames
            if not header or len(header) != len(set(header)):
                raise ValueError(f'{path}: missing or duplicate column names')
            for column in header:
                if column not in columns:
                    columns.append(column)
            for row in reader:
                if None in row or any(v is None for v in row.values()):
                    raise ValueError(f'{path}:{reader.line_num}: row width differs from header')
                rows.append(row)
    temp = args.out.with_name(args.out.name + '.tmp')
    with temp.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(args.out)
    print(f'Merged {len(files)} files: {len(rows)} rows, {len(columns)} columns -> {args.out}')


if __name__ == '__main__':
    main()
