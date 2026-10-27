#!/usr/bin/env python3
"""Descriptive, condition-paired comparisons of the seven-strain RVHaplo suite."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[3] / 'results/devider_hiv7'
rows = list(csv.DictReader((ROOT / 'rvhaplo_summary.tsv').open(), delimiter='\t'))
assert len(rows) == 27 and all(r['status'] == 'ok' for r in rows)
conditions = defaultdict(dict)
for r in rows:
    assert r['arm'] not in conditions[r['condition']]
    conditions[r['condition']][r['arm']] = r
assert all(set(v) == {'pre_dedup', 'duplo', 'picard'} for v in conditions.values())
metrics = {'recovered_haplotypes': 1, 'unmatched_predictions': -1,
           'abundance_l1': -1, 'absolute_count_error': -1}


def value(row, metric):
    return abs(float(row['haplotype_count_error'])) if metric == 'absolute_count_error' else float(row[metric])


paired = []
for c, arms in conditions.items():
    for a, b in [('duplo', 'pre_dedup'), ('picard', 'pre_dedup'), ('duplo', 'picard')]:
        row = dict(condition=c, comparison=f'{a} minus {b}')
        row.update({m: value(arms[a], m) - value(arms[b], m) for m in metrics})
        paired.append(row)
with (ROOT / 'paired_comparisons.tsv').open('w') as f:
    w = csv.DictWriter(f, fieldnames=list(paired[0]), delimiter='\t')
    w.writeheader(); w.writerows(paired)

lines = ['# Paired seven-strain RVHaplo comparisons', '',
         'All 27 runs scored successfully. Comparisons are descriptive; each stratum has three seeds.',
         'Recovery uses the predeclared breadth/SNP-error thresholds, not exact sequence recovery.', '']
groups = [('PCR', lambda c: c.startswith('pcr_'))]
for label in ['pcr_acc090', 'pcr_acc095', 'pcr_acc099']:
    groups.append((label, lambda c, prefix=label: c.startswith(prefix + '_')))
for label, select in groups:
    subset = {c: a for c, a in conditions.items() if select(c)}
    lines += [f'## {label} ({len(subset)} matched libraries)', '',
              '| Arm | Mean recovered / 7 | Mean unmatched predictions | Mean absolute count error | Mean abundance L1 |',
              '|---|---:|---:|---:|---:|']
    for arm in ['pre_dedup', 'duplo', 'picard']:
        s = [a[arm] for a in subset.values()]
        vals = [mean(value(r, m) for r in s) for m in metrics]
        lines.append(f'| {arm} | {vals[0]:.2f} | {vals[1]:.2f} | {vals[3]:.2f} | {vals[2]:.3f} |')
    lines += ['', '| Comparison | Metric | Mean change | Better / tied / worse |',
              '|---|---|---:|---|']
    for a, b in [('duplo', 'pre_dedup'), ('picard', 'pre_dedup'), ('duplo', 'picard')]:
        for m, direction in metrics.items():
            ds = [value(v[a], m) - value(v[b], m) for v in subset.values()]
            counts = [sum(d * direction > 1e-9 for d in ds), sum(abs(d) <= 1e-9 for d in ds),
                      sum(d * direction < -1e-9 for d in ds)]
            lines.append(f'| {a} minus {b} | {m} | {mean(ds):+.3f} | {counts[0]} / {counts[1]} / {counts[2]} |')
    lines.append('')
lines += ['## Interpretation limits', '',
          'No arm recovered all seven strains or the rarest strain in any library.',
          'Duplo trims reads; the input and Picard arms use raw reads. These comparisons include preprocessing effects.',
          'Abundance L1 assigns zero to unrecovered strains and retains only one-to-one qualifying matches; it therefore combines recovery and abundance error.',
          'The three seeds within an accuracy tier are replicates; tiers sharing a seed are not nine independent biological replicates.', '']
(ROOT / 'paired_comparisons.md').write_text('\n'.join(lines))
print('\n'.join(lines[:45]))
