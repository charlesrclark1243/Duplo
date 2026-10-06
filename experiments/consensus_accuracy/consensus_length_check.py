#!/usr/bin/env python3
"""Does Duplo's consensus span its parent? Companion check to consensus_accuracy_v2.py.

Infix identity (1 - edit distance / consensus length) would score a truncated consensus as
highly as a full-length one. This check compares each sampled consensus's length with the
length its majority parent should have after Duplo's 37 bp crop at each end, without rerunning
SPOA: it needs only per_cluster.tsv (which records consensus_len and majority_parent) and the
founders.fa of each library.

Usage (on HPG):
  python consensus_length_check.py \
      --per-cluster results/consensus_accuracy_v2/per_cluster.tsv \
      --founders s2026=/blue/boucher/cclark9/data/Synth_heldout_s2026/founders.fa \
      --founders s2027=/blue/boucher/cclark9/data/Synth_heldout_s2027/founders.fa \
      --founders s2028=/blue/boucher/cclark9/data/Synth_heldout_s2028/founders.fa \
      --out results/consensus_accuracy_v2/length_check.tsv

Output: one row per library x accuracy x scope x purity class (clusters of >= 3 reads, and
size-2 clusters separately), weighted by sample_weight as in summary_pooled.tsv:
  wmedian_len_ratio      weighted median of consensus_len / (parent_len - 2*crop)
  wfrac_below_0.95/0.90  weighted share of clusters whose consensus is shorter than 95% / 90%
                         of the expected length
  wfrac_above_1.05/1.10  weighted share whose consensus is more than 5% / 10% longer than
                         expected. v2 scores against the UNCROPPED founder, so up to 2*crop
                         extra bases (~7-8% of a ~1 kb fragment) can match the founder's own
                         ends at no identity cost; 1.10 sits above that margin.
"""
import argparse
import csv
from collections import defaultdict


def read_lengths(path, wanted):
    lens, name, n = {}, None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    lens[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name in wanted:
        lens[name] = n
    return lens


def wmedian(vals, ws):
    pairs = sorted(zip(vals, ws))
    half, acc = sum(ws) / 2, 0.0
    for v, w in pairs:
        acc += w
        if acc >= half:
            return v
    return float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-cluster", required=True)
    ap.add_argument("--founders", action="append", required=True, help="LIB=path/to/founders.fa")
    ap.add_argument("--crop", type=int, default=37, help="bp cropped from each read end (default 37)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    with open(a.per_cluster) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    paths = dict(f.split("=", 1) for f in a.founders)
    lens = {}
    for lib, path in paths.items():
        wanted = {r["majority_parent"] for r in rows if r["library"] == lib}
        lens[lib] = read_lengths(path, wanted)

    groups, missing = defaultdict(list), 0
    for r in rows:
        plen = lens.get(r["library"], {}).get(r["majority_parent"])
        if plen is None:
            missing += 1
            continue
        expected = max(1, plen - 2 * a.crop)
        ratio = int(r["consensus_len"]) / expected
        size = "2" if r["size_bin"] == "2" else ">=3"
        purity = "tied" if r["tied_majority"] == "1" else ("pure" if float(r["purity"]) == 1.0 else "impure")
        groups[(r["library"], r["accuracy"], r["scope"], purity, size)].append((ratio, float(r["sample_weight"])))

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["library", "accuracy", "scope", "purity_class", "size", "n_clusters",
                    "wmedian_len_ratio", "wfrac_below_0.95", "wfrac_below_0.90",
                    "wfrac_above_1.05", "wfrac_above_1.10"])
        for key in sorted(groups):
            vals = [v for v, _ in groups[key]]
            ws = [x for _, x in groups[key]]
            tot = sum(ws)
            below = lambda t: sum(x for v, x in groups[key] if v < t) / tot
            above = lambda t: sum(x for v, x in groups[key] if v > t) / tot
            w.writerow([*key, len(vals), f"{wmedian(vals, ws):.4f}", f"{below(0.95):.4f}",
                        f"{below(0.90):.4f}", f"{above(1.05):.4f}", f"{above(1.10):.4f}"])
    print(f"wrote {a.out}; clusters without a parent length: {missing}")


if __name__ == "__main__":
    main()
