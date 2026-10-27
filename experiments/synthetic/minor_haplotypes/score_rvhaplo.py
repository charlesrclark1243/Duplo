#!/usr/bin/env python3
"""Score RVHaplo on the minor-haplotype libraries against their ground truth.

Each library holds exactly two haplotypes, var0 (major) and var1 (minor) of RVHaplo's own
two-haplotype benchmark, which differ only at known substitution sites (fragments.fa.snps.tsv,
0-based). RVHaplo ran on the full output of each arm (minor_rvhaplo.sh): the reads before
deduplication, Duplo's output, and the reads Picard MarkDuplicates kept. So, unlike on the serum
series, every measure has a right answer:

  haplotypes        how many RVHaplo reconstructed (truth: 2)
  var0 / var1 / mixed / no_sites
                    each reconstructed haplotype is aligned to var0 (edlib, infix) and its base read
                    at every substitution site it covers; it is var1 if at least --call of its
                    major-or-minor calls are minor, var0 if at most 1 - --call are, mixed otherwise,
                    and no_sites if it covers none; with --min-sites, a haplotype covering a smaller
                    share of the substitution sites is short instead of var0 or var1
  correct           exactly two haplotypes, one var0 and one var1
  minor_abundance   summed RVHaplo abundance of the var1 haplotypes, against minor_share_truth (the
                    minor haplotype's realized share of the molecules)
  <hap>_span / <hap>_err_per_kb
                    for the best var0 and the best var1 haplotype (most sites, then longest): the
                    fraction of the genome it spans, and its edit distance to its own haplotype per
                    kb of its length
  snv_*             RVHaplo's variable sites (rvhaplo_snv.txt, 1-based) against the substitution
                    sites: called, true positives, precision, recall

One row per (library, accuracy, arm); a run without rvhaplo_haplotypes.fasta has status failed
and 0 haplotypes, and an unfinished run (no .done marker) has status unfinished and empty scores.

  score_rvhaplo.py --root results/minor_haplotypes --out results/minor_haplotypes/rvhaplo_truth.tsv
"""
import argparse
import csv
import glob
import os
import re

import edlib

COLS = ["divergence", "minor_frac", "minor_share_truth", "acc", "arm", "status", "reads",
        "haplotypes", "var0", "var1", "mixed", "no_sites", "short", "correct", "minor_abundance",
        "var0_span", "var0_err_per_kb", "var1_span", "var1_err_per_kb",
        "snv_true", "snv_called", "snv_tp", "snv_precision", "snv_recall"]


def read_fasta(path):
    seqs, name = {}, None
    for ln in open(path):
        ln = ln.strip()
        if ln.startswith(">"):
            name = ln[1:]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(ln.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def site_calls(hap, ref, snps):
    """Align hap within ref; return (start, end, edit distance, {site: base or '-'})."""
    r = edlib.align(hap, ref, mode="HW", task="path")
    start, end = r["locations"][0]
    t, q, calls = start, 0, {}
    for n, op in re.findall(r"(\d+)([=XID])", r["cigar"]):
        n = int(n)
        if op in "=X":
            for _ in range(n):
                if t in snps:
                    calls[t] = hap[q]
                t += 1; q += 1
        elif op == "I":                 # base in hap, not in ref
            q += n
        else:                           # "D": base in ref, not in hap
            for _ in range(n):
                if t in snps:
                    calls[t] = "-"
                t += 1
    return start, end + 1, r["editDistance"], calls


def classify(hap, var0, var1, snps, call):
    start, end, _, calls = site_calls(hap, var0, snps)
    n_min = sum(calls[s] == snps[s][1] for s in calls)
    n_maj = sum(calls[s] == snps[s][0] for s in calls)
    if n_min + n_maj == 0:
        label = "no_sites"
    elif n_min / (n_min + n_maj) >= call:
        label = "var1"
    elif n_min / (n_min + n_maj) <= 1 - call:
        label = "var0"
    else:
        label = "mixed"
    own = var1 if label == "var1" else var0
    ed = edlib.align(hap, own, mode="HW", task="distance")["editDistance"]
    return label, n_min + n_maj, (end - start) / len(var0), 1000 * ed / len(hap)


def truth_share(path):
    """Realized minor share of the molecules, from the strand-mixed summary."""
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["metric"] == "minor_share_molecules" and r["group"] == "truth":
            return float(r["value"])
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True, help="results/minor_haplotypes")
    ap.add_argument("--call", type=float, default=0.9,
                    help="share of a haplotype's site calls needed to label it var0 or var1")
    ap.add_argument("--min-sites", type=float, default=0.0,
                    help="share of the substitution sites a haplotype must cover to be assigned (reviewer, "
                         "2026-10-26: sensitivity of the assignment to short haplotypes); default 0, none")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    rows = []
    for d in sorted(glob.glob(os.path.join(a.root, "rvhaplo", "*", "*_acc0*"))):
        arm = os.path.basename(os.path.dirname(d))
        lib, acc = os.path.basename(d).rsplit("_", 1)
        m = re.match(r"div([0-9.]+)_minor([0-9.]+)$", lib)
        data = os.path.join(a.root, "data", lib)
        var0 = list(read_fasta(os.path.join(data, "fragments.fa.ref.fa")).values())[0]
        snps = {}
        for r in csv.DictReader(open(os.path.join(data, "fragments.fa.snps.tsv")), delimiter="\t"):
            p = int(r["pos"])
            assert var0[p] == r["major"], f"{lib}: snps.tsv does not match the major haplotype at {p}"
            snps[p] = (r["major"], r["minor"])
        var1 = list(var0)
        for p, (_, mn) in snps.items():
            var1[p] = mn
        var1 = "".join(var1)
        row = dict(divergence=m.group(1), minor_frac=float(m.group(2)) / 100,
                   minor_share_truth=truth_share(os.path.join(a.root, "mixed_strands", "runs", lib, "summary.tsv")),
                   acc=acc, arm=arm, snv_true=len(snps))
        done = glob.glob(os.path.join(d, "runs", "*.done"))
        if not done:
            row["status"] = "unfinished"
            rows.append(row); continue
        run = done[0][:-len(".done")]
        st = open(run + ".status").read().split()
        row["status"], row["reads"] = st[0], st[1]
        fa = os.path.join(run, "rvhaplo_haplotypes.fasta")
        haps = read_fasta(fa) if os.path.exists(fa) else {}
        labels, best = {"var0": 0, "var1": 0, "mixed": 0, "no_sites": 0, "short": 0}, {}
        minor_ab = 0.0
        for name, seq in haps.items():
            ab = float(re.search(r"abundance_([0-9.eE-]+)", name).group(1))
            label, n_sites, span, err = classify(seq, var0, var1, snps, a.call)
            if label in ("var0", "var1") and n_sites < a.min_sites * len(snps):
                label = "short"
            labels[label] += 1
            if label == "var1":
                minor_ab += ab
            if label in ("var0", "var1") and (n_sites, span) > best.get(label, (-1, -1, 0))[:2]:
                best[label] = (n_sites, span, err)
        row.update(haplotypes=len(haps), **labels,
                   correct=int(len(haps) == 2 and labels["var0"] == 1 and labels["var1"] == 1),
                   minor_abundance=round(minor_ab, 4))
        for h in ("var0", "var1"):
            if h in best:
                row[f"{h}_span"] = round(best[h][1], 3)
                row[f"{h}_err_per_kb"] = round(best[h][2], 2)
        snv = os.path.join(run, "rvhaplo_snv.txt")
        called = set()
        if os.path.exists(snv):
            called = {int(x) - 1 for x in open(snv).readline().split() if x.isdigit()}
        tp = len(called & set(snps))
        row.update(snv_called=len(called), snv_tp=tp,
                   snv_precision=round(tp / len(called), 3) if called else "",
                   snv_recall=round(tp / len(snps), 3))
        rows.append(row)

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}: {len(rows)} runs, "
          f"{sum(r.get('status') == 'unfinished' for r in rows)} unfinished")


if __name__ == "__main__":
    main()
