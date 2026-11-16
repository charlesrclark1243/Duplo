#!/usr/bin/env python3
"""How alike are two RVHaplo runs' haplotypes (user, 2026-11-02: root cause of the differences between
deduplicators, steps 1-2)? For the resampling runs of slurm/haplotypes/oral_resample.sh and the original
runs of each sample (Duplo, TELSVirus, Picard, SAMtools; oral_haplotypes.sh), every run's haplotypes are
placed on the reference (mafft --addfragments --keeplength) and, within --window, each haplotype with at
least --min-bases bases there is matched to the nearest haplotype of the other run: substitutions over the
positions both cover (at least 200), as a share of them. For each pair of runs:
  identical       the two rvhaplo_haplotypes.fasta files have the same sequences (names aside)
  n_a, n_b        haplotypes in the window
  match_01, match_05  share of haplotypes, of both runs pooled, whose nearest in the other is within 0.1% / 0.5%
  major_dist      median distance to the nearest for haplotypes of at least 5% abundance
Comparisons: step 1 (rep1 vs rep2 and rep3; vs thr2 and the original Duplo run, 14 threads), step 2 (random subsets of
TELSVirus's reads at one size, seed against seed; and each against TELSVirus's full run), and the
deduplicators (Duplo vs Picard, SAMtools, TELSVirus; Picard vs SAMtools).
Step 3 (read composition): Duplo, and Picard, against random subsets of TELSVirus's reads of Duplo's read
count, to set beside step 2's subset against subset. Step 4 (where the differences are): every substitution
between a haplotype and its nearest is classed as at a variable site of either run (rvhaplo_snv.txt,
1-based reference positions) or not, and as in a homopolymer of the reference (3 or more identical bases)
or not: at_snv_share, homopolymer_share.
Writes results/haplotypes_oral/resample/comparison.tsv and prints a summary by kind of comparison.
  compare_haplotype_sets.py [--window 2631-4105]
"""
import argparse
import csv
import itertools
import re
import statistics
import subprocess
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
R = REPO / "results/haplotypes_oral/resample"


def fasta(path):
    out, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line.upper())
    return {k: "".join(v) for k, v in out.items()}


def placed(fa, ref, s, e, min_bases):
    """[(abundance, window row)] of the haplotypes of fa with at least min_bases bases in the window."""
    haps = fasta(fa)
    if not haps:
        return []
    with tempfile.NamedTemporaryFile("w", suffix=".fa") as t:
        t.write("".join(f">{n}\n{q}\n" for n, q in haps.items()))
        t.flush()
        out = subprocess.run(["mafft", "--quiet", "--thread", "4", "--addfragments", t.name, "--keeplength", str(ref)],
                             capture_output=True, text=True, check=True).stdout
    with tempfile.NamedTemporaryFile("w", suffix=".fa") as t:
        t.write(out)
        t.flush()
        m = fasta(t.name)
    m.pop(next(iter(fasta(ref))))
    rows = []
    for n, q in m.items():
        w = q[s:e]
        if sum(b != "-" for b in w) >= min_bases:
            ab = re.search(r"abundance_([0-9.eE+-]+)", n)
            rows.append((float(ab.group(1)) if ab else 0.0, w))
    return rows


def dist(a, b):
    """(distance, window indices of the substitutions) over the positions both cover, or None."""
    both = [(i, x, y) for i, (x, y) in enumerate(zip(a, b)) if x in "ACGT" and y in "ACGT"]
    if len(both) < 200:
        return None
    diff = [i for i, x, y in both if x != y]
    return len(diff) / len(both), diff


def nearest(A, B):
    """[(abundance, distance, substitution indices)] of each haplotype of A to its nearest in B."""
    out = []
    for ab, q in A:
        ds = [d for d in (dist(q, r) for _, r in B) if d is not None]
        if ds:
            d, diff = min(ds, key=lambda x: x[0])
            out.append((ab, d, diff))
    return out


def homopolymer(seq, i, k=3):
    """Position i lies in a run of at least k identical bases of seq."""
    b = seq[i]
    lo = hi = i
    while lo > 0 and seq[lo - 1] == b:
        lo -= 1
    while hi < len(seq) - 1 and seq[hi + 1] == b:
        hi += 1
    return hi - lo + 1 >= k


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--window", default="2631-4105")
    ap.add_argument("--min-bases", type=int, default=50)
    a = ap.parse_args()
    s, e = (int(x) for x in a.window.split("-"))
    s -= 1
    tasks = list(csv.DictReader(open(R / "tasks.tsv"), delimiter="\t"))
    acc = tasks[0]["accession"]
    ref = REPO / f"resources/{acc}.fna"
    dirs = {(r["sample"], r["arm"]): r["dir"] for r in csv.DictReader(open(REPO / "results/haplotypes_oral/tasks.tsv"), delimiter="\t")
            if r["accession"] == acc}
    rows = []
    for sample in dict.fromkeys(t["sample"] for t in tasks):
        runs = {}
        for t in tasks:
            if t["sample"] == sample:
                runs[t["label"]] = R / f"{sample}_{t['label']}" / "runs" / acc / "rvhaplo_haplotypes.fasta"
        for arm in ("duplo", "telsvirus", "picard", "samtools"):
            for b in ("results/haplotypes_oral", "results/haplotypes_pastv4"):
                p = REPO / b / dirs[(sample, arm)] / "runs" / acc / "rvhaplo_haplotypes.fasta"
                if p.exists():
                    runs[arm] = p
                    break
        runs = {k: v for k, v in runs.items() if v.exists()}
        snv = {k: {int(x) for x in (v.parent / "rvhaplo_snv.txt").read_text().split()}
               for k, v in runs.items() if (v.parent / "rvhaplo_snv.txt").exists()}
        refseq = next(iter(fasta(ref).values()))[s:e]
        cache = {k: placed(v, ref, s, e, a.min_bases) for k, v in runs.items()}
        pairs = [("step1 reruns, same threads", "rep1", x) for x in ("rep2", "rep3")]
        pairs += [("step1 other thread count", "rep1", x) for x in ("thr2", "duplo")]
        for size in ("dsize", "mid"):
            pairs += [(f"step2 subsets at {size}, seed vs seed", f"{size}_s{i}", f"{size}_s{j}") for i, j in ((1, 2), (1, 3), (2, 3))]
            pairs += [(f"step2 subset at {size} vs full TELSVirus", f"{size}_s{i}", "telsvirus") for i in (1, 2, 3)]
        pairs += [("tools: Duplo vs " + x, "duplo", x) for x in ("picard", "samtools", "telsvirus")]
        pairs += [("tools: Picard vs SAMtools", "picard", "samtools")]
        pairs += [("step3 Duplo vs random subset at Duplo's size", "duplo", f"dsize_s{i}") for i in (1, 2, 3)]
        pairs += [("step3 Picard vs random subset at Duplo's size", "picard", f"dsize_s{i}") for i in (1, 2, 3)]
        for kind, x, y in pairs:
            if x not in cache or y not in cache:
                continue
            same = sorted(fasta(runs[x]).values()) == sorted(fasta(runs[y]).values())
            nx, ny = nearest(cache[x], cache[y]), nearest(cache[y], cache[x])
            pool = nx + ny
            major = [d for ab, d, _ in pool if ab >= 0.05]
            sites = snv.get(x, set()) | snv.get(y, set())
            diffs = [i for _, _, df in pool for i in df]
            rows.append(dict(sample=sample, kind=kind, a=x, b=y, identical=same, n_a=len(cache[x]), n_b=len(cache[y]),
                             match_01=round(sum(d <= 0.001 for _, d, _ in pool) / len(pool), 3) if pool else "",
                             match_05=round(sum(d <= 0.005 for _, d, _ in pool) / len(pool), 3) if pool else "",
                             major_dist=round(statistics.median(major), 4) if major else "",
                             substitutions=len(diffs),
                             at_snv_share=round(sum(s + 1 + i in sites for i in diffs) / len(diffs), 3) if diffs else "",
                             homopolymer_share=round(sum(homopolymer(refseq, i) for i in diffs) / len(diffs), 3) if diffs else ""))
    with open(R / "comparison.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {R / 'comparison.tsv'}: {len(rows)} comparisons\n")
    print(f"{'kind':47s} {'n':>3s} {'identical':>9s} {'match<=0.1%':>12s} {'match<=0.5%':>12s} {'major dist':>11s} {'at SNV':>7s} {'homopol':>8s}")
    for kind in dict.fromkeys(r["kind"] for r in rows):
        g = [r for r in rows if r["kind"] == kind]
        m1 = [r["match_01"] for r in g if r["match_01"] != ""]
        m5 = [r["match_05"] for r in g if r["match_05"] != ""]
        md = [r["major_dist"] for r in g if r["major_dist"] != ""]
        sub = sum(r["substitutions"] for r in g)
        snv_s = sum(r["at_snv_share"] * r["substitutions"] for r in g if r["at_snv_share"] != "") / sub if sub else float("nan")
        hom_s = sum(r["homopolymer_share"] * r["substitutions"] for r in g if r["homopolymer_share"] != "") / sub if sub else float("nan")
        print(f"{kind:47s} {len(g):3d} {sum(r['identical'] for r in g):5d}/{len(g):<3d} "
              f"{statistics.mean(m1) if m1 else float('nan'):12.2f} {statistics.mean(m5) if m5 else float('nan'):12.2f} "
              f"{100 * statistics.median(md) if md else float('nan'):10.2f}% {snv_s:7.2f} {hom_s:8.2f}")


if __name__ == "__main__":
    main()
