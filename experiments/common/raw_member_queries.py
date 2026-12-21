#!/usr/bin/env python3
"""Raw-read control for the core_nt search of Duplo's off-panel clusters (main-text Results, viruses absent from the viral database).

Duplo's consensus sequences of the all-unaligned clusters (duplo_only_panel_blast.py extract:
results/duplo_only/oral/panel_blast/clusters.tsv and queries/) were searched against core_nt
(slurm/common/duplo_only_nt_blast.sh). Reads Duplo leaves unclustered are the same with or without
deduplication, so the only difference between searching Duplo's output and searching the raw reads lies
inside these clusters: one consensus per cluster against the reads it replaced. This script writes, for
a list of samples, every member read of those samples' clusters (from Duplo's own input,
{sample}_trimmed.fastq.gz, by the read ids in {sample}_clusters.json), for the identical search
(slurm/common/raw_member_nt_blast.sh).

Query names extend the consensus query names: <sample>|<cluster>|<size>|<read id>, so a raw hit maps
back to its cluster and to the consensus query <sample>|<cluster>|<size>.

  select   choose samples by the rule fixed in PLAN.md (written before any raw search):
           samples with at most --max-reads member reads, split into five quintiles by member reads,
           and from each the --per-quintile samples whose clusters hit the most Table 3 genomes in the
           consensus search (ties by sample id) -> <out>/samples.tsv
  extract  member reads of the selected samples -> <out>/queries/chunk<NNN>.fasta (--chunk reads per
           file, the chunk size of the consensus search) and <out>/members.tsv (query, sample, cluster,
           size, read, length)

  raw_member_queries.py select | extract [--out results/duplo_only/oral/raw_blast]
"""
import argparse
import csv
import glob
import gzip
import json
import os
from collections import Counter, defaultdict

# Table 3 genomes (allhits/ranked_allhits.tsv, top 10 non-panel genomes by genome fraction, 2026-11-13)
TOP10 = ["MG883715.1", "NC_023878.1", "KT264758.1", "NC_096938.1", "KU043398.1", "OP549870.1",
         "NC_035476.1", "PP511627.1", "PP511359.1", "PP511826.1"]


def select(a):
    reads, ncl = Counter(), Counter()
    for r in csv.DictReader(open(a.clusters), delimiter="\t"):
        reads[r["sample"]] += int(r["size"])
        ncl[r["sample"]] += 1
    top = defaultdict(set)
    for f in sorted(glob.glob(os.path.join(a.consensus_blast, "chunk[0-9][0-9][0-9].tsv"))):
        for line in open(f):
            q, acc, _ = line.split("\t", 2)
            if acc in TOP10:
                top[q.split("|")[0]].add(acc)
    cand = sorted((s for s in reads if reads[s] <= a.max_reads), key=lambda s: (reads[s], s))
    n = len(cand)
    rows = []
    for i in range(5):
        b = cand[i * n // 5:(i + 1) * n // 5]
        for s in sorted(b, key=lambda s: (-len(top[s]), s))[:a.per_quintile]:
            rows.append((s, i + 1, reads[s], ncl[s], len(top[s])))
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "samples.tsv"), "w") as f:
        f.write("sample\tquintile\tmember_reads\tclusters\ttable3_genomes\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    tot = sum(r[2] for r in rows)
    print(f"{len(rows)} samples of {n} eligible (<= {a.max_reads:,} member reads): {tot:,} member reads, "
          f"{sum(r[3] for r in rows):,} clusters, {-(-tot // a.chunk)} chunks of {a.chunk:,}")


def extract(a):
    samples = [r["sample"] for r in csv.DictReader(open(os.path.join(a.out, "samples.tsv")), delimiter="\t")]
    want = set(samples)
    cl = defaultdict(dict)  # sample -> cluster -> size (clusters with a consensus query)
    for r in csv.DictReader(open(a.clusters), delimiter="\t"):
        if r["sample"] in want:
            cl[r["sample"]][r["cluster"]] = int(r["size"])
    qd = os.path.join(a.out, "queries")
    os.makedirs(qd, exist_ok=True)
    for f in glob.glob(os.path.join(qd, "chunk*.fasta")):
        os.remove(f)
    k = n = 0
    fa = None
    man = open(os.path.join(a.out, "members.tsv"), "w")
    man.write("query\tsample\tcluster\tsize\tread\tlength\n")
    for s in samples:
        d = json.load(open(os.path.join(a.duplo_dir, f"{s}_clusters.json")))
        member = {}
        for c, size in cl[s].items():
            m = d[c]
            if len(m) != size:
                raise SystemExit(f"{s} cluster {c}: {len(m)} members in clusters.json, {size} in clusters.tsv")
            for x in m:
                member[x] = (c, size)
        found = 0
        with gzip.open(os.path.join(a.duplo_dir, f"{s}_trimmed.fastq.gz"), "rt") as f:
            rid = None
            for i, line in enumerate(f):
                if i % 4 == 0:
                    rid = line[1:].split()[0]
                elif i % 4 == 1 and rid in member:
                    c, size = member[rid]
                    if n % a.chunk == 0:
                        if fa:
                            fa.close()
                        fa = open(os.path.join(qd, f"chunk{k:03d}.fasta"), "w")
                        k += 1
                    q = f"{s}|{c}|{size}|{rid}"
                    seq = line.strip()
                    fa.write(f">{q}\n{seq}\n")
                    man.write(f"{q}\t{s}\t{c}\t{size}\t{rid}\t{len(seq)}\n")
                    n += 1
                    found += 1
        if found != len(member):
            raise SystemExit(f"{s}: {found:,} of {len(member):,} member reads found in {s}_trimmed.fastq.gz")
        print(f"{s}: {len(cl[s]):,} clusters, {found:,} member reads")
    if fa:
        fa.close()
    man.close()
    print(f"{len(samples)} samples: {n:,} member reads in {k} chunks of up to {a.chunk:,}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["select", "extract"])
    ap.add_argument("--clusters", default="results/duplo_only/oral/panel_blast/clusters.tsv")
    ap.add_argument("--consensus-blast", default="results/duplo_only/oral/nt_blast")
    ap.add_argument("--duplo-dir", default="results/oral_samples")
    ap.add_argument("--out", default="results/duplo_only/oral/raw_blast")
    ap.add_argument("--max-reads", type=int, default=60000)
    ap.add_argument("--per-quintile", type=int, default=5)
    ap.add_argument("--chunk", type=int, default=10000)
    a = ap.parse_args()
    select(a) if a.step == "select" else extract(a)


if __name__ == "__main__":
    main()
