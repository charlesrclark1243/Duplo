#!/usr/bin/env python3
"""Are the reads only Duplo deduplicates in the oral samples really outside the viral panel (advisor,
2026-11-05)? Every Duplo cluster whose reads all lack an alignment to the panel (duplo_only_dedup.py;
Picard MarkDuplicates and SAMtools markdup cannot group them) is tested for panel membership by
sequence: Duplo's consensus for the cluster (one sequence per cluster, not its reads) is searched against
the panel itself with BLAST (slurm/common/duplo_only_panel_blast.sh). Membership is by sequence, not by
species name: NCBI files isolates of one virus under different species names (porcine astrovirus 4
under Mamastrovirus suisvulgaris and suisorientalis), so a name check misses panel viruses.

  extract    every all-unaligned cluster of every sample: its consensus ({sample}_dedup.fastq.gz, the
             record <member read>_cons<size>) -> <out>/queries/chunk<NNN>.fasta (--chunk per file),
             named <sample>|<cluster>|<size>; <out>/clusters.tsv lists them
  summarize  the BLAST tables <out>/blast/chunk<NNN>.tsv (outfmt 6: qseqid sseqid pident length qstart
             qend sstart send evalue bitscore qlen slen) -> <out>/panel_hits.tsv, one row per cluster:
             best panel hit (by bit score), its identity, aligned length, share of the consensus
             aligned, the hit's virus (results/experiments/oral/species_map, TELSVirus name and NCBI
             species); a cluster is a panel match when its best hit has e-value <= --evalue and at least
             --min-len aligned bases. Prints the totals by clusters and by reads, and by virus.
  duplo_only_panel_blast.py extract | summarize [--out results/duplo_only/oral/panel_blast]
"""
import argparse
import csv
import glob
import gzip
import json
import os
import re
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_identity import coord_groups  # noqa: E402


def sample_consensus(args):
    s, duplo_dir, bam_dir = args
    d = json.load(open(os.path.join(duplo_dir, f"{s}_clusters.json")))
    _, aligned = coord_groups(os.path.join(bam_dir, f"{s}.sorted.bam"))
    keep = {str(c): m for c, m in d.items() if str(c) != "-1" and len(m) >= 2 and not any(x in aligned for x in m)}
    member = {x: c for c, m in keep.items() for x in m}
    out, c = {}, None
    with gzip.open(os.path.join(duplo_dir, f"{s}_dedup.fastq.gz"), "rt") as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                m = re.match(r"@(\S+)_cons(\d+)", line)
                c = member.get(m.group(1)) if m else None
            elif i % 4 == 1 and c is not None:
                out[c] = line.strip()
                c = None
    rows = [(s, c, len(m), out.get(c)) for c, m in keep.items()]
    return rows


def extract(a):
    samples = sorted(os.path.basename(b)[:-len(".sorted.bam")] for b in glob.glob(os.path.join(a.bam_dir, "*.sorted.bam"))
                     if os.path.exists(os.path.join(a.duplo_dir, os.path.basename(b)[:-len(".sorted.bam")] + "_clusters.json")))
    with Pool(a.jobs) as p:
        parts = p.map(sample_consensus, [(s, a.duplo_dir, a.bam_dir) for s in samples])
    rows = [r for part in parts for r in part]
    missing = [r for r in rows if r[3] is None]
    rows = [r for r in rows if r[3] is not None]
    qd = os.path.join(a.out, "queries")
    os.makedirs(qd, exist_ok=True)
    for f in glob.glob(os.path.join(qd, "chunk*.fasta")):
        os.remove(f)
    with open(os.path.join(a.out, "clusters.tsv"), "w") as t:
        t.write("query\tsample\tcluster\tsize\tlength\n")
        for k in range(0, len(rows), a.chunk):
            with open(os.path.join(qd, f"chunk{k // a.chunk:03d}.fasta"), "w") as f:
                for s, c, n, seq in rows[k:k + a.chunk]:
                    q = f"{s}|{c}|{n}"
                    f.write(f">{q}\n{seq}\n")
                    t.write(f"{q}\t{s}\t{c}\t{n}\t{len(seq)}\n")
    n_chunks = (len(rows) + a.chunk - 1) // a.chunk
    print(f"{len(samples)} samples: {len(rows):,} all-unaligned clusters with a consensus "
          f"({sum(r[2] for r in rows):,} reads), {len(missing)} without one; {n_chunks} chunks of up to {a.chunk:,}")


def summarize(a):
    names, species = {}, {}
    for r in csv.DictReader(open(a.species_map), delimiter="\t"):
        names[r["accession"]] = r["table_label"]
        species[r["accession"]] = r["species_name"]
    best = {}
    for f in sorted(glob.glob(os.path.join(a.out, "blast", "chunk*.tsv"))):
        for line in open(f):
            x = line.rstrip("\n").split("\t")
            q, bits = x[0], float(x[9])
            if q not in best or bits > float(best[q][9]):
                best[q] = x
    clusters = list(csv.DictReader(open(os.path.join(a.out, "clusters.tsv")), delimiter="\t"))
    done = {os.path.basename(f)[:-4] for f in glob.glob(os.path.join(a.out, "blast", "chunk*.tsv"))}
    rows = []
    for c in clusters:
        b = best.get(c["query"])
        r = dict(query=c["query"], sample=c["sample"], cluster=c["cluster"], size=int(c["size"]), length=int(c["length"]))
        if b:
            acc = b[1]
            r.update(panel_hit=acc, identity=float(b[2]), aligned=int(b[3]), query_share=round(int(b[3]) / int(b[10]), 3),
                     evalue=float(b[8]), bitscore=float(b[9]), virus=names.get(acc, ""), species=species.get(acc, ""))
            r["panel_match"] = int(r["evalue"] <= a.evalue and r["aligned"] >= a.min_len)
        else:
            r.update(panel_hit="", panel_match=0)
        rows.append(r)
    cols = ["query", "sample", "cluster", "size", "length", "panel_match", "panel_hit", "identity", "aligned", "query_share",
            "evalue", "bitscore", "virus", "species"]
    with open(os.path.join(a.out, "panel_hits.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    n, reads = len(rows), sum(r["size"] for r in rows)
    m = [r for r in rows if r["panel_match"]]
    any_hit = [r for r in rows if r["panel_hit"]]
    print(f"{len(done)} chunks searched; {n:,} clusters ({reads:,} reads)")
    print(f"any panel hit (e <= search cutoff): {len(any_hit):,} clusters ({sum(r['size'] for r in any_hit):,} reads)")
    print(f"panel match (e <= {a.evalue:g}, >= {a.min_len} bp aligned): {len(m):,} clusters ({len(m) / n:.2%}), "
          f"{sum(r['size'] for r in m):,} reads ({sum(r['size'] for r in m) / reads:.2%})")
    if m:
        ids = sorted(r["identity"] for r in m)
        shares = sorted(r["query_share"] for r in m)
        print(f"  identity median {ids[len(ids) // 2]:.1f}% (range {ids[0]:.1f}-{ids[-1]:.1f}); share of consensus aligned "
              f"median {shares[len(shares) // 2]:.2f}")
        for key in ("species", "virus"):
            cnt = {}
            for r in m:
                k = r[key] or "?"
                cl, rd = cnt.get(k, (0, 0))
                cnt[k] = (cl + 1, rd + r["size"])
            print(f"  by {key} (clusters, reads):")
            for k, (cl, rd) in sorted(cnt.items(), key=lambda x: -x[1][1])[:20]:
                print(f"    {k:55s} {cl:8,d} {rd:10,d}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["extract", "summarize"])
    ap.add_argument("--duplo-dir", default="results/oral_samples")
    ap.add_argument("--bam-dir", default="results/experiments/oral/oral_samples/picard")
    ap.add_argument("--species-map", default="results/experiments/oral/species_map/species_map.tsv")
    ap.add_argument("--chunk", type=int, default=10000)
    ap.add_argument("--evalue", type=float, default=1e-10)
    ap.add_argument("--min-len", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--out", default="results/duplo_only/oral/panel_blast")
    a = ap.parse_args()
    extract(a) if a.step == "extract" else summarize(a)


if __name__ == "__main__":
    main()
