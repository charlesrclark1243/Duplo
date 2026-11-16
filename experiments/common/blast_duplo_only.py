#!/usr/bin/env python3
"""What are the reads only Duplo deduplicates in the oral samples (advisor, 2026-11-05)? Duplo clusters
whose reads all lack an alignment to the viral panel (duplo_only_dedup.py: Picard MarkDuplicates and
SAMtools markdup cannot group them) are sampled, with unaligned reads Duplo left unclustered (singletons,
--singletons) as a comparison: what is duplicated against what is not, and Duplo's consensus sequence for each is searched
against NCBI's nucleotide database with BLAST over the web (Biopython NCBIWWW.qblast), to see what they
are and to check that they are not in the panel.

  1. select    every all-unaligned Duplo cluster of every sample is listed (cluster_identity.coord_groups
               on the Picard BAM for the aligned reads); --top of the largest and --random more drawn at
               random (seeded) are kept -> <out>/selected.tsv, <out>/queries.fasta (each cluster's
               consensus from {sample}_dedup.fastq.gz: the record named <member read>_cons<size>)
  2. blast     the queries in batches of --batch per request (blastn, --db, megablast unless --blastn),
               one XML per batch in <out>/xml/, skipped when present, so an interrupted run resumes.
               NCBI's usage guidelines are followed: an email (--email or NCBI_EMAIL) is sent with each
               request, requests are spaced (qblast waits between them and polls each search at most
               once a minute), and the default sample is small (50 queries, 5 requests)
  3. annotate  every hit BLAST returned (up to --hits per query, default 1: the best hit only): accession, title, identity,
               query coverage, e-value, its NCBI species and domain (Entrez esummary on nuccore, efetch on
               taxonomy), and whether its accession is in the panel (version ignored) and whether its
               species is one of the panel's species (results/experiments/oral/species_map)
               -> <out>/all_hits.tsv. Per query (<out>/hits.tsv): the best hit, and over all its hits
               whether any accession or any species is in the panel, with the best such hit
  blast_duplo_only.py --email you@institution.edu [--top 25 --random 25 --batch 10] [--steps select,blast,annotate]
      [--dry-run: select only, no request to NCBI]
"""
import argparse
import csv
import glob
import gzip
import io
import json
import os
import random
import re
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_identity import coord_groups  # noqa: E402

PANEL = os.path.join(os.environ.get("TELSVIRUS_REPO", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "TELSVirus")),
                     "resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta")


def unaligned_clusters(args):
    s, duplo_dir, bam_dir = args
    d = json.load(open(os.path.join(duplo_dir, f"{s}_clusters.json")))
    _, aligned = coord_groups(os.path.join(bam_dir, f"{s}.sorted.bam"))
    clusters = [(s, str(c), len(m)) for c, m in d.items()
                if str(c) != "-1" and len(m) >= 2 and not any(x in aligned for x in m)]
    singles = [(s, "read:" + x, 1) for c, m in d.items() for x in m
               if (str(c) == "-1" or len(m) == 1) and x not in aligned]
    return clusters, singles


def select(a):
    samples = sorted(os.path.basename(b)[:-len(".sorted.bam")] for b in glob.glob(os.path.join(a.bam_dir, "*.sorted.bam"))
                     if os.path.exists(os.path.join(a.duplo_dir, os.path.basename(b)[:-len(".sorted.bam")] + "_clusters.json")))
    with Pool(a.jobs) as p:
        parts = p.map(unaligned_clusters, [(s, a.duplo_dir, a.bam_dir) for s in samples])
    allc = [c for cl, _ in parts for c in cl]
    singles = [x for _, sg in parts for x in sg]
    print(f"{len(allc):,} all-unaligned Duplo clusters and {len(singles):,} unaligned singletons in {len(samples)} samples")
    allc.sort(key=lambda x: -x[2])
    top = allc[:a.top]
    rest = allc[a.top:]
    rnd = random.Random(a.seed).sample(rest, min(a.random, len(rest)))
    chosen = [(*c, "top") for c in top] + [(*c, "random") for c in rnd]
    chosen += [(*x, "singleton") for x in random.Random(a.seed + 1).sample(singles, min(a.singletons, len(singles)))]
    # consensus of each chosen cluster: the dedup record named <member>_cons<size>
    need = {}
    for s, c, n, how in chosen:
        need.setdefault(s, {})[c] = (n, how)
    seqs = {}
    for s, cl in need.items():
        reads = {c[5:]: c for c in cl if c.startswith("read:")}   # singletons: the read itself
        if reads:
            with gzip.open(a.reads.format(s=s), "rt") as f:
                for i, line in enumerate(f):
                    if i % 4 == 0:
                        c = reads.get(line[1:].split()[0])
                    elif i % 4 == 1 and c is not None:
                        seqs[(s, c)] = (line.strip(), c[5:])
                        c = None
        cl = {c: v for c, v in cl.items() if not c.startswith("read:")}
        if not cl:
            continue
        d = json.load(open(os.path.join(a.duplo_dir, f"{s}_clusters.json")))
        member = {x: c for c in cl for x in d[c]}
        with gzip.open(os.path.join(a.duplo_dir, f"{s}_dedup.fastq.gz"), "rt") as f:
            for i, line in enumerate(f):
                if i % 4 == 0:
                    m = re.match(r"@(\S+)_cons(\d+)", line)
                    c = member.get(m.group(1)) if m else None
                elif i % 4 == 1 and c is not None:
                    seqs[(s, c)] = (line.strip(), m.group(0)[1:])
                    c = None
    rows = []
    for s, c, n, how in chosen:
        if (s, c) not in seqs:
            print(f"no consensus found for {s} cluster {c}; skipped")
            continue
        seq, name = seqs[(s, c)]
        q = f"{s}_{c[5:]}_single" if c.startswith("read:") else f"{s}_c{c}"
        rows.append(dict(query=q, sample=s, cluster=c, size=n, chosen=how, consensus=name, length=len(seq), seq=seq))
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "selected.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[k for k in rows[0] if k != "seq"], delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(a.out, "queries.fasta"), "w") as f:
        f.writelines(f">{r['query']}\n{r['seq']}\n" for r in rows)
    sizes = [r["size"] for r in rows]
    print(f"selected {len(rows)} queries ({sum(r['chosen'] == 'top' for r in rows)} largest clusters, "
          f"{sum(r['chosen'] == 'random' for r in rows)} random clusters, "
          f"{sum(r['chosen'] == 'singleton' for r in rows)} random unaligned singletons); sizes {min(sizes)}-{max(sizes)}, "
          f"consensus lengths {min(r['length'] for r in rows)}-{max(r['length'] for r in rows)} bp")


def read_fasta(path):
    out, name = [], None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].strip()
            out.append([name, ""])
        else:
            out[-1][1] += line.strip()
    return out


def blast(a):
    from Bio.Blast import NCBIWWW
    NCBIWWW.email = a.email
    q = read_fasta(os.path.join(a.out, "queries.fasta"))
    xdir = os.path.join(a.out, "xml")
    os.makedirs(xdir, exist_ok=True)
    for k in range(0, len(q), a.batch):
        part = q[k:k + a.batch]
        x = os.path.join(xdir, f"batch{k // a.batch:03d}.xml")
        if os.path.exists(x) and os.path.getsize(x) > 0:
            continue
        print(f"batch {k // a.batch + 1} of {(len(q) + a.batch - 1) // a.batch}: {len(part)} queries, "
              f"{time.strftime('%H:%M:%S')}", flush=True)
        h = NCBIWWW.qblast("blastn", a.db, "".join(f">{n}\n{s}\n" for n, s in part), megablast=not a.blastn,
                           hitlist_size=a.hits, expect=a.evalue, format_type="XML")
        data = h.read()
        with open(x + ".tmp", "w") as f:
            f.write(data)
        os.rename(x + ".tmp", x)
        time.sleep(10)   # NCBI: no more than one request every 10 seconds


def annotate(a):
    from Bio import Entrez
    from Bio.Blast import NCBIXML
    Entrez.email = a.email
    panel = {l[1:].split()[0].split(".")[0] for l in open(PANEL) if l.startswith(">")}
    sp_panel = {r["species_name"] for r in csv.DictReader(open(a.species_map), delimiter="\t")}
    sel = {r["query"]: r for r in csv.DictReader(open(os.path.join(a.out, "selected.tsv")), delimiter="\t")}
    hits = {}   # query -> [hit dicts, BLAST's order]
    for x in sorted(glob.glob(os.path.join(a.out, "xml", "*.xml"))):
        for rec in NCBIXML.parse(open(x)):
            qn = rec.query.split()[0]
            hits[qn] = []
            for rank, al in enumerate(rec.alignments, 1):
                hp = al.hsps[0]
                covered = set()
                for h in al.hsps:
                    covered.update(range(min(h.query_start, h.query_end), max(h.query_start, h.query_end) + 1))
                hits[qn].append(dict(rank=rank, accession=al.accession, title=al.hit_def[:120],
                                     identity=round(hp.identities / hp.align_length, 4),
                                     query_coverage=round(len(covered) / rec.query_length, 3), evalue=hp.expect))
    accs = sorted({h["accession"] for hs in hits.values() for h in hs})
    taxid, lineage = {}, {}
    for k in range(0, len(accs), 100):
        for d in Entrez.read(Entrez.esummary(db="nuccore", id=",".join(accs[k:k + 100]))):
            taxid[d["AccessionVersion"].split(".")[0]] = str(int(d["TaxId"]))
        time.sleep(0.4)
    tids = sorted(set(taxid.values()))
    for k in range(0, len(tids), 100):
        for t in Entrez.read(Entrez.efetch(db="taxonomy", id=",".join(tids[k:k + 100]))):
            ranks = {x["Rank"]: x["ScientificName"] for x in t.get("LineageEx", [])}
            ranks[t["Rank"]] = t["ScientificName"]
            lineage[t["TaxId"]] = (ranks.get("species", t["ScientificName"]),
                                   ranks.get("superkingdom", ranks.get("domain", ranks.get("acellular root", ""))))
        time.sleep(0.4)
    for qn, hs in hits.items():
        for h in hs:
            acc = h["accession"].split(".")[0]
            h["species"], h["kingdom"] = lineage.get(taxid.get(acc, ""), ("", ""))
            h["accession_in_panel"] = int(acc in panel)
            h["species_in_panel"] = int(h["species"] in sp_panel)
    acols = ["query", "rank", "accession", "title", "identity", "query_coverage", "evalue", "species", "kingdom",
             "accession_in_panel", "species_in_panel"]
    with open(os.path.join(a.out, "all_hits.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=acols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for qn, hs in hits.items():
            for h in hs:
                w.writerow(dict(query=qn, **h))
    best = {qn: (hs[0] if hs else None) for qn, hs in hits.items()}
    rows = []
    for qn, r in sel.items():
        b = best.get(qn, "missing")
        row = dict(query=qn, sample=r["sample"], size=r["size"], chosen=r["chosen"], length=r["length"])
        if b == "missing":
            row.update(status="not searched")
        elif b is None:
            row.update(status="no hit")
        else:
            hs = hits[qn]
            inp = [h for h in hs if h["species_in_panel"] or h["accession_in_panel"]]
            row.update(status="hit", **{k: v for k, v in b.items() if k != "rank"}, n_hits=len(hs),
                       any_accession_in_panel=int(any(h["accession_in_panel"] for h in hs)),
                       any_species_in_panel=int(any(h["species_in_panel"] for h in hs)),
                       best_panel_hit=(f"rank {inp[0]['rank']} {inp[0]['accession']} {inp[0]['species']} "
                                       f"id {inp[0]['identity']} cov {inp[0]['query_coverage']}") if inp else "")
        rows.append(row)
    cols = ["query", "sample", "size", "chosen", "length", "status", "accession", "title", "identity", "query_coverage",
            "evalue", "species", "kingdom", "accession_in_panel", "species_in_panel", "n_hits",
            "any_accession_in_panel", "any_species_in_panel", "best_panel_hit"]
    with open(os.path.join(a.out, "hits.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    for group in ("top", "random", "singleton"):
        g = [r for r in rows if sel[r["query"]]["chosen"] == group]
        if not g:
            continue
        hit = [r for r in g if r["status"] == "hit"]
        print(f"\n== {group}: {len(g)} queries, {len(hit)} with a hit, {sum(r['status'] == 'no hit' for r in g)} with none, "
              f"{sum(r['status'] == 'not searched' for r in g)} not searched")
        print(f"best hit's accession in the panel: {sum(r['accession_in_panel'] for r in hit)}; "
              f"its species in the panel: {sum(r['species_in_panel'] for r in hit)}")
        print(f"any of a query's hits (up to {a.hits}) with an accession in the panel: "
              f"{sum(r['any_accession_in_panel'] for r in hit)}; with a species in the panel: "
              f"{sum(r['any_species_in_panel'] for r in hit)}")
        for key in ("kingdom", "species"):
            cnt = {}
            for r in hit:
                cnt[r[key] or "?"] = cnt.get(r[key] or "?", 0) + 1
            print(f"best hit by {key}: " + "; ".join(f"{k} {v}" for k, v in sorted(cnt.items(), key=lambda x: -x[1])[:15]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL", ""))
    ap.add_argument("--steps", default="select,blast,annotate")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--random", type=int, default=25)
    ap.add_argument("--singletons", type=int, default=0,
                    help="also unaligned reads Duplo left unclustered, at random: a comparison for the clusters")
    ap.add_argument("--reads", default="results/oral_samples/{s}_trimmed.fastq.gz")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--batch", type=int, default=10)
    ap.add_argument("--db", default="core_nt")
    ap.add_argument("--blastn", action="store_true", help="blastn instead of megablast (more sensitive, slower)")
    ap.add_argument("--hits", type=int, default=1)
    ap.add_argument("--evalue", type=float, default=1e-10)
    ap.add_argument("--duplo-dir", default="results/oral_samples")
    ap.add_argument("--bam-dir", default="results/experiments/oral/oral_samples/picard")
    ap.add_argument("--species-map", default="results/experiments/oral/species_map/species_map.tsv")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--out", default="results/duplo_only/oral/blast")
    a = ap.parse_args()
    steps = ["select"] if a.dry_run else a.steps.split(",")
    if any(s in steps for s in ("blast", "annotate")) and not a.email:
        sys.exit("NCBI requires an email address with each request: pass --email or set NCBI_EMAIL")
    if "select" in steps:
        select(a)
    if "blast" in steps:
        blast(a)
    if "annotate" in steps:
        annotate(a)


if __name__ == "__main__":
    main()
