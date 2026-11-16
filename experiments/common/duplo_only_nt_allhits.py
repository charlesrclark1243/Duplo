#!/usr/bin/env python3
"""Genome fraction (GF) of the viral genomes hit by the panel-disjoint Duplo-only clusters, counting every
BLAST hit rather than each cluster's best hit only. A cluster's consensus that aligns to two stretches of a
genome, or that reaches a genome other than its best-scoring subject, adds to that genome's GF here; under
the best-hit-only count it does not.

Input is the core_nt BLAST of the cluster consensuses (slurm/common/duplo_only_nt_blast.sh: megablast,
e-value <= 1e-5, outfmt 6 qseqid saccver pident length qstart qend sstart send evalue bitscore qlen slen
staxid ssciname sskingdom stitle, one table per query chunk in --blast-dir). That search keeps at most 5
subjects per query (-max_target_seqs 5), so a cluster's hit on a genome is missing whenever 5 other records
outscore it: GF here is a lower bound, most so for species with many near-identical records in core_nt.

Kept HSPs:
  * subject kingdom Viruses, on a cluster with no panel hit (duplo_only_panel_blast.py summarize,
    <panel-hits>: panel_hit empty)
  * subject is a whole-genome record, by its title (two rules, both required):
      - the rule of the earlier genome-only pass: title says complete genome / complete sequence / complete
        genomic, with no partial, ribosomal, rRNA, clone, plasmid, region, ... and no cds or gene; or the
        record is not partial and at least 90% as long as the species' longest such record
      - and the title says complete genome / complete sequence / complete genomic / genomic sequence /
        genome assembly, with no cds, gene or segment. This drops records that pass only by length but are
        titled as genes (Porcine bocavirus KY426738.1, "NS1, NP, and VP1-VP2 genes, complete cds")
  * not SARS-CoV-2, accession (version ignored) not in the panel (species map or panel FASTA)
  * not adapter-on-adapter: no TruSeq or ONT adapter 12-mer (either strand) inside the aligned part of the
    consensus (consensus sequences from <queries>/chunk<NNN>.fasta)

Per genome: GF = union of the aligned subject intervals / genome length x 100, over every kept HSP;
GF_best_hit_only = the same with only each cluster's highest-bit-score kept HSP. Species are NCBI species
(taxdump lineage of staxid); a species is "in panel" when the panel holds that species under another
accession, and phage when its lineage includes a bacteriophage clade (Caudoviricetes, Microviricetes,
Inoviridae, Leviviricetes, Tectiviridae, Corticoviridae, Cystoviridae) or its name says phage.

Writes to --out:
  per_genome_allhits.tsv   one row per (species, genome): slen, hsps, clusters, GF, median identity, title
  ranked_allhits.tsv       each species' highest-GF genome, with species totals (sp_hsps, sp_clusters,
                           sp_genomes, sp_samples) and GF_best_hit_only, ranked by GF
Prints, per group (in panel / not in panel non-phage / not in panel phage), how many species reach GF >= 50
and >= 25 with all hits and with the best hit only, then the --top non-panel viral genomes by GF.

  duplo_only_nt_allhits.py [--out results/duplo_only/oral/nt_blast/allhits] [--top 10]
"""
import argparse
import glob
import os

import pandas as pd

COLS = "query acc pident length qstart qend sstart send evalue bitscore qlen slen staxid ssciname kingdom stitle".split()
PHAGE = {2731619, 10841, 10860, 2842243, 10656, 10659, 10877}
ADAPTERS = ["GATCGGAAGAGCACACGTCTGAACTCCAGTCACATCTCGTATGCCGTCTTCTGCTTG",  # TruSeq read 1 adapter
            "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",  # TruSeq universal
            "AATGTACTTCGTTCAGTTACGTATTGCT",  # ONT
            "GCTTGGGTGTTTAACCTTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA"]  # ONT
K = 12
GROUPS = (("species in panel, accession not", None), ("species not in panel", False), ("species not in panel", True))


def taxonomy(d):
    parent, rank, name, merged = {}, {}, {}, {}
    for l in open(os.path.join(d, "nodes.dmp")):
        f = l.split("\t|\t"); parent[int(f[0])], rank[int(f[0])] = int(f[1]), f[2]
    for l in open(os.path.join(d, "names.dmp")):
        f = l.split("\t|\t")
        if f[3].startswith("scientific name"):
            name[int(f[0])] = f[1]
    for l in open(os.path.join(d, "merged.dmp")):
        f = l.split("\t|\t"); merged[int(f[0])] = int(f[1].split("\t")[0])

    def lineage(t):
        t, out = merged.get(t, t), []
        while t in parent and t != 1:
            out.append(t); t = parent[t]
        return out

    def species(t):
        return next((x for x in lineage(t) if rank.get(x) == "species"), None)
    return lineage, species, name, merged


def union(lo, hi):
    n = e = 0
    for a, b in sorted(zip(lo, hi)):
        if a > e:
            n += b - a + 1; e = b
        elif b > e:
            n += b - e; e = b
    return n


def gf(y):
    return 100 * union(y.lo, y.hi) / y.slen.iloc[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blast-dir", default="results/duplo_only/oral/nt_blast", help="core_nt tables chunk<NNN>.tsv")
    ap.add_argument("--panel-hits", default="results/duplo_only/oral/panel_blast/panel_hits.tsv")
    ap.add_argument("--queries", default="results/duplo_only/oral/panel_blast/queries", help="consensus FASTA per chunk")
    ap.add_argument("--taxdump", default="results/duplo_only/oral/nt_blast/panel_disjoint/taxdump",
                    help="NCBI taxdump: nodes.dmp, names.dmp, merged.dmp")
    ap.add_argument("--species-map", default="results/experiments/oral/species_map/species_map.tsv")
    ap.add_argument("--panel-fasta", default="../TELSVirus/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta")
    ap.add_argument("--out", default="results/duplo_only/oral/nt_blast/allhits")
    ap.add_argument("--top", type=int, default=10, help="non-panel viral genomes listed, by GF")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    pd.set_option("display.width", 250, "display.max_colwidth", 60, "display.max_rows", 200)

    lineage, species, name, merged = taxonomy(a.taxdump)
    sm = pd.read_csv(a.species_map, sep="\t", dtype=str)
    fa = [l[1:].split()[0] for l in open(a.panel_fasta) if l.startswith(">")]
    panel_acc = {x.split(".")[0] for x in list(sm.accession) + list(sm.ncbi_accession_version) + fa}
    panel_sp = {merged.get(int(t), int(t)) for t in sm.species_taxid}
    panel_sp |= {s for s in (species(int(t)) for t in sm.sequence_taxid.unique()) if s}

    # viral HSPs of every chunk (field 15, sskingdom); the tables are 1.3 GB, so filter while reading
    chunks = sorted(glob.glob(os.path.join(a.blast_dir, "chunk[0-9][0-9][0-9].tsv")))
    rows = [l.rstrip("\n").split("\t") for c in chunks for l in open(c) if l.split("\t", 15)[14] == "Viruses"]
    h = pd.DataFrame(rows, columns=COLS)
    for c in ("pident", "evalue", "bitscore"):
        h[c] = h[c].astype(float)
    for c in ("length", "qstart", "qend", "sstart", "send", "qlen", "slen"):
        h[c] = h[c].astype(int)
    tx = {}
    for s in h.staxid.unique():
        try:
            lin = lineage(int(s))
        except ValueError:  # multiple taxids ("a;b") or none
            lin = []
        tx[s] = (species(int(s)) if lin else None) or -1, bool(PHAGE & set(lin))
    h["sp"] = h.staxid.map(lambda s: tx[s][0])
    h["phage"] = h.staxid.map(lambda s: tx[s][1]) | h.ssciname.str.contains("phage", case=False, na=False)
    h["spname"] = [name.get(s, n) for s, n in zip(h.sp, h.ssciname)]
    n0 = len(h)

    # whole-genome records, rule 1 (the earlier genome-only pass)
    low = h.stitle.str.lower().fillna("")
    bad = low.str.contains(r"partial|ribosomal|rrna|rdna|mrna[^a-z]*$|clone|bac |fosmid|microsatellite|allele|amplicon|"
                           r"primer|fragment|satellite|ltr|repeat|region|intergenic|spacer|gel band|plasmid|chain [a-z0-9]+,")
    gene = low.str.contains(r"[^a-z]cds|gene[^r]|gene$")
    strong = low.str.contains(r"complete genome|complete sequence|complete genomic") & ~bad & ~gene
    ref = h[strong].groupby("sp").slen.max()
    rule1 = strong | (~low.str.contains("partial") & (h.slen >= 0.9 * h.sp.map(ref).fillna(float("inf"))))
    # rule 2: the title itself names a genome, and no gene or segment
    rule2 = (low.str.contains(r"complete genome|complete sequence|complete genomic|genomic sequence|genome assembly")
             & ~low.str.contains(r"[^a-z]cds|gene[^r]|gene$|segment"))
    h["genome"] = rule1 & rule2

    p = pd.read_csv(a.panel_hits, sep="\t", usecols=["query", "sample", "size", "panel_hit"], low_memory=False)
    p = p[p.panel_hit.isna()].set_index("query")
    h = h[h["query"].isin(p.index)]
    n1 = len(h)
    h = h[h.genome & ~h.ssciname.str.contains("Severe acute respiratory syndrome coronavirus 2", na=False)
          & ~h.acc.str.split(".").str[0].isin(panel_acc)].copy()
    h["sample"] = h["query"].map(p["sample"])
    h["cls"] = h.sp.isin(panel_sp).map({True: GROUPS[0][0], False: GROUPS[1][0]})

    # adapter-on-adapter: an adapter 12-mer inside the aligned piece of the consensus
    rc = lambda s: s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))  # noqa: E731
    km = {x[i:i + K] for s in ADAPTERS for x in (s, rc(s)) for i in range(len(x) - K + 1)}
    need, seqs, q = set(h["query"]), {}, None
    for c in chunks:
        for l in open(os.path.join(a.queries, os.path.basename(c)[:-4] + ".fasta")):
            if l[0] == ">":
                q = l[1:].strip()
                q = q if q in need else None
                if q:
                    seqs[q] = []
            elif q:
                seqs[q].append(l.strip())
    seqs = {k: "".join(x).upper() for k, x in seqs.items()}
    h["adapter"] = [any(seqs[q][s - 1:e][i:i + K] in km for i in range(e - s + 2 - K))
                    for q, s, e in zip(h["query"], h.qstart, h.qend)]
    print(f"viral HSPs {n0:,} | on panel-disjoint clusters {n1:,} | whole-genome, non-panel, not SARS-CoV-2 {len(h):,} "
          f"| adapter-on-adapter {int(h.adapter.sum()):,}")
    h = h[~h.adapter].copy()
    h["lo"] = h[["sstart", "send"]].min(axis=1); h["hi"] = h[["sstart", "send"]].max(axis=1)
    print(f"kept: {len(h):,} HSPs, {h['query'].nunique():,} clusters, {h.acc.nunique():,} genomes, {h.spname.nunique():,} species")

    key = ["cls", "phage", "spname", "acc"]
    g = h.groupby(key).apply(lambda y: pd.Series({
        "slen": int(y.slen.iloc[0]), "hsps": len(y), "clusters": y["query"].nunique(), "GF": gf(y),
        "ident": y.pident.median(), "title": y.stitle.iloc[0]}), include_groups=False).reset_index()
    bh = h.sort_values("bitscore", ascending=False).drop_duplicates("query")
    ob = bh.groupby(["spname", "acc"]).apply(gf, include_groups=False).groupby(level="spname").max()
    sp = h.groupby("spname").agg(sp_hsps=("query", "size"), sp_clusters=("query", "nunique"),
                                 sp_genomes=("acc", "nunique"), sp_samples=("sample", "nunique"))
    best = g.sort_values(["GF", "clusters"], ascending=False).drop_duplicates(key[:3]).join(sp, on="spname")
    best["GF_best_hit_only"] = best.spname.map(ob).fillna(0)
    g.to_csv(os.path.join(a.out, "per_genome_allhits.tsv"), sep="\t", index=False)
    best.to_csv(os.path.join(a.out, "ranked_allhits.tsv"), sep="\t", index=False)

    for lbl, ph in GROUPS:
        y = best[best.cls == lbl] if ph is None else best[(best.cls == lbl) & (best.phage == ph)]
        tag = "" if ph is None else (" | phage" if ph else " | non-phage")
        print(f"{lbl}{tag}: {len(y)} species | GF>=50 all hits {(y.GF >= 50).sum()}, best hit only "
              f"{(y.GF_best_hit_only >= 50).sum()} | GF>=25 all hits {(y.GF >= 25).sum()}, best hit only "
              f"{(y.GF_best_hit_only >= 25).sum()}")
    gain = best.GF - best.GF_best_hit_only
    print(f"GF gain from all hits: median {gain.median():.2f}, mean {gain.mean():.2f}, >=10 points {(gain >= 10).sum()} of {len(best)}")

    t = best[best.cls == GROUPS[1][0]].head(a.top).assign(type=lambda d: d.phage.map({True: "phage", False: "non-phage"}))
    print(f"\ntop {a.top} non-panel viral genomes by GF (all hits):")
    print(t[["spname", "type", "acc", "slen", "GF", "GF_best_hit_only", "hsps", "clusters", "sp_samples", "ident"]]
          .round(1).to_string(index=False))


if __name__ == "__main__":
    main()
