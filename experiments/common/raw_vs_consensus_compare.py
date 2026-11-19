#!/usr/bin/env python3
"""Compare the core_nt search of Duplo's consensus sequences with the search of the raw member reads of
the same clusters (plan and pre-specified criteria: results/duplo_only/oral/raw_blast/PLAN.md).

Hits are filtered exactly as in duplo_only_nt_allhits.py (whose constants and taxonomy code are reused):
viral subject, cluster with no panel hit, whole-genome record (two title rules), not SARS-CoV-2,
accession not in the panel, no adapter 12-mer in the aligned part of the query. A raw query
<sample>|<cluster>|<size>|<read> belongs to the cluster of consensus query <sample>|<cluster>|<size>.
The length rule's per-species reference length comes from the full consensus search for both sets.

  --validate   first rebuild ranked_allhits.tsv from the full consensus search with this code and stop
               unless every species' genome fraction matches (guards the copied filters)
  --samples    samples to compare: 'complete' (every sample whose raw chunks all have .done markers,
               the default) or a comma-separated list
Writes <out>/species.tsv (per species: GF in each set), <out>/clusters.tsv (per cluster: species of the
consensus and of its members, agreement, identities) and <out>/summary.txt.

  raw_vs_consensus_compare.py [--validate] [--samples complete] [--out results/duplo_only/oral/raw_blast/compare]
"""
import argparse
import csv
import glob
import os
import statistics as st
import sys
from collections import Counter, defaultdict

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from duplo_only_nt_allhits import ADAPTERS, COLS, K, PHAGE, gf, taxonomy  # noqa: E402

BAD = (r"partial|ribosomal|rrna|rdna|mrna[^a-z]*$|clone|bac |fosmid|microsatellite|allele|amplicon|"
       r"primer|fragment|satellite|ltr|repeat|region|intergenic|spacer|gel band|plasmid|chain [a-z0-9]+,")
GENE = r"[^a-z]cds|gene[^r]|gene$"
NOT_IN = "species not in panel"


def cluster_of(q):
    return "|".join(q.split("|")[:3])


def read_viral(files, keep_sample=None):
    rows = []
    for c in files:
        for line in open(c):
            x = line.rstrip("\n").split("\t")
            if x[14] == "Viruses" and (keep_sample is None or x[0].split("|", 1)[0] in keep_sample):
                rows.append(x)
    h = pd.DataFrame(rows, columns=COLS)
    for c in ("pident", "evalue", "bitscore"):
        h[c] = h[c].astype(float)
    for c in ("length", "qstart", "qend", "sstart", "send", "qlen", "slen"):
        h[c] = h[c].astype(int)
    return h


def annotate(h, tax):
    lineage, species, name, _ = tax
    tx = {}
    for s in h.staxid.unique():
        try:
            lin = lineage(int(s))
        except ValueError:
            lin = []
        tx[s] = (species(int(s)) if lin else None) or -1, bool(PHAGE & set(lin))
    h["sp"] = h.staxid.map(lambda s: tx[s][0])
    h["phage"] = h.staxid.map(lambda s: tx[s][1]) | h.ssciname.str.contains("phage", case=False, na=False)
    h["spname"] = [name.get(s, n) for s, n in zip(h.sp, h.ssciname)]
    low = h.stitle.str.lower().fillna("")
    h["_strong"] = (low.str.contains(r"complete genome|complete sequence|complete genomic") & ~low.str.contains(BAD)
                    & ~low.str.contains(GENE))
    h["_notpartial"] = ~low.str.contains("partial")
    h["_rule2"] = (low.str.contains(r"complete genome|complete sequence|complete genomic|genomic sequence|genome assembly")
                   & ~low.str.contains(r"[^a-z]cds|gene[^r]|gene$|segment"))
    return h


def filtered(h, ref, nopanel, panel_acc, panel_sp, seqs, km):
    rule1 = h._strong | (h._notpartial & (h.slen >= 0.9 * h.sp.map(ref).fillna(float("inf"))))
    h = h[rule1 & h._rule2]
    h = h[h["query"].map(cluster_of).isin(nopanel)]
    h = h[~h.ssciname.str.contains("Severe acute respiratory syndrome coronavirus 2", na=False)
          & ~h.acc.str.split(".").str[0].isin(panel_acc)].copy()
    h["cls"] = h.sp.isin(panel_sp).map({True: "species in panel, accession not", False: NOT_IN})
    h["adapter"] = [any(seqs[q][s - 1:e][i:i + K] in km for i in range(e - s + 2 - K))
                    for q, s, e in zip(h["query"], h.qstart, h.qend)]
    h = h[~h.adapter].copy()
    h["lo"] = h[["sstart", "send"]].min(axis=1)
    h["hi"] = h[["sstart", "send"]].max(axis=1)
    return h


def species_gf(h):
    """Best genome fraction per (cls, phage, spname), all hits; ties by clusters as in allhits."""
    if h.empty:
        return pd.DataFrame(columns=["cls", "phage", "spname", "acc", "GF", "clusters"])
    g = h.groupby(["cls", "phage", "spname", "acc"]).apply(lambda y: pd.Series({
        "GF": gf(y), "clusters": y["query"].map(cluster_of).nunique()}), include_groups=False).reset_index()
    return g.sort_values(["GF", "clusters"], ascending=False).drop_duplicates(["cls", "phage", "spname"])


def load_seqs(fastas, need):
    seqs, q = {}, None
    for f in fastas:
        for line in open(f):
            if line[0] == ">":
                q = line[1:].strip()
                q = q if q in need else None
                if q:
                    seqs[q] = []
            elif q:
                seqs[q].append(line.strip())
    return {k: "".join(x).upper() for k, x in seqs.items()}


def best_hits(files, keep_sample, species):
    """Best hit (highest bit score) per query over all kingdoms: query -> (species taxid or taxid, pident)."""
    best = {}
    for c in files:
        for line in open(c):
            x = line.rstrip("\n").split("\t")
            q = x[0]
            if q.split("|", 1)[0] not in keep_sample:
                continue
            b = float(x[9])
            if q not in best or b > best[q][0]:
                best[q] = (b, x[12], float(x[2]))
    out = {}
    for q, (_, t, p) in best.items():
        try:
            t0 = int(t.split(";")[0])
            out[q] = (species(t0) or t0, p)
        except ValueError:
            out[q] = (None, p)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    R = "results/duplo_only/oral"
    ap.add_argument("--consensus-blast", default=f"{R}/nt_blast")
    ap.add_argument("--raw", default=f"{R}/raw_blast")
    ap.add_argument("--panel-hits", default=f"{R}/panel_blast/panel_hits.tsv")
    ap.add_argument("--consensus-queries", default=f"{R}/panel_blast/queries")
    ap.add_argument("--ranked", default=f"{R}/nt_blast/allhits/ranked_allhits.tsv")
    ap.add_argument("--taxdump", default=f"{R}/nt_blast/panel_disjoint/taxdump")
    ap.add_argument("--species-map", default="results/experiments/oral/species_map/species_map.tsv")
    ap.add_argument("--panel-fasta", default="../TELSVirus/resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta")
    ap.add_argument("--samples", default="complete")
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--out", default=f"{R}/raw_blast/compare")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    log = open(os.path.join(a.out, "summary.txt"), "w")

    def say(s=""):
        print(s)
        log.write(s + "\n")

    tax = taxonomy(a.taxdump)
    lineage, species, name, merged = tax
    sm = pd.read_csv(a.species_map, sep="\t", dtype=str)
    fa = [line[1:].split()[0] for line in open(a.panel_fasta) if line.startswith(">")]
    panel_acc = {x.split(".")[0] for x in list(sm.accession) + list(sm.ncbi_accession_version) + fa}
    panel_sp = {merged.get(int(t), int(t)) for t in sm.species_taxid}
    panel_sp |= {s for s in (species(int(t)) for t in sm.sequence_taxid.unique()) if s}
    p = pd.read_csv(a.panel_hits, sep="\t", usecols=["query", "sample", "size", "panel_hit"], low_memory=False)
    nopanel = set(p.loc[p.panel_hit.isna(), "query"])
    rc = lambda s: s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))  # noqa: E731
    km = {x[i:i + K] for s in ADAPTERS for x in (s, rc(s)) for i in range(len(x) - K + 1)}

    cons_files = sorted(glob.glob(os.path.join(a.consensus_blast, "chunk[0-9][0-9][0-9].tsv")))
    cons_all = annotate(read_viral(cons_files), tax)
    ref = cons_all[cons_all._strong].groupby("sp").slen.max()
    cons_fastas = sorted(glob.glob(os.path.join(a.consensus_queries, "chunk*.fasta")))

    if a.validate:
        seqs = load_seqs(cons_fastas, set(cons_all["query"]))
        mine = species_gf(filtered(cons_all, ref, nopanel, panel_acc, panel_sp, seqs, km))
        ranked = pd.read_csv(a.ranked, sep="\t")
        m = ranked.merge(mine, on=["cls", "phage", "spname"], how="outer", suffixes=("_ranked", "_here"), indicator=True)
        bad = m[(m._merge != "both") | ((m.GF_ranked - m.GF_here).abs() > 1e-9)]
        say(f"validation: {len(ranked)} species in ranked_allhits.tsv, {len(mine)} rebuilt, {len(bad)} mismatches")
        if len(bad):
            say(bad[["cls", "spname", "acc_ranked", "GF_ranked", "acc_here", "GF_here"]].head(20).to_string(index=False))
            sys.exit("validation failed: the copied filters do not reproduce ranked_allhits.tsv")

    # samples to compare
    members = pd.read_csv(os.path.join(a.raw, "members.tsv"), sep="\t")
    members["chunk"] = members.index // 10000
    done = {int(os.path.basename(f)[5:8]) for f in glob.glob(os.path.join(a.raw, "chunk[0-9][0-9][0-9].tsv.done"))}
    if a.samples == "complete":
        keep = {s for s, g in members.groupby("sample") if set(g.chunk) <= done}
    else:
        keep = set(a.samples.split(","))
    nsel = members["sample"].nunique()
    say(f"samples compared: {len(keep)} of {nsel} ({'all raw chunks done' if a.samples == 'complete' else 'given'}); "
        f"raw chunks done {len(done)}")
    mk = members[members["sample"].isin(keep)]
    say(f"  clusters {mk["query"].map(cluster_of).nunique():,}, member reads {len(mk):,}")

    raw_files = [os.path.join(a.raw, f"chunk{c:03d}.tsv") for c in sorted(set(mk.chunk))]
    raw = annotate(read_viral(raw_files, keep), tax)
    cons = cons_all[cons_all["query"].str.split("|").str[0].isin(keep)].copy()
    raw_seqs = load_seqs([os.path.join(a.raw, "queries", f"chunk{c:03d}.fasta") for c in sorted(set(mk.chunk))],
                         set(raw["query"]))
    cons_seqs = load_seqs(cons_fastas, set(cons["query"]))
    fr = filtered(raw, ref, nopanel, panel_acc, panel_sp, raw_seqs, km)
    fc = filtered(cons, ref, nopanel, panel_acc, panel_sp, cons_seqs, km)
    gr, gc = species_gf(fr), species_gf(fc)
    sp = gr.merge(gc, on=["cls", "phage", "spname"], how="outer", suffixes=("_raw", "_consensus"))
    sp = sp[sp.cls == NOT_IN].copy()
    sp[["GF_raw", "GF_consensus"]] = sp[["GF_raw", "GF_consensus"]].fillna(0)
    sp.sort_values("GF_raw", ascending=False).to_csv(os.path.join(a.out, "species.tsv"), sep="\t", index=False)

    say("\nCriterion 1 (pre-specified: >= 80%): non-panel viral species at >= 25% genome fraction")
    for thr in (25, 50):
        R_, C_ = set(sp.spname[sp.GF_raw >= thr]), set(sp.spname[sp.GF_consensus >= thr])
        anyc = set(sp.spname[sp.GF_consensus > 0])
        tag = "  <- criterion 1" if thr == 25 else ""
        say(f"  >= {thr}%: raw {len(R_)}, consensus {len(C_)}, both {len(R_ & C_)}; recovery "
            f"{len(R_ & C_) / len(R_):.1%} ({len(R_ & C_)}/{len(R_)}){tag}" if R_ else f"  >= {thr}%: raw finds none")
        if R_:
            say(f"    raw species with any kept consensus hit: {len(R_ & anyc)}/{len(R_)}; "
                f"consensus-only species: {len(C_ - R_)}")
    both = sp[(sp.GF_raw > 0) | (sp.GF_consensus > 0)]
    d = both.GF_raw - both.GF_consensus
    say(f"\nComparison 2 (descriptive): {len(both)} species with a kept hit in either set; GF raw - consensus "
        f"median {d.median():.1f} points, within 10 points for {(d.abs() <= 10).sum()} ({(d.abs() <= 10).mean():.1%})")
    t3 = pd.read_csv(a.ranked, sep="\t").head(10)
    say("  Table 3 genomes' species in these samples (GF raw / consensus):")
    for n in t3.spname:
        r = sp[sp.spname == n]
        say(f"    {n:<52} " + (f"{r.GF_raw.iloc[0]:5.1f} / {r.GF_consensus.iloc[0]:5.1f}" if len(r) else "not found in either"))

    # criterion 3: per-cluster agreement on unfiltered best hits
    bc = best_hits(cons_files, keep, species)
    br = best_hits(raw_files, keep, species)
    memb = defaultdict(list)
    for q, v in br.items():
        memb[cluster_of(q)].append(v)
    rows = []
    for c, v in bc.items():
        if v[0] is None or c not in memb:
            continue
        ms = [m for m in memb[c] if m[0] is not None]
        if not ms:
            continue
        cnt = Counter(m[0] for m in ms)
        top = max(cnt.values())
        agree = cnt.get(v[0], 0) == top
        size = int(c.split("|")[2])
        same = [m[1] for m in ms if m[0] == v[0]]
        rows.append(dict(cluster=c, size=size, members_hit=len(ms), consensus_species=v[0],
                         majority_species=";".join(str(k) for k, n in cnt.items() if n == top), agree=int(agree),
                         consensus_identity=v[1], member_identity_median=st.median(same) if same else ""))
    cl = pd.DataFrame(rows)
    cl.to_csv(os.path.join(a.out, "clusters.tsv"), sep="\t", index=False)
    cl["size_bin"] = pd.cut(cl["size"], [1, 2, 5, 20, float("inf")], labels=["2", "3-5", "6-20", ">20"]).astype(str)
    big = cl[cl["size"] >= 3]
    say(f"\nCriterion 3 (pre-specified: >= 80%): per-cluster species agreement, clusters of >= 3 reads: "
        f"{big.agree.mean():.1%} ({big.agree.sum():,}/{len(big):,})")
    for b, g in cl.groupby("size_bin"):
        say(f"  size {b:>4}: {g.agree.mean():.1%} of {len(g):,} clusters")
    ag = cl[(cl.agree == 1) & (cl.member_identity_median != "")].copy()
    ag["diff"] = ag.consensus_identity - ag.member_identity_median.astype(float)
    say("\nComparison 4 (descriptive): identity of agreeing hits, consensus - median member (points)")
    for b, g in ag.groupby("size_bin"):
        say(f"  size {b:>4}: median {g['diff'].median():+.2f}, consensus higher in {(g['diff'] > 0).mean():.1%} of {len(g):,}")
    log.close()


if __name__ == "__main__":
    main()
