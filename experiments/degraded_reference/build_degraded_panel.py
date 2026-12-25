#!/usr/bin/env python3
"""Build degraded viral panels for the reference-degradation experiment.

The synthetic reads are simulated from sequences in the viral panel, so aligning them back to
that panel gives coordinate-based deduplicators a perfect reference. Real samples rarely have one:
the sampled strain is usually absent from the database, and reads must align to a relative. This
script removes the source sequences, and increasingly distant relatives of them, from the panel.

Sources are every viral-panel accession that any read in the library was simulated from (the
truth table's seq_id), on-target or background. For each panel accession we compute its identity
to the closest source, in the same spirit as the paper's pairwise identity:

    identity = matching bases / max(length of accession, length of source)

from a minimap2 genome-to-genome alignment (-x asm20, which covers divergence down to ~80%),
summing matches over all alignment blocks of that accession-source pair. A tier removes every
accession whose identity to some source is at or above the tier's threshold:

    exact  >= 0.9999   the sources themselves and exact copies of them
    id99   >= 0.99
    id97   >= 0.97
    id95   >= 0.95

Accessions with no alignment to any source are kept (identity 0). The host genome is not touched.

Outputs, in --outdir:
    panel_<tier>.fasta            the degraded viral panel
    removed_<tier>.txt            accessions removed
    source_identity.tsv           per panel accession: closest source and identity
    nearest_retained.tsv          per source and tier: best identity among RETAINED accessions,
                                  i.e. how close the best remaining reference is to the truth
    summary.tsv                   per tier: removed, kept, and nearest-retained identity quantiles
"""
import argparse
import gzip
import os
import subprocess
import sys
from collections import defaultdict
from statistics import median

DEFAULT_TIERS = "exact:0.9999,id99:0.99,id97:0.97,id95:0.95"


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True, help="a library's truth.tsv (any accuracy tier)")
    ap.add_argument("--viral-panel", required=True, help="the full viral panel FASTA")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--tiers", default=DEFAULT_TIERS, help=f"name:threshold list (default {DEFAULT_TIERS})")
    ap.add_argument("--threads", type=int, default=8)
    return ap.parse_args()


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if name is not None:
        yield name, "".join(buf)


def main():
    a = parse_args()
    tiers = []
    for spec in a.tiers.split(","):
        n, t = spec.split(":")
        tiers.append((n, float(t)))
    os.makedirs(a.outdir, exist_ok=True)

    # Sources: every seq_id in the truth table that is a viral-panel accession.
    seqids = set()
    with open(a.truth) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        si = hdr.index("seq_id")
        for ln in fh:
            seqids.add(ln.rstrip("\n").split("\t")[si])

    panel = dict(read_fasta(a.viral_panel))
    sources = sorted(s for s in seqids if s in panel)
    if not sources:
        sys.exit("no truth seq_id is in the viral panel -- wrong panel or truth table?")
    print(f"{len(panel)} panel accessions, {len(sources)} are read sources", file=sys.stderr)

    src_fa = os.path.join(a.outdir, "sources.fasta")
    with open(src_fa, "w") as fh:
        for s in sources:
            fh.write(f">{s}\n{panel[s]}\n")

    # Panel (query) against sources (target). -N/-p keep secondary hits so every close source of
    # an accession is seen, not only its best one.
    paf = os.path.join(a.outdir, "panel_vs_sources.paf")
    if not os.path.exists(paf):
        with open(paf + ".tmp", "w") as out:
            subprocess.run(["minimap2", "-c", "-x", "asm20", "-t", str(a.threads),
                            "--secondary=yes", "-N", "200", "-p", "0.5",
                            src_fa, a.viral_panel], stdout=out, stderr=subprocess.DEVNULL,
                           check=True)
        os.replace(paf + ".tmp", paf)

    matches = defaultdict(int)          # (accession, source) -> matching bases over all blocks
    lens = {}
    with open(paf) as fh:
        for ln in fh:
            c = ln.split("\t")
            q, ql, t, tl, nm = c[0], int(c[1]), c[5], int(c[6]), int(c[9])
            matches[(q, t)] += nm
            lens[q], lens[t] = ql, tl
    ident = defaultdict(dict)           # accession -> {source: identity}
    for (q, t), nm in matches.items():
        ident[q][t] = min(1.0, nm / max(lens[q], lens[t]))
    # A source is always identical to itself, whether or not minimap2 reported the self-hit.
    for s in sources:
        ident[s][s] = 1.0

    with open(os.path.join(a.outdir, "source_identity.tsv"), "w") as fh:
        fh.write("accession\tclosest_source\tidentity\n")
        for acc in panel:
            if ident.get(acc):
                s, v = max(ident[acc].items(), key=lambda kv: kv[1])
                fh.write(f"{acc}\t{s}\t{v:.5f}\n")
            else:
                fh.write(f"{acc}\t.\t0\n")

    summary = []
    near = open(os.path.join(a.outdir, "nearest_retained.tsv"), "w")
    near.write("tier\tsource\tnearest_retained_accession\tidentity\n")
    for name, thr in [("full", 2.0)] + tiers:
        removed = {acc for acc, d in ident.items() if d and max(d.values()) >= thr}
        kept = [acc for acc in panel if acc not in removed]
        # Best remaining reference for each source, among retained accessions.
        best = {s: (".", 0.0) for s in sources}
        for acc in kept:
            for s, v in ident.get(acc, {}).items():
                if v > best[s][1]:
                    best[s] = (acc, v)
        vals = sorted(v for _, v in best.values())
        for s in sources:
            near.write(f"{name}\t{s}\t{best[s][0]}\t{best[s][1]:.5f}\n")
        q = lambda f: vals[min(len(vals) - 1, int(f * len(vals)))]
        summary.append((name, thr, len(removed), len(kept), q(0.05), median(vals), q(0.95),
                        sum(1 for v in vals if v == 0.0)))
        if name != "full":
            with open(os.path.join(a.outdir, f"removed_{name}.txt"), "w") as fh:
                fh.write("".join(f"{r}\n" for r in sorted(removed)))
        with open(os.path.join(a.outdir, f"panel_{name}.fasta"), "w") as fh:
            for acc in kept:
                fh.write(f">{acc}\n{panel[acc]}\n")
    near.close()

    with open(os.path.join(a.outdir, "summary.tsv"), "w") as fh:
        fh.write("tier\tthreshold\tremoved\tkept\tnearest_p05\tnearest_median\tnearest_p95\t"
                 "sources_with_no_relative\n")
        for r in summary:
            fh.write(f"{r[0]}\t{'-' if r[0] == 'full' else r[1]}\t{r[2]}\t{r[3]}\t"
                     f"{r[4]:.4f}\t{r[5]:.4f}\t{r[6]:.4f}\t{r[7]}\n")
    for r in summary:
        print(f"{r[0]:6}  removed {r[2]:6d}  kept {r[3]:6d}  nearest retained identity to a "
              f"source: p05 {r[4]:.3f}  median {r[5]:.3f}  p95 {r[6]:.3f}  "
              f"(no relative: {r[7]})", file=sys.stderr)


if __name__ == "__main__":
    main()
