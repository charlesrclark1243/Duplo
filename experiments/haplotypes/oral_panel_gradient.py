#!/usr/bin/env python3
"""Graded degraded viral panels for the oral Picard / SAMtools reruns (user, 2026-11-03: "why not generate a
gradient from like 10% to 50% with 5% skips? are we also performing realistic targeted subsampling?").
Extends oral_degraded_panels.py (rand50, no_suisvulgaris) with two series, from the TELSVirus viral panel:
  random    drop<d>_s<k>: each accession dropped with probability d (0.10 to 0.50 in steps of 0.05), three
            seeds each (1, 2, 3): an incomplete database, not chosen by its relation to the sample
  targeted  by identity to the haplotyped genome (--target, MK460231.1): the panel as it would be for a
            strain that is new to the database, its own genome and then its nearer relatives missing
              no_target      the target genome alone removed
              no_ge<t>       every accession at least t identical to the target removed (--thresholds)
            and no_suisvulgaris (oral_degraded_panels.py): the target's whole species removed
Identity to the target: each panel accession aligned to the target with minimap2 -x asm20 -c, the
identity of its aligned blocks (matching bases / alignment columns), and their span as a share of the
target (coverage). Accessions with no alignment are counted as unrelated.
Only the ids kept are written (<out>/<panel>.ids): slurm/haplotypes/oral_degraded.sh builds each
panel's FASTA in node-local scratch. Also written: <out>/gradient.tsv (one row per panel: kind, drop
fraction, seed, accessions kept, accessions of the target's species kept, target kept, identity and
coverage of the nearest kept relative of the target) and <out>/gradient_panels.txt (the panel names,
the list for oral_degraded.sh), and <out>/target_identity.tsv.
  oral_panel_gradient.py --panel <TELSVirus panel> [--target resources/MK460231.1.fna]
      [--out results/haplotypes_oral/degraded/panels]
"""
import argparse
import csv
import os
import random
import subprocess


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--target", default="resources/MK460231.1.fna")
    ap.add_argument("--species-map", default="results/experiments/oral/species_map/species_map.tsv")
    ap.add_argument("--species", default="Mamastrovirus suisvulgaris")
    ap.add_argument("--drops", default="0.10,0.15,0.20,0.25,0.30,0.35,0.40,0.45,0.50")
    ap.add_argument("--seeds", default="1,2,3")
    ap.add_argument("--thresholds", default="0.90,0.87")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", default="results/haplotypes_oral/degraded/panels")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ids = [l[1:].split()[0] for l in open(a.panel) if l.startswith(">")]
    species = {r["accession"]: r["species_name"] for r in csv.DictReader(open(a.species_map), delimiter="\t")}
    target = next(l[1:].split()[0] for l in open(a.target) if l.startswith(">"))
    tlen = sum(len(l.strip()) for l in open(a.target) if not l.startswith(">"))
    paf = subprocess.run(["minimap2", "-c", "-x", "asm20", "-t", str(a.threads), a.target, a.panel],
                         capture_output=True, text=True, check=True).stdout
    m, b, c = {}, {}, {}
    for line in paf.splitlines():
        f = line.split("\t")
        q = f[0]
        m[q] = m.get(q, 0) + int(f[9])
        b[q] = b.get(q, 0) + int(f[10])
        c[q] = c.get(q, 0) + int(f[8]) - int(f[7])
    ident = {q: (m[q] / b[q], min(1.0, c[q] / tlen)) for q in m}
    with open(os.path.join(a.out, "target_identity.tsv"), "w") as f:
        f.write("accession\tspecies\tidentity\tcoverage\n")
        for q, (i, cv) in sorted(ident.items(), key=lambda x: -x[1][0]):
            f.write(f"{q}\t{species.get(q, '')}\t{i:.4f}\t{cv:.3f}\n")

    panels = []   # (name, kind, drop, seed, kept ids)
    for d in (float(x) for x in a.drops.split(",")):
        for k in (int(x) for x in a.seeds.split(",")):
            rng = random.Random(k)
            panels.append((f"drop{round(100 * d)}_s{k}", "random", d, k, [i for i in ids if rng.random() >= d]))
    panels.append(("no_target", "targeted", "", "", [i for i in ids if i != target]))
    for t in (float(x) for x in a.thresholds.split(",")):
        panels.append((f"no_ge{round(100 * t)}", "targeted", "", "",
                       [i for i in ids if ident.get(i, (0, 0))[0] < t]))
    n_sp = sum(species.get(i) == a.species for i in ids)
    with open(os.path.join(a.out, "gradient.tsv"), "w") as f, \
            open(os.path.join(a.out, "gradient_panels.txt"), "w") as names:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["panel", "kind", "drop", "seed", "kept", "removed", "species_kept", "species_total",
                    "target_kept", "nearest_kept", "nearest_identity", "nearest_coverage"])
        for name, kind, d, k, keep in panels:
            ks = set(keep)
            with open(os.path.join(a.out, f"{name}.ids"), "w") as g:
                g.write("\n".join(keep) + "\n")
            rel = sorted(((ident[q][0], ident[q][1], q) for q in ks if q in ident and q != target), reverse=True)
            near = rel[0] if rel else (0, 0, "none")
            row = [name, kind, d, k, len(ks), len(ids) - len(ks), sum(species.get(i) == a.species for i in ks), n_sp,
                   int(target in ks), near[2], round(near[0], 4), round(near[1], 3)]
            w.writerow(row)
            names.write(name + "\n")
            print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
