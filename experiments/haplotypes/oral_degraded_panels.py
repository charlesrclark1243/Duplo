#!/usr/bin/env python3
"""Degraded viral panels for the oral Picard / SAMtools reruns (user, 2026-11-03: Picard and SAMtools on
degraded reference panels, then RVHaplo on their output; slurm/haplotypes/oral_degraded.sh). From the
TELSVirus viral panel (58,221 accessions) two panels are written:
  rand50      each accession kept with probability --keep (default 0.5), seeded: an incomplete database
              that is not chosen by its relation to the sample
  no_<slug>   every accession of one NCBI species removed (results/experiments/oral/species_map), here
              the species of the samples' haplotyped virus: a virus new to the database
The ids kept go to <out>/<panel>.ids and the sequences to <out>/<panel>.fasta (seqkit grep), and a
summary of what each removes to <out>/panels.tsv.
  oral_degraded_panels.py --panel <TELSVirus panel> [--species "Mamastrovirus suisvulgaris"]
      [--keep 0.5 --seed 2026] [--out results/haplotypes_oral/degraded/panels]
"""
import argparse
import csv
import os
import random
import subprocess


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--species-map", default="results/experiments/oral/species_map/species_map.tsv")
    ap.add_argument("--species", default="Mamastrovirus suisvulgaris")
    ap.add_argument("--keep", type=float, default=0.5)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--watch", default="MK460231.1", help="accessions to report as kept or removed")
    ap.add_argument("--out", default="results/haplotypes_oral/degraded/panels")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ids = [l[1:].split()[0] for l in open(a.panel) if l.startswith(">")]
    species = {r["accession"]: r["species_name"] for r in csv.DictReader(open(a.species_map), delimiter="\t")}
    rng = random.Random(a.seed)
    slug = "no_" + a.species.split()[-1].lower()
    panels = {"rand50" if a.keep == 0.5 else f"rand{round(100 * a.keep)}": [i for i in ids if rng.random() < a.keep],
              slug: [i for i in ids if species.get(i) != a.species]}
    with open(os.path.join(a.out, "panels.tsv"), "w") as f:
        f.write("panel\tkept\tremoved\tspecies_kept\tspecies_total\twatched_kept\n")
        n_sp = sum(species.get(i) == a.species for i in ids)
        for name, keep in panels.items():
            ks = set(keep)
            with open(os.path.join(a.out, f"{name}.ids"), "w") as g:
                g.write("\n".join(keep) + "\n")
            fa = os.path.join(a.out, f"{name}.fasta")
            if not os.path.exists(fa):
                subprocess.run(["seqkit", "grep", "-f", os.path.join(a.out, f"{name}.ids"), a.panel, "-o", fa + ".tmp"],
                               check=True)
                os.rename(fa + ".tmp", fa)
            row = [name, len(ks), len(ids) - len(ks), sum(species.get(i) == a.species for i in ks), n_sp,
                   ",".join(w for w in a.watch.split(",") if w in ks) or "none"]
            f.write("\t".join(map(str, row)) + "\n")
            print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
