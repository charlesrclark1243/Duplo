#!/usr/bin/env python3
"""Oral fluid samples for the Duplo-against-TELSVirus haplotype comparison (user, 2026-10-31: is the PAstV4
effect, fewer fragment haplotypes after Duplo, common?).

Sample-virus pairs: every oral sample and virus (NCBI species) with at least --min-reads reads before
deduplication on its best-covered accession and that accession at least --min-cov % covered
(results/experiments/oral/species/detection_support/oral_cov80_accession.tsv, pre_dedup rows). The first
pair is the sample of the rebuilt PAstV4 figure, SRR28475878 on MK460231.1 (June_03_2023_SHIC_Plate3_2_barcode03
= SRA jun032023_shic_bc03). Then, with random.Random(--seed), three pairs each of PAstV4, porcine bocavirus
and torovirus (each sample used once, candidates in accession order), then one more each of bocavirus and
torovirus from the same generator, so each virus has four samples. With --all (user, 2026-10-31: "the
rest of the oral samples on these 3 viruses"), every other pair of the three viruses follows, by virus and
sample, so the first 24 tasks keep their numbers.

Writes --out (one line per run, the task list of slurm/haplotypes/oral_haplotypes.sh): task, arm (duplo,
telsvirus), sample, virus, accession, reads before deduplication, reads file, and the run's directory under
results/haplotypes_oral: <arm>_<sample> for the first 12 samples, <arm>_<sample>_<accession> after them,
since many samples carry two or three of the viruses.
With --extra-arms (user, 2026-10-31: the same runs on Picard MarkDuplicates', SAMtools markdup's and
pbmarkdup's oral outputs, results/experiments/oral/oral_samples/<arm>/<sample>_dedup.fastq.gz), one run per
pair and extra arm follows the Duplo and TELSVirus runs, so their task numbers do not change.
  oral_haplotype_pairs.py [--all] [--extra-arms picard,samtools,pbmarkdup] [--out results/haplotypes_oral/tasks.tsv]
"""
import argparse
import csv
import os
import random
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
VIRUSES = ["Mamastrovirus suisvulgaris", "Porcine bocavirus", "Torovirus suis"]
FIRST = ("SRR28475878", "Mamastrovirus suisvulgaris", "MK460231.1")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default=str(REPO / "results/experiments/oral/species/detection_support/oral_cov80_accession.tsv"))
    ap.add_argument("--min-reads", type=int, default=3000)
    ap.add_argument("--min-cov", type=float, default=80.0)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--telsvirus-dir", default=str(Path(os.environ.get("TELSVIRUS_REPO", REPO.parent / "TELSVirus")) / "results/oral_samples"))
    ap.add_argument("--all", action="store_true", help="then every other pair of the three viruses")
    ap.add_argument("--extra-arms", default="", help="comma-separated arms after duplo and telsvirus")
    ap.add_argument("--out", default=str(REPO / "results/haplotypes_oral/tasks.tsv"))
    a = ap.parse_args()
    best, reads0 = {}, {}
    for r in csv.DictReader(open(a.table), delimiter="\t"):
        if r["Tool"] != "pre_dedup":
            continue
        if (r["Titration"], r["Virus"], r["Accession"]) == FIRST:
            reads0[FIRST[0]] = r["Reads"]
        if int(r["Reads"]) < a.min_reads or float(r["HorizontalCov"]) < a.min_cov:
            continue
        k = (r["Titration"], r["Virus"])
        if k not in best or int(r["Reads"]) > int(best[k]["Reads"]):
            best[k] = r
    rng, used = random.Random(a.seed), {FIRST[0]}   # the first sample is not drawn again
    pairs = [dict(Titration=FIRST[0], Virus=FIRST[1], Accession=FIRST[2], Reads=reads0.get(FIRST[0], ""))]

    def draw(virus, n):
        cand = sorted([r for (s, v), r in best.items() if v == virus and s not in used], key=lambda r: r["Titration"])
        got = rng.sample(cand, n) if n > 1 else [rng.choice(cand)]
        used.update(r["Titration"] for r in got)
        return got
    for v in VIRUSES:
        pairs += draw(v, 3)
    for v in VIRUSES[1:]:
        pairs += draw(v, 1)
    first = len(pairs)
    if a.all:
        have = {(r["Titration"], r["Virus"]) for r in pairs}
        pairs += sorted((r for k, r in best.items() if k[1] in VIRUSES and k not in have),
                        key=lambda r: (VIRUSES.index(r["Virus"]), r["Titration"]))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w") as f:
        f.write("task\tarm\tsample\tvirus\taccession\treads_before\treads\tdir\n")
        i = 0
        for n, r in enumerate(pairs):
            for arm, path in (("duplo", f"results/oral_samples/{r['Titration']}_dedup.fastq.gz"),
                              ("telsvirus", f"{a.telsvirus_dir}/{r['Titration']}_dedup.fastq.gz")):
                i += 1
                d = f"{arm}_{r['Titration']}" + ("" if n < first else f"_{r['Accession']}")
                f.write(f"{i}\t{arm}\t{r['Titration']}\t{r['Virus']}\t{r['Accession']}\t{r['Reads']}\t{path}\t{d}\n")
        for arm in [x for x in a.extra_arms.split(",") if x]:
            for n, r in enumerate(pairs):
                i += 1
                path = f"results/experiments/oral/oral_samples/{arm}/{r['Titration']}_dedup.fastq.gz"
                d = f"{arm}_{r['Titration']}" + ("" if n < first else f"_{r['Accession']}")
                f.write(f"{i}\t{arm}\t{r['Titration']}\t{r['Virus']}\t{r['Accession']}\t{r['Reads']}\t{path}\t{d}\n")
    print(f"wrote {a.out}: {len(pairs)} samples, {i} runs")


if __name__ == "__main__":
    main()
