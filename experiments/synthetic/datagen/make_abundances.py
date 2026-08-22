#!/usr/bin/env python3
"""
Generate RAmpSim abundance + seqid files for a *single* synthetic sample.

Two realism goals (advisor feedback, 2026-06):

  1. Abundance is set at the VIRUS level, not the accession level. The reference
     DB is wildly uneven (Influenza A alone spans ~47k of 58k accessions), so
     uniform per-accession abundance would make Influenza ~80% of all signal as a
     pure database artifact. We group accessions into their virus via strain_db
     and assign one abundance per virus.

  2. Presence is sparse and abundance is log-skewed. Most viruses are ABSENT in a
     given sample (abundance 0). The present ones follow a "bimodal" presence model
     -- a small CORE set almost always present, plus a long TAIL each present with
     low probability -- and their abundances are drawn log-normally (one dominant,
     a few moderate, the rest rare).

  3. The Sus scrofa host is the off-target BACKGROUND. The pipeline aligns the
     capture probes to the VIRAL reference only, so host never enters RAmpSim's
     on-target (telseq) pool -- it appears solely in the background pool, which
     RAmpSim samples weighted by abundance * sequence_length. The ~2.5 Gb host
     genome dominates that pool by length alone, so the 1 - split fraction of
     reads resolves to ~all host. RAmpSim's --split is therefore the direct
     on-target:off-target (virus:host) knob; --host-weight need only keep host
     comfortably dominant in the background (the genome length already does most
     of the work) and does NOT affect the on-target fraction.

RAmpSim needs no code changes: --seqids maps each accession -> a taxon, and
--abundances is keyed by that taxon (abundance 0 / missing == absent).

Output files:
  abundances.txt : <taxon> <TAB> <weight>     (one line per virus + one for host)
  seqids.txt     : <seq_id> <TAB> <taxon>     (one line per sequence in the refs)
"""

import argparse
import gzip
import random
import sys


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--strain-db", required=True,
                   help="TSV: <accession> <TAB> <virus_name> (e.g. resources/test/strain_db.tsv).")
    p.add_argument("--viral-fasta", required=True,
                   help="Viral reference FASTA (accessions); used to confirm coverage.")
    p.add_argument("--host-fasta", required=True,
                   help="Decompressed host FASTA; every contig maps to --host-name.")
    p.add_argument("--out-abundances", required=True)
    p.add_argument("--out-seqids", required=True)
    p.add_argument("--out-present-accessions",
                   help="Optional: write the viral accessions belonging to PRESENT viruses "
                        "(one per line). Used to filter the probe SAM so RAmpSim never sees a "
                        "probe whose hits are all zero-weight (absent) -- which makes it panic.")
    p.add_argument("--host-name", default="Sus scrofa",
                   help="Taxon name for all host contigs (default: 'Sus scrofa').")
    p.add_argument("--seed", type=int, default=42,
                   help="Master seed -- defines this sample's present-virus set + abundances.")
    p.add_argument("--core-size", type=int, default=5,
                   help="Number of 'core' viruses that are always present (default: 5).")
    p.add_argument("--tail-prob", type=float, default=0.1,
                   help="Per-virus presence probability for the non-core tail (default: 0.1).")
    p.add_argument("--lognorm-sigma", type=float, default=1.5,
                   help="Sigma of LogNormal(0, sigma) for present-virus abundances (default: 1.5).")
    p.add_argument("--host-weight", type=float, default=100.0,
                   help="Abundance assigned to the host taxon (default: 100). Present-virus "
                        "weights sum to 1.0, so this is also the host:virus abundance ratio. "
                        "Host already dominates the background pool by genome length; this only "
                        "needs to keep it comfortably dominant. It does NOT set the virus:host "
                        "read ratio -- that is RAmpSim's --split, since host is excluded from "
                        "the on-target pool by aligning probes to viral refs only.")
    return p.parse_args()


def fasta_ids(path: str):
    """Yield the first whitespace-delimited token of each FASTA header.

    Transparently handles gzip-compressed (.gz) FASTA.
    """
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                yield line[1:].strip().split()[0]


def main() -> None:
    args = parse_args()
    rng = random.Random(args.seed)

    # ---- accession -> virus map ----
    acc2virus: dict[str, str] = {}
    with open(args.strain_db) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            acc, _, virus = line.partition("\t")
            # Strip whitespace: strain_db has trailing spaces on some names
            # (e.g. "Transmissible gastroenteritis virus ") that would otherwise
            # split one virus into two taxa and break virus-level grouping.
            acc, virus = acc.strip(), virus.strip()
            if virus:
                acc2virus[acc] = virus

    # ---- viral accessions actually in the reference (preserve file order) ----
    viral_accs: list[str] = list(fasta_ids(args.viral_fasta))
    n_unmapped = 0
    for acc in viral_accs:
        if acc not in acc2virus:
            # Fall back to the accession as its own taxon so it is never silently dropped.
            acc2virus[acc] = acc
            n_unmapped += 1
    if n_unmapped:
        print(f"WARNING: {n_unmapped} viral accessions absent from strain-db; "
              f"each used as its own taxon.", file=sys.stderr)

    # Distinct viruses among the accessions present in the reference.
    viruses = sorted({acc2virus[acc] for acc in viral_accs})

    # ---- presence (bimodal: core always present + low-prob tail) ----
    core_size = min(args.core_size, len(viruses))
    core = set(rng.sample(viruses, core_size))
    present: set[str] = set(core)
    for v in viruses:
        if v not in core and rng.random() < args.tail_prob:
            present.add(v)

    # ---- log-normal abundances for present viruses, normalized to sum 1.0 ----
    weights: dict[str, float] = {}
    for v in viruses:
        weights[v] = rng.lognormvariate(0.0, args.lognorm_sigma) if v in present else 0.0
    total_present = sum(weights.values())
    if total_present > 0:
        for v in present:
            weights[v] /= total_present  # present-virus weights now sum to 1.0

    # Host abundance is a flat value (present-virus weights sum to 1.0). Zero it only
    # in the degenerate case where no virus is present at all.
    host_weight = args.host_weight if total_present > 0 else 0.0

    # ---- write seqids.txt (every reference sequence -> its taxon) ----
    host_ids: list[str] = list(fasta_ids(args.host_fasta))
    with open(args.out_seqids, "w") as s:
        for acc in viral_accs:
            s.write(f"{acc}\t{acc2virus[acc]}\n")
        for hid in host_ids:
            s.write(f"{hid}\t{args.host_name}\n")

    # ---- write abundances.txt (per taxon; 0 == absent) ----
    with open(args.out_abundances, "w") as a:
        for v in viruses:
            a.write(f"{v}\t{weights[v]:.8g}\n")
        a.write(f"{args.host_name}\t{host_weight:.8g}\n")

    # ---- optional: viral accessions of present viruses (to filter the probe SAM) ----
    if args.out_present_accessions:
        with open(args.out_present_accessions, "w") as pa:
            for acc in viral_accs:
                if acc2virus[acc] in present:
                    pa.write(f"{acc}\n")

    # ---- summary for the run log ----
    present_sorted = sorted(present, key=lambda v: weights[v], reverse=True)
    print(f"seed={args.seed}: {len(present)}/{len(viruses)} viruses present "
          f"({core_size} core + {len(present) - core_size} tail), "
          f"{len(host_ids)} host contigs -> '{args.host_name}' (weight {host_weight:.4g}).")
    print("Present viruses (by relative abundance):")
    for v in present_sorted:
        print(f"  {weights[v]:8.4f}  {v}")


if __name__ == "__main__":
    main()
