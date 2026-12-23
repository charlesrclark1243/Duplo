#!/usr/bin/env python3
"""Build a `--strain-db` table for a reference panel from its own FASTA deflines.

`find_viral_targets.py` groups panel accessions by the virus name in column 2 of the strain
database, and falls back to the accession itself when an accession is absent from it. On a panel
the shipped strain_db.tsv does not key on -- the PRRSV-only titration reference, whose 415
MVDL-PRRSv-* sequences appear in no strain db -- that fallback makes every reference its own
group, so the >80% survivors are reported one per reference instead of one per virus. The usual
workaround, `--default-strain`, pools the ENTIRE panel into one group, which is right for a
single-virus panel and wrong for any other.

This script removes the choice: it writes a real strain db, so `--default-strain` is never
needed and a mixed panel still groups correctly.

Why not gen_strain_source_db.py: that script fetches SOURCE from Entrez and then zips accessions
against sources POSITIONALLY. A panel sequence that is not a GenBank accession returns no SOURCE
line, so every row after the first miss is silently shifted onto the wrong virus. The deflines
already carry the string Entrez would return, so no network call is needed and every sequence
can be accounted for.

Normalisation is the point, not a nicety. A panel routinely spells one virus several ways --
"Porcine reproductive and respiratory syndrome virus", the word-swapped "Porcine respiratory and
reproductive syndrome virus", a bare "PRRSV isolate ...", a "Mutant ..." clone. Emitted verbatim
those are four grouping keys and the fragmentation is back. Each rule below collapses one virus
to one canonical name.

Usage:
    panel_strain_db.py --panel resources/all_prrsv.genomes.fna --outfile all_prrsv.genomes.strain_db.tsv
"""
import argparse
import re
import sys

# (pattern, canonical name). First match wins, so order matters where patterns overlap: PRCV
# before the generic coronavirus-shaped names, and PEDV before anything matching "porcine".
# Extend this list when a panel introduces a virus it does not cover -- an unmatched sequence is
# a hard error, so a gap is reported rather than silently mislabelled.
RULES = [
    (r"reproductive and respiratory syndrome|respiratory and reproductive syndrome"
     r"|\bPRRSV\b|\bPRRS virus\b", "Porcine reproductive and respiratory syndrome virus"),
    (r"epidemic diarrhea|\bPEDV\b",                "Porcine epidemic diarrhea virus"),
    (r"porcine respiratory coronavirus|\bPRCV\b",  "Porcine respiratory coronavirus"),
    (r"influenza a virus",                         "Influenza A virus"),
    (r"influenza d virus",                         "Influenza D virus"),
]

# Sequences whose NAME carries the virus because their defline has no description at all. The
# local MVDL-PRRSv-N assemblies are the case this exists for.
NAME_RULES = [
    (r"^MVDL-PRRSv-", "Porcine reproductive and respiratory syndrome virus"),
]

RULES = [(re.compile(p, re.I), n) for p, n in RULES]
NAME_RULES = [(re.compile(p, re.I), n) for p, n in NAME_RULES]


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True, help="reference panel FASTA")
    ap.add_argument("--outfile", required=True, help="accession<TAB>virus-name table")
    ap.add_argument("--default-strain",
                    help="name for sequences no rule matches. Without it an unmatched sequence "
                         "is a hard error, which is the safer default: a panel entry silently "
                         "grouped under the wrong virus is invisible in the output table.")
    return ap.parse_args()


def classify(accession, description):
    for pat, name in NAME_RULES:
        if pat.search(accession):
            return name
    for pat, name in RULES:
        if pat.search(description):
            return name
    return None


def main():
    args = parse_args()

    rows, seen, unmatched = [], {}, []
    with open(args.panel) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            fields = line[1:].rstrip("\n").split(maxsplit=1)
            accession = fields[0]
            description = fields[1] if len(fields) > 1 else ""

            # viral_targets.sh rejects a panel with duplicate names anyway (samtools cannot build
            # a SAM header from one); catching it here names the offender before an alignment
            # has been paid for.
            if accession in seen:
                sys.exit(f"error: duplicate sequence name in {args.panel}: {accession}")
            seen[accession] = True

            name = classify(accession, description) or args.default_strain
            if name is None:
                unmatched.append(f"{accession}\t{description[:70]}")
                continue
            rows.append((accession, name))

    if unmatched:
        sys.exit("error: no rule matched {} panel sequence(s); add a rule to RULES or pass "
                 "--default-strain:\n  {}".format(
                     len(unmatched), "\n  ".join(unmatched[:10])))

    with open(args.outfile, "w") as out:
        for accession, name in rows:
            out.write(f"{accession}\t{name}\n")

    by_virus = {}
    for _, name in rows:
        by_virus[name] = by_virus.get(name, 0) + 1
    print(f"wrote {len(rows)} rows -> {args.outfile}", file=sys.stderr)
    for name, n in sorted(by_virus.items(), key=lambda kv: -kv[1]):
        print(f"  {n:>6}  {name}", file=sys.stderr)


if __name__ == "__main__":
    main()
