#!/usr/bin/env python3
"""
Stage 2 (the boundary fix) of dedup_benchmark_pipeline.md.

RAmpSim emits no unique per-fragment id and its pipe-delimited coordinate headers
can COLLIDE (two independent draws from the same site -> byte-identical header,
common on short viral genomes). Using that header as a primary key silently
desyncs the ground truth. So we stamp a stable, unique founder id `F{i}` onto
every fragment IN FILE ORDER, parse the provenance fields out exactly once here,
and never parse a RAmpSim header again downstream.

After this stage `F{i}` is the single source of truth for molecular identity.
Because the next stage (the Galton-Watson PCR simulator, used unchanged) names its
output reads `>{first_token}_read{k}`, feeding it founders.fa with bare `>F{i}`
headers makes every amplified read `>F{i}_read{k}` -- i.e. the founder id is the
header prefix and survives into pbsim's MAF as the template name. That is how the
CORE INVARIANT is enforced without modifying the PCR simulator.

In:  fragments.fa            (RAmpSim --out-path output)
Out: founders.fa             (headers rewritten to >F{i}, sequence untouched)
     founders.tsv            (founder_id -> provenance + truth-space coords)
"""

import argparse
import sys


def parse_header(h: str) -> dict:
    """Parse a RAmpSim FASTA header (without leading '>').

    Enriched:   {probe}|{seq_id}|{probe_start}|{frag_start}-{frag_end}
    Background: Background|{seq_id}|{frag_start}-{frag_end}

    The coordinate field is split with rsplit('-', 1) so a '-' inside an
    accession/probe name cannot be mistaken for the start-end separator.
    """
    parts = h.split("|")
    if parts and parts[0] == "Background":
        if len(parts) != 3:
            raise ValueError(f"malformed Background header: {h!r}")
        seq_id = parts[1]
        fstart, fend = parts[2].rsplit("-", 1)
        return dict(ftype="BG", probe=".", seq_id=seq_id,
                    probe_start=".", frag_start=fstart, frag_end=fend)
    if len(parts) != 4:
        raise ValueError(f"malformed enriched header: {h!r}")
    probe, seq_id, probe_start = parts[0], parts[1], parts[2]
    fstart, fend = parts[3].rsplit("-", 1)
    return dict(ftype="TELSEQ", probe=probe, seq_id=seq_id,
                probe_start=probe_start, frag_start=fstart, frag_end=fend)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fragments", required=True, help="RAmpSim fragments FASTA.")
    ap.add_argument("--out-fasta", required=True, help="Output founders FASTA (>F{i}).")
    ap.add_argument("--out-tsv", required=True, help="Output founders.tsv.")
    ap.add_argument("--start-index", type=int, default=0,
                    help="First founder index (default 0). Be consistent across runs.")
    args = ap.parse_args()

    i = args.start_index
    n_records = 0
    with open(args.fragments) as fin, \
         open(args.out_fasta, "w") as ffa, \
         open(args.out_tsv, "w") as ftsv:
        ftsv.write("founder_id\tftype\tprobe\tseq_id\tprobe_start\t"
                   "frag_start\tfrag_end\n")
        for line in fin:
            if line.startswith(">"):
                fid = f"F{i}"
                cur = parse_header(line[1:].strip())
                ffa.write(f">{fid}\n")
                ftsv.write("\t".join([fid, cur["ftype"], cur["probe"],
                                      cur["seq_id"], cur["probe_start"],
                                      cur["frag_start"], cur["frag_end"]]) + "\n")
                i += 1
                n_records += 1
            else:
                ffa.write(line)

    print(f"assign_founders: stamped {n_records} founders "
          f"(F{args.start_index}..F{i - 1})", file=sys.stderr)


if __name__ == "__main__":
    main()
