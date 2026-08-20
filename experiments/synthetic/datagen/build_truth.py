#!/usr/bin/env python3
"""
Stage 5 of dedup_benchmark_pipeline.md: build the labeled ground-truth table.

Trace mechanism (verified against the installed pbsim3, --strategy templ):
  pbsim writes a MAF where each alignment block ('a') has two 's' lines --
      s <template_name> ... <ref_text>     (1st: the template / reference)
      s <read_name>     ... <read_text>    (2nd: the simulated read, e.g. S_1)
  We take cols[1] of each. The template name is the PCR-sim read header's first
  whitespace token, i.e. `F{i}_read{k}` (the founder id is the prefix). Stripping
  `_read{k}` recovers the founder `F{i}`. This is robust to however pbsim names the
  reads themselves, which is the contract dedup_benchmark_pipeline.md depends on.

Deviation from the spec (stated explicitly): the markdown's copy id is `F{i}.C{k}`
emitted by a bespoke PCR sim. We reuse the existing Galton-Watson pcr_simulator.py
UNCHANGED, whose native copy id is `F{i}_read{k}`. Provenance is identical; only the
copy-id spelling differs. `pcr.tsv` is derived here rather than emitted by the sim.

In:  one or more pbsim MAF files (plain or .gz), founders.tsv
Out: truth.tsv   read_id -> founder_id (= dup_family) + provenance + truth coords
     pcr.tsv     founder_id -> copy_id -> reads_for_founder   (reconciliation)
"""

import argparse
import csv
import glob
import gzip
import re
import sys
from collections import defaultdict

FOUNDER_RE = re.compile(r"^(F\d+)_read\d+")


def open_maybe_gz(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def template_to_founder(template: str) -> str:
    """`F123_read5` -> `F123`. Raises if the token is not a founder copy id."""
    m = FOUNDER_RE.match(template)
    if not m:
        raise ValueError(f"template name {template!r} is not an F{{i}}_read{{k}} id; "
                         "did founders.fa headers get mangled before/through pbsim?")
    return m.group(1)


def parse_maf(paths: list[str]) -> dict[str, str]:
    """read_id -> template_id, across all given MAF files."""
    read2tpl: dict[str, str] = {}
    for path in paths:
        with open_maybe_gz(path) as f:
            tpl = None  # first 's' in a block is the template/reference
            for line in f:
                if line.startswith("a"):
                    tpl = None
                elif line.startswith("s "):
                    name = line.split()[1]
                    if tpl is None:
                        tpl = name
                    else:
                        if name in read2tpl:
                            raise ValueError(f"duplicate read id {name!r} across MAFs; "
                                             "build truth per-accuracy-dir, not pooled.")
                        read2tpl[name] = tpl
                        tpl = None
    return read2tpl


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--maf", nargs="+", required=True,
                    help="pbsim MAF file(s) or globs (plain or .gz).")
    ap.add_argument("--founders", required=True, help="founders.tsv from assign_founders.py.")
    ap.add_argument("--out-truth", required=True)
    ap.add_argument("--out-pcr", required=True)
    args = ap.parse_args()

    # Expand globs / literal paths. Patterns that match nothing are skipped (a
    # shell passes unmatched globs through verbatim), so callers can list several
    # candidate patterns (e.g. dedup*.maf and dedup*.maf.gz) and only the ones
    # that exist are used. Error only if the whole set is empty.
    maf_paths: list[str] = []
    for pat in args.maf:
        maf_paths.extend(glob.glob(pat))
    maf_paths = sorted(set(maf_paths))
    if not maf_paths:
        sys.exit(f"build_truth: no MAF files matched any of: {args.maf}")

    # 1) read_id -> template_id
    read2tpl = parse_maf(maf_paths)

    # 2) founder provenance
    founder: dict[str, dict] = {}
    with open(args.founders) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            founder[r["founder_id"]] = r

    # 3) join + invariant checks
    reads_per_founder: dict[str, int] = defaultdict(int)
    copy_of_founder: dict[str, set] = defaultdict(set)
    n_orphan = 0
    rows = []
    for read_id, tpl in read2tpl.items():
        fid = template_to_founder(tpl)
        p = founder.get(fid)
        if p is None:
            n_orphan += 1
            continue
        reads_per_founder[fid] += 1
        copy_of_founder[fid].add(tpl)
        rows.append((read_id, fid, tpl, p))

    if n_orphan:
        sys.exit(f"build_truth: {n_orphan} reads map to a founder absent from "
                 "founders.tsv -- ground truth would be incomplete. Aborting.")

    with open(args.out_truth, "w") as out:
        out.write("read_id\tfounder_id\tcopy_id\tdup_family\tftype\tseq_id\t"
                  "probe\tprobe_start\tfrag_start\tfrag_end\n")
        for read_id, fid, tpl, p in rows:
            out.write("\t".join([read_id, fid, tpl, fid, p["ftype"], p["seq_id"],
                                 p["probe"], p["probe_start"],
                                 p["frag_start"], p["frag_end"]]) + "\n")

    # pcr.tsv (derived): founder -> each realized copy -> reads drawn for that founder
    with open(args.out_pcr, "w") as out:
        out.write("founder_id\tcopy_id\treads_for_founder\n")
        for fid in sorted(reads_per_founder, key=lambda x: int(x[1:])):
            for cid in sorted(copy_of_founder[fid]):
                out.write(f"{fid}\t{cid}\t{reads_per_founder[fid]}\n")

    print(f"build_truth: {len(rows)} reads -> {len(reads_per_founder)} founders "
          f"({sum(1 for f in reads_per_founder.values() if f > 1)} founders with "
          f">1 read = duplicate families).", file=sys.stderr)


if __name__ == "__main__":
    main()
