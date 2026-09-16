#!/usr/bin/env python3
"""Tabulate RVHaplo output: haplotype counts per accession, and the haplotype sequences.

Two tables, because the two questions have different shapes:

  <prefix>_haplotypes.tsv   one row per reconstructed haplotype, sequence included
  <prefix>_summary.tsv      one row per (label, accession): how many haplotypes, and the
                            abundance of the dominant one

The point of running this on deduplicated reads is comparison across arms. Duplo replaces each
cluster with a POA consensus that emits the MAJORITY base at every position -- so a haplotype
carried by a minority of reads in an over-merged cluster is silently overwritten. If a pre-dedup
run reports N haplotypes on an accession and a post-dedup run reports fewer, that is the loss,
made visible. Run this per (tool, sample) and join on Accession.

Ported from TELSVirus's add-rvhaplo branch (workflow/scripts/parse_rvhaplo.py), which parsed a
single directory into one table keyed by strain. This keeps its RVHaplo-header parsing -- the
underscore-delimited fields are RVHaplo's own format -- and adds the per-accession summary and
the label dimension needed to compare arms.
"""
import argparse
import os
import re
import sys


HAP_COLS = ["Label", "Accession", "Virus", "Haplotype", "Length", "Abundance",
            "Reads", "Depth", "Seq"]
SUM_COLS = ["Label", "Accession", "Virus", "NumHaplotypes", "TotalReads",
            "DominantAbundance", "DominantLength", "Status"]


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--indir", required=True, help="the runs/ directory run_rvhaplo.sh wrote")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--logs-dir",
                    help="where run_rvhaplo.sh put the RVHaplo logs (default: ../logs relative "
                         "to --indir). They cannot live inside the run directories: rvhaplo.sh "
                         "starts with `rm -rf` on its own -o path.")
    ap.add_argument("--label", help="only tabulate runs with this label prefix")
    ap.add_argument("--strain-db", help="accession<TAB>virus table, to name the Virus column")
    ap.add_argument("--max-seq-len", type=int, default=0,
                    help="truncate Seq to this many bases in the output (0 = full sequence)")
    return ap.parse_args()


def read_strain_db(path):
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").replace("\r", "").split("\t")
            if len(f) >= 2:
                out[f[0]] = f[1].strip()
    return out


def read_fasta(path):
    """(header, sequence) pairs. RVHaplo writes plain FASTA."""
    if not os.path.exists(path):
        return []
    out, name, seq = [], None, []
    with open(path) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith(">"):
                if name is not None:
                    out.append((name, "".join(seq)))
                name, seq = ln[1:], []
            else:
                seq.append(ln.strip())
    if name is not None:
        out.append((name, "".join(seq)))
    return out


def parse_header(header):
    """RVHaplo writes underscore-delimited key/value pairs, e.g.

        haplotype_1_length_15043_abundance_0.62_number_of_reads_1284_depth_83.1

    Upstream indexes fixed positions (data[1], data[3], ...), which breaks the moment a field is
    added or a name contains an underscore. Pull the values by key instead, and fall back to the
    positional read if the keys are absent.
    """
    out = {}
    for key, dest in (("haplotype", "Haplotype"), ("length", "Length"),
                      ("abundance", "Abundance"), ("depth", "Depth")):
        m = re.search(rf"(?:^|_){key}_([^_]+)", header)
        if m:
            out[dest] = m.group(1)
    m = re.search(r"number_of_reads_([^_]+)", header)
    if m:
        out["Reads"] = m.group(1)

    if "Haplotype" not in out:                      # positional fallback
        f = header.split("_")
        for i, dest in ((1, "Haplotype"), (3, "Length"), (5, "Abundance"),
                        (9, "Reads"), (11, "Depth")):
            if len(f) > i:
                out.setdefault(dest, f[i])
    return out


def classify_failure(rundir, logs_dir, label, acc):
    """Why is there no haplotypes FASTA?

    RVHaplo exits 0 no matter what, and its downstream stages run unconditionally -- so a run
    that died in the first binomial test still emits a long tail of FileNotFoundError tracebacks
    and a cheerful "complete reconstructing haplotypes". The log alone therefore cannot separate
    a crash from a legitimate empty result: BOTH contain tracebacks. The file evidence can.

      rvhaplo_snv.txt with content   -> SNV calling worked; the failure is later (clustering)
      rvhaplo_snv.txt at 0 bytes     -> it died before even writing its own "no SNV sites"
                                        message, i.e. a crash inside two_binomial.py
      rvhaplo_snv.txt with that message but no positions -> genuinely no variation

    Past that, two further pieces of file evidence separate the two ways a run with real SNV
    sites still ends with no haplotypes, which have completely different causes and completely
    different fixes:

      rvhaplo_reads_graph.txt present and empty -> the read graph had no edges. rvhaplo.sh's
          "No enough reads with overlaps" check exits before MCL and leaves the file behind.
          Cause is upstream of RVHaplo: either MAPQ 0 from duplicate references in the panel
          (edge weight carries (1-10**(-MAPQ/10)) per read, so MAPQ 0 zeroes every edge), or
          reads spanning fewer than ovlap_read SNV sites.

      rvhaplo_reads_graph.txt absent but clusters/ present -> the graph was built and consumed
          by mcxload, and the run died later, in MCL or hierarchical clustering. clusters/ is
          created only after the empty-graph check has passed, so its presence dates the failure.

    Getting this wrong is not cosmetic here: "no haplotypes" reads as "deduplication removed the
    haplotypes", which is the conclusion this whole experiment exists to test. Lumping a
    redundant reference, a starved read graph and a genuinely clonal population into one
    `failed:` bucket makes that misreading the path of least resistance.
    """
    snv = os.path.join(rundir, "rvhaplo_snv.txt")
    log = os.path.join(logs_dir, f"{label}__{acc}.log") if logs_dir else ""
    has_log = bool(log) and os.path.exists(log)

    if not os.path.exists(snv):
        return "failed:no_snv_file" if has_log else "no_output"

    size = os.path.getsize(snv)
    if size == 0:
        # Upstream always writes SOMETHING here (positions, or its "Zero SNV sites" note), so an
        # empty file means it crashed before that write.
        return "failed:crash_in_snv_calling"

    with open(snv) as fh:
        body = fh.read()
    if not any(tok.strip().isdigit() for tok in body.replace("\n", "\t").split("\t")):
        return "no_snvs"          # RVHaplo's own "zero SNV sites indicates one haplotype"

    # mcp_read_graph.py's own verdict when fewer than smallest_snv sites survive verification.
    # Not a failure: too few discriminating sites to split IS one haplotype.
    if "small number of SNV sites" in body:
        return "one_haplotype:few_snvs"

    graph = os.path.join(rundir, "rvhaplo_reads_graph.txt")
    if os.path.exists(graph):
        if os.path.getsize(graph) == 0:
            return "failed:empty_read_graph"
    elif os.path.isdir(os.path.join(rundir, "clusters")):
        return "failed:in_clustering"
    return "failed:after_snv_calling"   # sites found, but clustering/reconstruction produced none


def main():
    args = parse_args()
    strains = read_strain_db(args.strain_db)
    logs_dir = args.logs_dir or os.path.join(os.path.dirname(os.path.abspath(args.indir)), "logs")

    if not os.path.isdir(args.indir):
        raise SystemExit(f"not a directory: {args.indir}")

    hap_rows, sum_rows = [], []

    for d in sorted(os.listdir(args.indir)):
        rundir = os.path.join(args.indir, d)
        if not os.path.isdir(rundir):
            continue
        # run_rvhaplo.sh names each run "<label>__<accession>".
        label, _, acc = d.rpartition("__")
        if not label:
            label, acc = "", d
        if args.label and label != args.label:
            continue
        virus = strains.get(acc, "")

        if os.path.exists(os.path.join(rundir, "viral-ref-too-long.flag")):
            sum_rows.append([label, acc, virus, "", "", "", "", "skipped:ref_too_long"])
            continue

        haps = read_fasta(os.path.join(rundir, "rvhaplo_haplotypes.fasta"))
        if not haps:
            sum_rows.append([label, acc, virus, 0, "", "", "",
                             classify_failure(rundir, logs_dir, label, acc)])
            continue

        total_reads, best_ab, best_len = 0, None, None
        for header, seq in haps:
            f = parse_header(header)
            try:
                total_reads += int(float(f.get("Reads", 0)))
            except ValueError:
                pass
            try:
                ab = float(f.get("Abundance", "nan"))
                if best_ab is None or ab > best_ab:
                    best_ab, best_len = ab, f.get("Length", "")
            except ValueError:
                pass
            hap_rows.append([
                label, acc, virus,
                f.get("Haplotype", ""), f.get("Length", str(len(seq))),
                f.get("Abundance", ""), f.get("Reads", ""), f.get("Depth", ""),
                seq[:args.max_seq_len] if args.max_seq_len else seq,
            ])

        sum_rows.append([label, acc, virus, len(haps), total_reads,
                         "" if best_ab is None else f"{best_ab:.6g}",
                         best_len or "", "ok"])

    def write(path, header, rows):
        with open(path, "w") as o:
            o.write("\t".join(header) + "\n")
            for r in rows:
                o.write("\t".join(str(x) for x in r) + "\n")
        print(f"wrote {path}  ({len(rows)} rows)", file=sys.stderr)

    write(f"{args.out_prefix}_haplotypes.tsv", HAP_COLS, hap_rows)
    write(f"{args.out_prefix}_summary.tsv", SUM_COLS, sum_rows)

    ok = [r for r in sum_rows if r[7] == "ok"]
    if ok:
        counts = [int(r[3]) for r in ok]
        print(f"\n{len(ok)} accession(s) with haplotypes; "
              f"mean {sum(counts)/len(counts):.2f}, max {max(counts)}", file=sys.stderr)
    from collections import Counter
    for status, n in sorted(Counter(r[7] for r in sum_rows if r[7] != "ok").items()):
        print(f"  {n} accession(s): {status}", file=sys.stderr)


if __name__ == "__main__":
    main()
