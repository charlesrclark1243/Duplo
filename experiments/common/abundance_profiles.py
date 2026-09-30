#!/usr/bin/env python3
"""Relative abundance profiles and per-sample rate metrics from a run_titrations.sh results tree.

These tables are written:

  <prefix>_accession.tsv   one row per (replicate, titration, tool, accession)
  <prefix>_virus.tsv       the same aggregated to virus, via the strain database
  <prefix>_metrics.tsv     one row per (replicate, titration, tool): the rate metrics
  <prefix>_profile.tsv     the per-tool relative abundance profile, long form: one row per
                           (replicate, sample, tool, taxon)
  <prefix>_profile_<tool>_reads.tsv / _fraction.tsv
                           the same profile as a taxon x sample matrix, one pair per tool

The profile partitions EVERY input read of a tool's FASTQ into exactly one taxon: each virus,
"Host", or "Unclassified" (non-host reads with no viral alignment surviving the soft-clip
filter). Reads therefore sum to the input read count and Fraction sums to 1 per sample.
ViralFraction is the share among viral reads only, and sums to 1 over the virus rows. The input
count comes from the host idxstats: host alignment is primary-only (--secondary=no, -F 2048), so
its mapped + unmapped totals are one record per input read.

Abundance is computed from READ COUNTS in the samtools idxstats the host/viral chain already
writes, not from depth. Depth is length-normalised and mixes two things -- how many molecules
mapped, and how completely each aligned -- so it is the wrong currency for a composition. Depth
is still reported per accession, from the targets logs, because the >80%-coverage metrics need it.

IMPORTANT -- read the ambiguity columns before quoting accession-level numbers. On a panel with
many near-identical references (58,221 accessions over 84 viruses here) minimap2 assigns a read
to ONE of several equally good references, and with --secondary=no that choice is close to
arbitrary for reads whose MAPQ is 0. Accession-level abundance therefore carries real assignment
noise, while VIRUS-level abundance is robust, because the ambiguity is almost entirely between
references of the same virus. Prefer the virus table for any claim; treat the accession table as
a within-virus breakdown.
"""
import argparse
import os
import sys
from collections import defaultdict, OrderedDict


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", required=True,
                    help="run_titrations.sh --outdir (holds <replicate>/ and targets/)")
    ap.add_argument("--strain-db", required=True, help="accession<TAB>virus-name table")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--tools", default="pre_dedup,duplo,blat,picard,samtools,fastdup,seqkit,"
                                       "cdhitdup,dupaway,fastx,clumpify,triededup,pbmarkdup",
                    help="comma list, in report order; missing arms are skipped silently")
    ap.add_argument("--min-cov", type=float, default=80.0,
                    help="horizontal-coverage threshold defining a 'target' (default 80)")
    ap.add_argument("--min-reads", type=int, default=1,
                    help="omit accessions below this read count from the accession table "
                         "(default 1; raise it to keep the file small on a large panel)")
    return ap.parse_args()


def read_strain_db(path):
    out = {}
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").replace("\r", "").split("\t")
            if len(f) >= 2:
                out[f[0]] = f[1].strip()
    return out


def read_idxstats(path):
    """accession -> (length, mapped_reads). samtools idxstats: name, len, mapped, unmapped."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 3 and f[0] != "*":
                try:
                    out[f[0]] = (int(f[1]), int(f[2]))
                except ValueError:
                    continue
    return out


def read_host_totals(path):
    """(host_mapped, unmapped) summed over a host idxstats, '*' row included; None if absent."""
    if not os.path.exists(path):
        return None
    mapped = unmapped = 0
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 4:
                try:
                    mapped += int(f[2])
                    unmapped += int(f[3])
                except ValueError:
                    continue
    return mapped, unmapped


def read_targets_log(path):
    """accession -> (horizontal_cov, mean_depth)."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for i, ln in enumerate(fh):
            f = ln.rstrip("\n").split("\t")
            if i == 0 or len(f) < 4 or f[0] == "Accession":
                continue
            try:
                out[f[0]] = (float(f[2]), float(f[3]))
            except ValueError:
                continue
    return out


def read_on_target(path):
    """titration -> column dict, from on_target_<tool>.tsv."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) == len(head):
                out[f[0]] = dict(zip(head, f))
    return out


def pct(num, den):
    return "" if not den else f"{100.0 * num / den:.4f}"


def main():
    args = parse_args()
    root = args.results_dir
    strains = read_strain_db(args.strain_db)
    tools = [t for t in args.tools.split(",") if t]

    replicates = sorted(d for d in os.listdir(root)
                        if os.path.isdir(os.path.join(root, d)) and d != "targets")
    if not replicates:
        raise SystemExit(f"no replicate directories under {root}")

    acc_rows, virus_rows, met_rows = [], [], []
    # profile: long rows, plus tool -> (replicate, sample) -> taxon -> reads for the matrices
    prof_rows = []
    prof_cells = defaultdict(lambda: defaultdict(dict))
    prof_input = defaultdict(dict)

    for rep in replicates:
        # The pre-dedup arm is the shared baseline: every tool's rows carry its counts alongside
        # their own, so a pre/post pair is readable off one line without joining tables.
        pre_wd = os.path.join(root, rep, "pre_dedup")
        pre_sfx = "_pre_dedup_all_viruses_samtools.idxstats"
        pre_idx = {}
        if os.path.isdir(pre_wd):
            for f in os.listdir(pre_wd):
                if f.endswith(pre_sfx):
                    pre_idx[f[:-len(pre_sfx)]] = read_idxstats(os.path.join(pre_wd, f))

        # pre_dedup has no on_target table of its own -- its counts are the _PreDedup columns of
        # every tool's table -- so borrow the first one available to fill its own row.
        pre_on_t = {}
        for t in tools:
            p = os.path.join(root, rep, f"on_target_{t}.tsv")
            if t != "pre_dedup" and os.path.exists(p):
                for bc, r in read_on_target(p).items():
                    pre_on_t[bc] = {k[:-len("_PreDedup")]: v for k, v in r.items()
                                    if k.endswith("_PreDedup")}
                break

        for tool in tools:
            # idxstats live beside the tool's working files; pre-dedup has its own suffix.
            wd = os.path.join(root, rep, "pre_dedup" if tool == "pre_dedup" else tool)
            if not os.path.isdir(wd):
                continue
            suffix = "_pre_dedup_all_viruses_samtools.idxstats" if tool == "pre_dedup" \
                else "_all_viruses_samtools.idxstats"
            points = sorted(f[:-len(suffix)] for f in os.listdir(wd) if f.endswith(suffix))
            if not points:
                continue

            # on_target_<tool>.tsv carries the rate metrics; pre-dedup has none of its own
            # (its counts live in the _PreDedup columns of every tool's table).
            on_t = pre_on_t if tool == "pre_dedup" \
                else read_on_target(os.path.join(root, rep, f"on_target_{tool}.tsv"))

            for bc in points:
                idx = read_idxstats(os.path.join(wd, bc + suffix))
                pidx = pre_idx.get(bc, {})
                tgt = read_targets_log(os.path.join(root, "targets", rep,
                                                    f"{tool}_{bc}_viral_targets.log"))
                total = sum(m for _, m in idx.values())
                ptotal = sum(m for _, m in pidx.values())

                # ---- accession level -------------------------------------------------
                # reads, pre_reads, n_acc, n_targets
                per_virus = defaultdict(lambda: [0, 0, 0, 0])
                for acc in set(idx) | set(pidx):
                    ln_, reads = idx.get(acc, (pidx.get(acc, (0, 0))[0], 0))
                    preads = pidx.get(acc, (0, 0))[1]
                    virus = strains.get(acc, acc)
                    cov, depth = tgt.get(acc, (None, None))
                    is_target = cov is not None and cov > args.min_cov
                    if reads:
                        per_virus[virus][0] += reads
                        per_virus[virus][2] += 1
                    per_virus[virus][1] += preads
                    if is_target:
                        per_virus[virus][3] += 1
                    if max(reads, preads) >= args.min_reads:
                        acc_rows.append([
                            rep, bc, tool, acc, virus, ln_,
                            reads, preads, pct(reads, total), pct(preads, ptotal),
                            "" if cov is None else f"{cov:.4f}",
                            "" if depth is None else f"{depth:.4f}",
                            "yes" if is_target else "no"])

                # ---- virus level -----------------------------------------------------
                for virus, (reads, preads, n_acc, n_tgt) in sorted(per_virus.items(),
                                                                   key=lambda kv: -kv[1][0]):
                    virus_rows.append([rep, bc, tool, virus, reads, preads,
                                       pct(reads, total), pct(preads, ptotal), n_acc, n_tgt])

                # ---- profile: every input read in exactly one taxon ------------------
                tag = "_pre_dedup" if tool == "pre_dedup" else ""
                ht = read_host_totals(os.path.join(wd, f"{bc}{tag}_remove_host_samtools.idxstats"))
                if ht is None:
                    print(f"WARNING {rep}/{tool}/{bc}: no host idxstats, profile skipped",
                          file=sys.stderr)
                else:
                    host, nonhost = ht
                    n_in = host + nonhost
                    unclass = nonhost - total
                    if unclass < 0:
                        print(f"WARNING {rep}/{tool}/{bc}: {total} viral reads exceed "
                              f"{nonhost} non-host reads; profile skipped", file=sys.stderr)
                    else:
                        taxa = [(v, "virus", r[0]) for v, r in
                                sorted(per_virus.items(), key=lambda kv: (-kv[1][0], kv[0]))
                                if r[0] > 0]
                        taxa += [("Host", "host", host), ("Unclassified", "unclassified", unclass)]
                        for name, cat, reads in taxa:
                            prof_rows.append([
                                rep, bc, tool, name, cat, reads,
                                f"{reads / n_in:.6f}" if n_in else "",
                                f"{reads / total:.6f}" if (cat == "virus" and total) else ""])
                            prof_cells[tool][(rep, bc)][name] = reads
                            prof_input[tool][(rep, bc)] = n_in

                # ---- per-sample rates ------------------------------------------------
                targets = [(a, c, d) for a, (c, d) in tgt.items() if c > args.min_cov]
                mean_dep = (sum(d for _, _, d in targets) / len(targets)) if targets else ""
                r = on_t.get(bc, {})

                def g(k):
                    try:
                        return float(r.get(k, ""))
                    except ValueError:
                        return None

                inp, pre = g("NumberOfInputReads"), g("NumberOfInputReads_PreDedup")
                met_rows.append([
                    rep, bc, tool,
                    r.get("NumberOfInputReads", ""), r.get("NumberOfInputReads_PreDedup", ""),
                    "" if (inp is None or not pre) else f"{100.0 * (1 - inp / pre):.4f}",
                    r.get("MappedToViralDB", ""), r.get("MappedToViralDB_PreDedup", ""),
                    r.get("OnTargetPercent", ""), r.get("OnTargetPercent_PreDedup", ""),
                    r.get("MappedToHost", ""), r.get("MappedToHost_PreDedup", ""),
                    r.get("HostReadsPercent", ""), r.get("HostReadsPercent_PreDedup", ""),
                    r.get("Unmapped", ""), r.get("Unmapped_PreDedup", ""),
                    "" if (inp is None or g("Unmapped") is None) else pct(g("Unmapped"), inp),
                    "" if (pre is None or g("Unmapped_PreDedup") is None)
                    else pct(g("Unmapped_PreDedup"), pre),
                    len(targets),
                    "" if mean_dep == "" else f"{mean_dep:.4f}",
                    sum(1 for _, m in idx.values() if m > 0),
                    len({strains.get(a, a) for a, (_, m) in idx.items() if m > 0}),
                    sum(1 for _, m in pidx.values() if m > 0),
                    len({strains.get(a, a) for a, (_, m) in pidx.items() if m > 0}),
                ])

    def write(path, header, rows):
        with open(path, "w") as o:
            o.write("\t".join(header) + "\n")
            for r in rows:
                o.write("\t".join(str(x) for x in r) + "\n")
        print(f"wrote {path}  ({len(rows)} rows)", file=sys.stderr)

    write(f"{args.out_prefix}_accession.tsv",
          ["Replicate", "Titration", "Tool", "Accession", "Virus", "Length",
           "Reads", "Reads_PreDedup", "RelAbundancePct", "RelAbundancePct_PreDedup",
           "HorizontalCov", "MeanDepth", "IsTarget"], acc_rows)
    write(f"{args.out_prefix}_virus.tsv",
          ["Replicate", "Titration", "Tool", "Virus", "Reads", "Reads_PreDedup",
           "RelAbundancePct", "RelAbundancePct_PreDedup",
           "AccessionsWithReads", "TargetsAboveMinCov"], virus_rows)
    write(f"{args.out_prefix}_metrics.tsv",
          ["Replicate", "Titration", "Tool", "Reads", "Reads_PreDedup", "DedupRatePct",
           "OnTargetReads", "OnTargetReads_PreDedup", "OnTargetPct", "OnTargetPct_PreDedup",
           "HostReads", "HostReads_PreDedup", "HostPct", "HostPct_PreDedup",
           "UnmappedReads", "UnmappedReads_PreDedup", "UnmappedPct", "UnmappedPct_PreDedup",
           "NumTargets", "MeanDepthOnTargets",
           "AccessionsPresent", "VirusesPresent",
           "AccessionsPresent_PreDedup", "VirusesPresent_PreDedup"], met_rows)
    write(f"{args.out_prefix}_profile.tsv",
          ["Replicate", "Sample", "Tool", "Taxon", "Category", "Reads", "Fraction",
           "ViralFraction"], prof_rows)

    # Taxon x sample matrices, one pair per tool. Viruses by total reads across samples, then
    # Host and Unclassified last; a virus absent from a sample is 0. Columns are the sample name,
    # prefixed with the replicate only when there is more than one.
    for tool in tools:
        cells = prof_cells.get(tool)
        if not cells:
            continue
        cols = sorted(cells)
        multi = len({r for r, _ in cols}) > 1
        names = [f"{r}/{s}" if multi else s for r, s in cols]
        vtot = defaultdict(int)
        for c in cols:
            for name, reads in cells[c].items():
                if name not in ("Host", "Unclassified"):
                    vtot[name] += reads
        taxa = sorted(vtot, key=lambda v: (-vtot[v], v)) + ["Host", "Unclassified"]
        reads_m = [[t] + [cells[c].get(t, 0) for c in cols] for t in taxa]
        frac_m = [[t] + [f"{cells[c].get(t, 0) / prof_input[tool][c]:.6f}"
                         if prof_input[tool][c] else "" for c in cols] for t in taxa]
        write(f"{args.out_prefix}_profile_{tool}_reads.tsv", ["Taxon"] + names, reads_m)
        write(f"{args.out_prefix}_profile_{tool}_fraction.tsv", ["Taxon"] + names, frac_m)

    # Per-(replicate, tool) means of the two "mean per sample" metrics, since those are defined
    # as averages over a replicate's titration points rather than per point.
    print("\nmean over titration points, per replicate and tool:", file=sys.stderr)
    print(f"  {'replicate':<10}{'tool':<12}{'mean #targets':>15}{'mean depth on targets':>24}",
          file=sys.stderr)
    agg = defaultdict(list)
    for r in met_rows:
        if r[19] != "":
            agg[(r[0], r[2])].append((r[18], float(r[19])))
    for (rep, tool), vals in sorted(agg.items()):
        n = sum(v[0] for v in vals) / len(vals)
        d = sum(v[1] for v in vals) / len(vals)
        print(f"  {rep:<10}{tool:<12}{n:>15.2f}{d:>24.2f}", file=sys.stderr)


if __name__ == "__main__":
    main()
