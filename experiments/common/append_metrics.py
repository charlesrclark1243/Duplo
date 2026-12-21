#!/usr/bin/env python3
"""Append one (tool, replicate) slice of results to a growing long-form TSV.

run_titrations.sh finishes a tool on one replicate before moving to the next, so every slice is
final the moment it is written -- there is no reason to wait for the whole run before the numbers
exist. This emits that slice immediately: one row per titration point, carrying both metric
families side by side.

  * on-target read counts, from the tool's on_target_<tool>.tsv
  * the coverage metrics of Table 2 of the TELSVirus paper, from the per-point *_viral_targets.log files

Coverage metrics are scored on the accession --pin-arm selected for that titration point, not on
each arm's own best. On a panel of near-identical genomes the top candidates are separated by
hundredths of a coverage point while their mean depth differs several-fold, so per-arm selection
compares two tools on two different references. See tabulate_targets.py --pin-arm.

Re-running a slice REPLACES its rows rather than duplicating them, so a resumed or re-run tool
converges on one row per (replicate, titration, tool).
"""
import argparse
import os

# Two reference choices, because the two questions need different ones.
#
#   Best*    -- each arm on ITS OWN best reference, the way get_viral_targets picks it. This is
#               the genome-fraction statistic: an absolute "how much of a PRRSV genome came back",
#               read against the 80% threshold. It is stable -- Duplo's value moves <0.3 points
#               across a 56-reference change to the panel.
#   Pinned*  -- every arm on the SAME accession, needed for DepthRatio, since depth measured on
#               two different references is not a comparison.
#
# Deliberately absent: a genome-fraction DIFFERENCE against pre-dedup. Each arm's raw value is a
# row here (pre_dedup included), so a difference is available to anyone who wants one -- but it
# subtracts two independently reference-selected numbers and is far noisier than either. On
# apr03 it swung up to 4.7 points between panels while the raw values moved <0.3.
COLS = ["Sample", "Titration", "Tool",
        "InputReads", "MappedToHost", "MappedToViralDB", "Unmapped",
        "HostPct", "OnTargetPct", "InputReads_Pre", "OnTargetPct_Pre",
        "BestAccession", "BestGenomeFrac", "BestMeanDepth", "BestCleared",
        "PinnedAccession", "PinnedGenomeFrac", "MeanDepth", "DepthRatio",
        "NgeMinCov", "TieCluster"]

NA = ""


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True, help="replicate name, e.g. apr03")
    ap.add_argument("--tool", required=True, help="arm name, e.g. duplo (or pre_dedup)")
    ap.add_argument("--out-tsv", required=True, help="long-form TSV to create or append to")
    ap.add_argument("--on-target", default="", help="the tool's on_target_<tool>.tsv, if any")
    ap.add_argument("--targets-parts", default="",
                    help="targets.parts (sample/tool/titration/selected/depth/unfiltered rows)")
    ap.add_argument("--pin-arm", default="pre_dedup",
                    help="arm whose per-point selection fixes the accession (default pre_dedup); "
                         "pass '' to let each arm pick its own")
    ap.add_argument("--virus", default="", help="substring filter on the Strain column")
    ap.add_argument("--min-cov", type=float, default=80.0)
    ap.add_argument("--tie-window", type=float, default=0.1)
    return ap.parse_args()


def read_targets_log(path, virus):
    """accession -> (genome_fraction, mean_depth), optionally restricted to one virus."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as fh:
        for i, ln in enumerate(fh):
            f = ln.rstrip("\n").split("\t")
            if i == 0 or len(f) < 4 or f[0] == "Accession":
                continue
            if virus and virus.lower() not in f[1].lower():
                continue
            try:
                out[f[0]] = (float(f[2]), float(f[3]))
            except ValueError:
                continue
    return out


def read_on_target(path):
    """titration -> dict of the on_target_<tool>.tsv columns."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) == len(head):
                out[f[0]] = dict(zip(head, f))
    return out


def read_parts(path):
    """(sample, tool, titration) -> unfiltered viral_targets.log path."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 6:
                out[(f[0], f[1], f[2])] = f[5]
    return out


def select(rows, min_cov):
    """(accession, cleared) using find_viral_targets.get_viral_targets' own ordering."""
    if not rows:
        return None, False
    above = {a: v for a, v in rows.items() if v[0] > min_cov}
    pool = above or rows
    acc = max(pool, key=lambda a: (pool[a][0], pool[a][1], a))
    return acc, bool(above)


def tie_count(rows, min_cov, window):
    above = sorted((gf for gf, _ in rows.values() if gf > min_cov), reverse=True)
    return sum(1 for gf in above if gf >= above[0] - window) if above else 0


def fmt(v, spec=".4f"):
    return NA if v is None else (format(v, spec) if isinstance(v, float) else str(v))


def main():
    args = parse_args()

    on_target = read_on_target(args.on_target)
    parts = read_parts(args.targets_parts)

    titrations = sorted(set(on_target) |
                        {t for (s, a, t) in parts if s == args.sample and a == args.tool})
    if not titrations:
        raise SystemExit(f"no titration points found for {args.sample}/{args.tool}")

    pin_arm = args.pin_arm or args.tool
    rows = []
    for t in titrations:
        ot = on_target.get(t, {})
        mine = read_targets_log(parts.get((args.sample, args.tool, t), ""), args.virus)
        pin = read_targets_log(parts.get((args.sample, pin_arm, t), ""), args.virus)

        # Genome fraction: this arm's own best reference.
        best, best_cleared = select(mine, args.min_cov) if mine else (None, False)
        bgf, bmd = mine.get(best, (None, None)) if best else (None, None)

        # Depth ratio: the pin arm's reference, so both arms are measured on the same genome.
        # PinnedGenomeFrac is this arm's coverage OF that reference, and is the check on whether
        # the ratio means anything: an arm whose reads concentrated elsewhere can show a low
        # pinned depth while covering its own best reference far better, in which case the ratio
        # is reporting reference choice rather than depth loss.
        acc, _ = select(pin, args.min_cov) if pin else (None, False)
        pgf, md = mine.get(acc, (None, None)) if acc else (None, None)
        pmd = pin.get(acc, (None, None))[1] if acc else None
        ratio = (md / pmd) if (md is not None and pmd) else None

        rows.append([
            args.sample, t, args.tool,
            ot.get("NumberOfInputReads", NA), ot.get("MappedToHost", NA),
            ot.get("MappedToViralDB", NA), ot.get("Unmapped", NA),
            ot.get("HostReadsPercent", NA), ot.get("OnTargetPercent", NA),
            ot.get("NumberOfInputReads_PreDedup", NA), ot.get("OnTargetPercent_PreDedup", NA),
            best or NA, fmt(bgf), fmt(bmd, ".4f"),
            ("yes" if best_cleared else "no") if best else NA,
            acc or NA, fmt(pgf), fmt(md, ".4f"), fmt(ratio, ".5f"),
            str(sum(1 for v in mine.values() if v[0] > args.min_cov)) if mine else NA,
            str(tie_count(mine, args.min_cov, args.tie_window)) if mine else NA,
        ])

    # Replace this slice rather than appending a second copy of it.
    keep = []
    if os.path.exists(args.out_tsv):
        with open(args.out_tsv) as fh:
            for i, ln in enumerate(fh):
                f = ln.rstrip("\n").split("\t")
                if i == 0 and f and f[0] == "Sample":
                    continue
                if len(f) >= 3 and f[0] == args.sample and f[2] == args.tool:
                    continue
                if f and any(x for x in f):
                    keep.append(f)

    with open(args.out_tsv, "w") as o:
        o.write("\t".join(COLS) + "\n")
        for r in keep + rows:
            o.write("\t".join(str(x) for x in r) + "\n")

    print(f"[append_metrics] {args.sample}/{args.tool}: {len(rows)} row(s) -> {args.out_tsv} "
          f"({len(keep) + len(rows)} total)")


if __name__ == "__main__":
    main()
