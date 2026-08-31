#!/usr/bin/env python3
"""Collect per-sample selected-viral-target logs into one long table plus a side-by-side pivot.

Input is whatever `viral_targets.sh` wrote: one `*_selected_viral_targets.log` per (arm, sample),
each holding the accessions that cleared 80% horizontal coverage, one row per virus:

    Accession   Strain                  HorizontalCov   MeanDepth

This script does no scoring of its own -- it only gathers those rows and lays them out so the
arms can be read against each other, in the shape of Table 2 of the TELSVirus paper: one row per
titration point, one column pair per arm.

A sample with no target above threshold is not an error; it is a real result (the dilution went
below detection) and appears as an empty cell, distinct from a missing input file, which is
reported separately.
"""
import argparse
import os
from collections import OrderedDict

# add_viral_segments.py appends Serotype/Strain/Segment; the four leading columns are unchanged,
# so both the 4-column and 7-column forms are read the same way.
BASE_COLS = ["Accession", "Strain", "HorizontalCov", "MeanDepth"]


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--parts", required=True,
                    help="TSV of 'arm<TAB>sample<TAB>path_to_selected_viral_targets.log' rows")
    ap.add_argument("--out-tsv", required=True, help="long-form table, one row per target")
    ap.add_argument("--out-table", help="human-readable pivot (default: stdout only)")
    ap.add_argument("--virus",
                    help="pivot on this virus (substring match on Strain). Default: the virus "
                         "present in the most (arm, sample) pairs. On a multi-virus panel this "
                         "should normally be set: the best-covered target may be an incidental "
                         "co-infection rather than the virus under study.")
    ap.add_argument("--accession",
                    help="pin the pivot to this exact accession instead of the best-covered "
                         "reference for the virus. Use it to report a specific published "
                         "reference (e.g. a genome named in someone else's table) so the "
                         "numbers are comparable row for row -- but see the caveat about "
                         "duplicate references in the README.")
    ap.add_argument("--pin-arm",
                    help="score every arm on the accession THIS arm selected, per sample "
                         "(e.g. --pin-arm pre_dedup). Without it each cell selects its own "
                         "accession, so arms can be compared on different references: on a panel "
                         "of near-identical genomes the top candidates differ by hundredths of a "
                         "point of coverage while their mean depth differs several-fold, and the "
                         "size of that tie cluster grows with depth -- so the deepest arm gets "
                         "the most arbitrary reference. Mutually exclusive with --accession, "
                         "which pins one accession for the whole table rather than per sample.")
    ap.add_argument("--ratio-arm",
                    help="add a Depth-x column giving each arm's mean depth as a multiple of this "
                         "arm's, per sample (defaults to --pin-arm when that is given). Only "
                         "meaningful when both arms are scored on the same accession.")
    ap.add_argument("--tie-window", type=float, default=0.1,
                    help="width in coverage percentage points of the 'tie' column: how many "
                         "references of the selected virus sit within this much of the cell's "
                         "best. 1 means the target is well determined; a large value means the "
                         "reported depth depends on an essentially arbitrary pick (default 0.1)")
    ap.add_argument("--min-cov", type=float, default=80.0,
                    help="horizontal-coverage threshold counted in the n>= column (default 80, "
                         "the pipeline's own selection threshold). Rows below it are still "
                         "reported -- feeding this the full {prefix}_viral_targets.log rather "
                         "than the pre-filtered _selected_ log is what lets the table follow a "
                         "dilution series past the point where it drops below threshold.")
    return ap.parse_args()


def read_log(path):
    """Rows of a selected-targets log, as dicts. The header survives the pipeline's `$3 > 80.0`
    filter (awk compares the non-numeric 'HorizontalCov' as a string), so it is dropped here."""
    out = []
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 4 or f[0] == "Accession":
                continue
            try:
                cov, depth = float(f[2]), float(f[3])
            except ValueError:
                continue
            out.append({"Accession": f[0], "Strain": f[1].strip(),
                        "HorizontalCov": cov, "MeanDepth": depth})
    return out


def main():
    args = parse_args()

    rows, missing = [], []
    with open(args.parts) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if not ln or ln.startswith("#"):
                continue
            arm, sample, path = ln.split("\t")
            if not os.path.exists(path):
                missing.append((arm, sample, path))
                continue
            hits = read_log(path)
            if not hits:
                # Below detection: keep the (arm, sample) visible in the pivot as an empty cell.
                rows.append({"Arm": arm, "Sample": sample, "Accession": "",
                             "Strain": "", "HorizontalCov": "", "MeanDepth": ""})
                continue
            for h in hits:
                rows.append({"Arm": arm, "Sample": sample, **h})

    if missing:
        print(f"{len(missing)} input(s) not found:")
        for arm, sample, path in missing:
            print(f"  {arm}/{sample}: {path}")
    if not rows:
        raise SystemExit("no selected-target logs found - nothing to tabulate")

    cols = ["Arm", "Sample"] + BASE_COLS
    with open(args.out_tsv, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {args.out_tsv}  ({len(rows)} rows)")

    # Pivot: pick the virus seen in the most (arm, sample) pairs unless told otherwise.
    real = [r for r in rows if r["Strain"]]
    if not real:
        print("no targets above 80% horizontal coverage in any sample - no pivot to build")
        return
    if args.accession:
        sel = [r for r in real if r["Accession"] == args.accession]
        if not sel:
            raise SystemExit(f"accession {args.accession!r} has no rows in any input; it may be "
                             f"absent from the panel, or have no coverage in any sample")
        strain_name = sel[0]["Strain"]
        virus = f"{strain_name}  [pinned to {args.accession}]"
    elif args.virus:
        virus = args.virus
        sel = [r for r in real if virus.lower() in r["Strain"].lower()]
        if not sel:
            raise SystemExit(f"no target matches --virus {virus!r}; "
                             f"seen: {sorted({r['Strain'] for r in real})}")
        virus = strain_name = sel[0]["Strain"]
    else:
        counts = OrderedDict()
        for r in real:
            counts.setdefault(r["Strain"], set()).add((r["Arm"], r["Sample"]))
        virus = strain_name = max(counts, key=lambda k: len(counts[k]))
        sel = [r for r in real if r["Strain"] == virus]

    arms = sorted({r["Arm"] for r in rows})
    samples = sorted({r["Sample"] for r in rows})

    # One accession per (arm, sample), chosen exactly as get_viral_targets chooses it: sort the
    # strain's survivors by (HorizontalCov, MeanDepth, Accession) descending and keep the first.
    # A panel of near-identical references puts many accessions over 80% -- 14 of the 415 PRRSV
    # genomes for a single titration point -- so picking arbitrarily would make the whole table
    # depend on dict ordering.
    #
    # That makes each cell deterministic but still lets two arms be scored on DIFFERENT
    # references, which is not a comparison. --pin-arm fixes the reference per sample from one
    # arm's own selection and scores every other arm on it.
    def _rank(r):
        return (r["HorizontalCov"], r["MeanDepth"], r["Accession"])

    pinned = {}                     # sample -> (accession, cleared_min_cov)
    if args.pin_arm:
        if args.accession:
            raise SystemExit("--pin-arm and --accession are mutually exclusive: the first pins "
                             "per sample, the second pins one accession for the whole table")
        if args.pin_arm not in {r["Arm"] for r in rows}:
            raise SystemExit(f"--pin-arm {args.pin_arm!r} is not an arm in {args.parts}; "
                             f"present: {sorted({r['Arm'] for r in rows})}")
        for s in samples:
            cand = [r for r in sel if r["Arm"] == args.pin_arm and r["Sample"] == s]
            if not cand:
                continue
            # Prefer the pipeline's own >min_cov survivors; below detection fall back to the
            # best-covered reference so the dilute tail still reports rather than going blank.
            above = [r for r in cand if r["HorizontalCov"] > args.min_cov]
            best = max(above or cand, key=_rank)
            pinned[s] = (best["Accession"], bool(above))

    cell = {}
    for r in sel:
        k = (r["Arm"], r["Sample"])
        if args.pin_arm:
            want = pinned.get(r["Sample"])
            if want is not None and r["Accession"] == want[0]:
                cell[k] = (None, r)
        elif k not in cell or _rank(r) > cell[k][0]:
            cell[k] = (_rank(r), r)

    # How many references of this virus sit within --tie-window of the cell's best. Computed over
    # every reference above min_cov, independently of which one the cell reports, so it measures
    # how well determined the target is rather than anything about the pick itself.
    tie = {}
    for r in real:
        if r["Strain"] == strain_name and r["HorizontalCov"] > args.min_cov:
            tie.setdefault((r["Arm"], r["Sample"]), []).append(r["HorizontalCov"])
    tie = {k: sum(1 for c in v if c >= max(v) - args.tie_window) for k, v in tie.items()}

    ratio_arm = args.ratio_arm or args.pin_arm
    if ratio_arm and ratio_arm not in {r["Arm"] for r in rows}:
        raise SystemExit(f"--ratio-arm {ratio_arm!r} is not an arm in {args.parts}; "
                         f"present: {sorted({r['Arm'] for r in rows})}")

    # Counted over every reference for this virus, not just the pivoted one -- with --accession
    # the pivot holds a single reference, and the useful question is still how many references
    # of that virus cleared threshold, i.e. how far the reads were spread.
    n_over = {}
    for r in real:
        if r["Strain"] == strain_name and r["HorizontalCov"] >= args.min_cov:
            k = (r["Arm"], r["Sample"])
            n_over[k] = n_over.get(k, 0) + 1

    ncol = f"n>={args.min_cov:g}%"
    # (header, width) per arm. Depth-x only appears when there is an arm to divide by.
    spec = [("Accession", 18), ("GenomeFrac%", 13), ("MeanDepth", 12)]
    if ratio_arm:
        spec.append(("Depth-x", 10))
    spec += [(ncol, 9), ("tie", 6)]
    block = sum(width for _, width in spec)

    w = max(len(s) for s in samples) + 2
    head = f"{'Sample':<{w}}" + "".join(f"{a:>{block}}" for a in arms)
    sub = f"{'':<{w}}" + "".join("".join(f"{h:>{width}}" for h, width in spec) for _ in arms)

    note = ("accession = best-covered reference for this virus, per get_viral_targets"
            if not args.pin_arm else
            f"accession pinned per sample to the {args.pin_arm} arm's selection")
    legend = [note, f"{ncol} = how many references cleared the selection threshold",
              f"tie = references within {args.tie_window:g} points of the cell's best"]
    if ratio_arm:
        legend.insert(1, f"Depth-x = mean depth as a multiple of the {ratio_arm} arm's")
    lines = [f"Selected target: {virus}", "(" + "; ".join(legend) + ")",
             "", head, sub, "-" * len(sub)]

    for s in samples:
        ref = cell.get((ratio_arm, s)) if ratio_arm else None
        line = f"{s:<{w}}"
        for a in arms:
            hit = cell.get((a, s))
            if hit is None:
                line += "".join(f"{'-':>{width}}" for _, width in spec)
                continue
            r = hit[1]
            line += f"{r['Accession']:>18}{r['HorizontalCov']:>13.2f}{r['MeanDepth']:>12.2f}"
            if ratio_arm:
                base = ref[1]["MeanDepth"] if ref else 0.0
                line += (f"{r['MeanDepth'] / base:>8.3f}x" if base else f"{'-':>9}")
            line += f"{n_over.get((a, s), 0):>9}{tie.get((a, s), 0):>6}"
        lines.append(line)

    # A pin that fell back below the selection threshold is still a usable row -- it is how the
    # dilute tail stays in the table -- but it is not the pipeline's "selected target", so say so
    # rather than letting it read as one.
    fell_back = [s for s, (_, cleared) in sorted(pinned.items()) if not cleared]
    if fell_back:
        lines += ["", f"* pinned below the {args.min_cov:g}% threshold (best-covered reference "
                      f"used instead): {', '.join(fell_back)}"]
    text = "\n".join(lines)

    print()
    print(text)
    if args.out_table:
        with open(args.out_table, "w") as o:
            o.write(text + "\n")
        print(f"\nwrote {args.out_table}")


if __name__ == "__main__":
    main()
