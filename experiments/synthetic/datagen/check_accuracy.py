#!/usr/bin/env python3
"""
Post-pbsim sanity gate: measure the REALIZED read accuracy from the MAF and fail
loudly if it is materially below the requested --target.

Why this exists: pbsim's --accuracy-mean is not guaranteed to be delivered. The
qshmm method in particular caps near the quality model's intrinsic accuracy, so
asking for 0.99 silently produced ~0.95 reads -- which broke every downstream
expectation. This gate makes that impossible to miss again.

Metric: per-read identity = matches / alignment_columns, read vs its own template
(the two 's' lines of each MAF 'a' block). We gate on the MEDIAN (robust to the
low-accuracy tail) and FAIL when (target - median) > --tol, i.e. reads are more
than --tol *worse* than asked. Reads better than target never fail.

Writes a one-row realized_accuracy.tsv next to --out for the record, and prints a
PASS/FAIL banner. Exit code 0 = pass, 1 = fail (so a shell can react).
"""

import argparse
import glob
import gzip
import statistics
import sys


def open_maybe_gz(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_identities(maf_paths: list[str]) -> list[float]:
    ids: list[float] = []
    for path in maf_paths:
        with open_maybe_gz(path) as f:
            block: list[str] = []
            for line in f:
                if line.startswith("a"):
                    block = []
                elif line.startswith("s "):
                    block.append(line.split()[-1])  # last token = gapped sequence
                    if len(block) == 2:
                        ref, read = block
                        if len(ref) == len(read) and ref:
                            m = sum(1 for a, b in zip(ref, read) if a == b and a != "-")
                            ids.append(m / len(ref))
                        block = []
    return ids


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--maf", nargs="+", required=True, help="pbsim MAF file(s)/globs.")
    ap.add_argument("--target", type=float, required=True, help="Requested accuracy-mean.")
    ap.add_argument("--tol", type=float, default=0.02,
                    help="Fail if realized MEDIAN is more than tol below target (default 0.02).")
    ap.add_argument("--label", default="", help="Sample label for the banner.")
    ap.add_argument("--out", help="Path to write realized_accuracy.tsv.")
    args = ap.parse_args()

    maf_paths: list[str] = []
    for pat in args.maf:
        maf_paths.extend(glob.glob(pat))
    maf_paths = sorted(set(maf_paths))
    if not maf_paths:
        sys.exit(f"check_accuracy: no MAF files matched: {args.maf}")

    ids = read_identities(maf_paths)
    if not ids:
        sys.exit("check_accuracy: parsed 0 alignments from the MAF.")

    ids.sort()
    mean = statistics.mean(ids)
    median = statistics.median(ids)
    p05 = ids[int(0.05 * (len(ids) - 1))]
    frac90 = sum(1 for x in ids if x < 0.90) / len(ids)
    deviation = args.target - median  # >0 means reads are worse than asked
    ok = deviation <= args.tol

    if args.out:
        with open(args.out, "w") as o:
            o.write("label\ttarget\trealized_mean\trealized_median\tp05\tfrac_below_0.90\tn_reads\tpass\n")
            o.write(f"{args.label}\t{args.target:.3f}\t{mean:.4f}\t{median:.4f}\t{p05:.4f}\t"
                    f"{frac90:.4f}\t{len(ids)}\t{'yes' if ok else 'NO'}\n")

    # Red only when stderr is a terminal; plain text in redirected logs.
    red = "\033[1;31m" if sys.stderr.isatty() else ""
    nc = "\033[0m" if sys.stderr.isatty() else ""
    bar = "=" * 64
    status = "ok" if ok else "BELOW TARGET"
    head = "" if ok else red
    print(f"{head}{bar}{nc}", file=sys.stderr)
    print(f"{head}[accuracy gate] {args.label}  target={args.target:.3f}  -> {status}{nc}",
          file=sys.stderr)
    print(f"{head}  realized: mean={mean:.3f}  median={median:.3f}  p05={p05:.3f}  "
          f"%reads<0.90={frac90:.0%}  (n={len(ids)}){nc}", file=sys.stderr)
    if not ok:
        print(f"{red}  WARNING: median is {deviation:.3f} below target (tol={args.tol:.3f}). "
              f"pbsim did not deliver the\n  requested accuracy. If you are at the model ceiling "
              f"(ERRHMM-ONT-HQ tops out ~0.977\n  median), lower this target or raise --tol; "
              f"do NOT mislabel the dataset.{nc}", file=sys.stderr)
    print(f"{head}{bar}{nc}", file=sys.stderr)
    # Nonzero exit lets the caller flag the run; the pipeline only WARNS, never aborts.
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
