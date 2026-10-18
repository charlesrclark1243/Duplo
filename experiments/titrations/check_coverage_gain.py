#!/usr/bin/env python3
"""Explain the genome-fraction positions one deduplicated arm covers that pre-dedup does not.

Genome fraction (find_viral_targets.py) counts a position as covered when samtools mpileup
reports depth > 0, and mpileup's default filters (min base quality 13, BAQ on) apply before that
count, as does its per-file depth cap (-d, 8000 by default), which DISCARDS reads once a
position is full, so a long read dropped at a deep position loses its coverage of every position
downstream. A position can therefore become "covered" after deduplication for three reasons,
tested in this order:

  1. depth_cap: the pre-dedup reads cover the position once the cap is lifted (-d 0); they were
     discarded at a deeper position upstream, and deduplication brought that depth under the cap.
  2. base_quality_filter: uncapped pre-dedup reads reach the position, but every base there is
     below Q13 (after BAQ) and is dropped; Duplo's consensus reads carry a flat Q20-21 and pass.
  3. no_pre_dedup_read: no pre-dedup read reaches the position even with the cap and quality
     filters off (-d 0 -Q 0 -B), and a deduplicated read does.

For each position covered in --dedup-bam but not in --pre-bam, this reports the cause and the
reads covering it after deduplication: their cluster size (from Duplo's "_consN" read-name suffix; 1 = emitted
unchanged), MAPQ and soft-clipped fraction, against the same statistics for every read in the
deduplicated alignment.

Both BAMs must be the soft-clip-filtered alignments viral_targets.sh writes with --keep-bam
(<prefix>.sftclp.bam), and --max-depth the cap they were scored with.
"""
import argparse
import csv
import re
import statistics
import subprocess
import sys

CONS_RE = re.compile(r"_cons(\d+)$")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def pileup(bam, acc, max_depth, extra=(), names=True):
    """{position: (depth, [read names])} for one accession, via samtools mpileup.

    The output is streamed, and names=False keeps only the depth: an uncapped pre-dedup pileup
    reaches ~10^5 reads per position, and holding every read name exhausts memory."""
    cmd = ["samtools", "mpileup", "-d", str(max_depth), *(["--output-QNAME"] if names else []),
           "-r", acc, *extra, bam]
    out = {}
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            f = line.rstrip("\n").split("\t", 7 if names else 4)
            depth = int(f[3])
            qn = f[6].split(",") if names and depth > 0 and len(f) > 6 \
                and f[6] not in ("", "*") else []
            out[int(f[1])] = (depth, qn)
    if proc.returncode:
        raise subprocess.CalledProcessError(proc.returncode, cmd)
    return out


def cluster_size(name):
    m = CONS_RE.search(name)
    return int(m.group(1)) if m else 1


def read_stats(bam, acc):
    """{read name: stats} for every primary alignment to acc."""
    cmd = ["samtools", "view", "-F", "0x904", bam, acc]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    out = {}
    for line in res.stdout.splitlines():
        f = line.split("\t")
        ops = [(int(n), op) for n, op in CIGAR_RE.findall(f[5])]
        qlen = sum(n for n, op in ops if op in "MIS=X")
        clip = sum(n for n, op in ops if op == "S")
        span = sum(n for n, op in ops if op in "MDN=X")
        nm = next((t[5:] for t in f[11:] if t.startswith("NM:i:")), "")
        out[f[0]] = {
            "read": f[0],
            "cluster_size": cluster_size(f[0]),
            "start": int(f[3]),
            "end": int(f[3]) + span - 1,
            "mapq": int(f[4]),
            "read_len": qlen,
            "softclip_frac": clip / qlen if qlen else 0.0,
            "nm": nm,
        }
    return out


def intervals(positions):
    """Collapse sorted positions into 'a-b' runs."""
    runs, start, prev = [], None, None
    for p in positions:
        if start is None:
            start = prev = p
        elif p == prev + 1:
            prev = p
        else:
            runs.append((start, prev))
            start = prev = p
    if start is not None:
        runs.append((start, prev))
    return ";".join(f"{a}-{b}" if a != b else str(a) for a, b in runs)


def med(xs):
    return f"{statistics.median(xs):.4f}" if xs else "NA"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pre-bam", required=True)
    ap.add_argument("--dedup-bam", required=True)
    ap.add_argument("--accession", required=True)
    ap.add_argument("--max-depth", type=int, default=8000)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--titration", required=True)
    ap.add_argument("--outprefix", required=True)
    a = ap.parse_args()

    pre = pileup(a.pre_bam, a.accession, a.max_depth, names=False)
    pre_uncapped = pileup(a.pre_bam, a.accession, 0, names=False)
    pre_raw = pileup(a.pre_bam, a.accession, 0, extra=("-Q", "0", "-B"), names=False)
    ded = pileup(a.dedup_bam, a.accession, a.max_depth)

    def covered(pu, p):
        return pu.get(p, (0, []))[0] > 0

    def cause(p):
        if covered(pre_uncapped, p):
            return "depth_cap"
        return "base_quality_filter" if covered(pre_raw, p) else "no_pre_dedup_read"

    allpos = sorted(set(pre) | set(ded))
    gained = [p for p in allpos if covered(ded, p) and not covered(pre, p)]
    lost = [p for p in allpos if covered(pre, p) and not covered(ded, p)]

    reads = read_stats(a.dedup_bam, a.accession)
    covering = {}
    with open(f"{a.outprefix}_positions.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["Sample", "Titration", "Position", "DedupDepth", "PreDepth",
                    "PreDepthUncapped", "PreDepthUncappedNoQualFilter", "Cause",
                    "MinClusterSize", "DedupReads"])
        for p in gained:
            depth, names = ded[p]
            for n in names:
                covering[n] = covering.get(n, 0) + 1
            sizes = [cluster_size(n) for n in names]
            w.writerow([a.sample, a.titration, p, depth, 0,
                        pre_uncapped.get(p, (0, []))[0], pre_raw.get(p, (0, []))[0], cause(p),
                        min(sizes) if sizes else "NA", ",".join(names)])

    with open(f"{a.outprefix}_reads.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["Sample", "Titration", "Read", "ClusterSize", "Start", "End", "MAPQ",
                    "ReadLen", "SoftclipFrac", "NM", "GainedPositionsCovered"])
        for n in sorted(covering):
            r = reads.get(n)
            if r is None:
                sys.exit(f"error: {n} is in the pileup of {a.dedup_bam} but has no primary "
                         f"alignment to {a.accession}")
            w.writerow([a.sample, a.titration, n, r["cluster_size"], r["start"], r["end"],
                        r["mapq"], r["read_len"], f"{r['softclip_frac']:.4f}", r["nm"],
                        covering[n]])

    cov = [reads[n] for n in covering]
    allr = list(reads.values())
    causes = [cause(p) for p in gained]
    only_ge3 = sum(1 for p in gained if all(cluster_size(n) >= 3 for n in ded[p][1]))
    summary = {
        "Sample": a.sample,
        "Titration": a.titration,
        "Accession": a.accession,
        "GainedPositions": len(gained),
        "GainedIntervals": intervals(gained) or "-",
        "LostPositions": len(lost),
        "Gained_DepthCap": causes.count("depth_cap"),
        "Gained_BaseQualityFilter": causes.count("base_quality_filter"),
        "Gained_NoPreDedupRead": causes.count("no_pre_dedup_read"),
        "Gained_OnlyClusterGe3": only_ge3,
        "CoveringReads": len(cov),
        "CoveringReads_ClusterGe3": sum(1 for r in cov if r["cluster_size"] >= 3),
        "CoveringReads_Cluster2": sum(1 for r in cov if r["cluster_size"] == 2),
        "CoveringReads_Unclustered": sum(1 for r in cov if r["cluster_size"] == 1),
        "CoveringReads_MedianMAPQ": med([r["mapq"] for r in cov]),
        "AllReads_MedianMAPQ": med([r["mapq"] for r in allr]),
        "CoveringReads_MedianSoftclipFrac": med([r["softclip_frac"] for r in cov]),
        "AllReads_MedianSoftclipFrac": med([r["softclip_frac"] for r in allr]),
        "AllReads_ClusterGe3_MedianSoftclipFrac":
            med([r["softclip_frac"] for r in allr if r["cluster_size"] >= 3]),
    }
    with open(f"{a.outprefix}_summary.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(summary.keys())
        w.writerow(summary.values())


if __name__ == "__main__":
    main()
