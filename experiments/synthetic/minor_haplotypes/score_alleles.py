#!/usr/bin/env python3
"""Allele-level scoring of one minor-haplotype library: which allele do the output SEQUENCES carry
at the sites where the two haplotypes differ?

score_minor.py follows molecules (which parent each output sequence stands for). A consensus can
still carry the minor allele at some sites and the major at others, so this reads the alleles
directly. Every sequence is aligned to the major haplotype; at each substitution site its aligned
base is called minor, major, other, or deleted. Inputs are BAMs of that alignment:
  input    every read (the coordinate arm's alignment, before marking): the allele share before
           deduplication
  output   Duplo: its deduplicated FASTQ (consensus and unclustered reads) aligned the same way;
           coordinate-based: the reads Picard MarkDuplicates keeps (records without flag 0x400)
Primary alignments only. Truth is the allele share over the molecules (parents) themselves.

Rows appended to --summary (same long format as score_minor.py):
  minor_allele_share   truth (molecules) | input (reads) | output: minor / (minor + major) calls
  minor_sites_supported  share of sites carried in minor form by at least one molecule at which the
                       output's minor-allele calls exceed what sequencing error alone would produce:
                       one-sided exact binomial test against the site's error rate, measured on input
                       reads whose true parent is a MAJOR molecule (Bonferroni over sites, alpha 0.05)
  site_maf_abs_error / site_maf_bias  per-site minor-allele frequency (minor / (minor + major)
                       calls) against the molecules' own, over sites the minor haplotype carries
  minor_sites_any_call the permissive single-observation version of minor_sites_supported, kept for
                       reference only: at high depth errors alone can satisfy it
  mixed_sequences      share of sequences covering two or more sites that carry both alleles; the
                       input row is the baseline from sequencing error alone
  other_allele_calls   share of site calls that are neither haplotype's base, or deleted
"""
import argparse
import math
import os
from collections import Counter, defaultdict

import pysam


def site_calls(bam, snps, keep=lambda r: True):
    """Per primary record: list of (site, call)."""
    pos = sorted(snps)
    out = []
    with pysam.AlignmentFile(bam, "rb") as b:
        for r in b:
            if r.is_unmapped or r.is_secondary or r.is_supplementary or not keep(r):
                continue
            s, e = r.reference_start, r.reference_end
            want = {p for p in pos if s <= p < e}
            if not want:
                out.append((r.query_name, []))
                continue
            q = r.query_sequence
            got = {}
            for qp, rp in r.get_aligned_pairs():
                if rp in want and rp not in got:
                    got[rp] = "del" if qp is None else q[qp].upper()
            calls = []
            for p in want:
                base = got.get(p, "del")
                maj, mnr = snps[p]
                calls.append((p, "minor" if base == mnr else "major" if base == maj else "other"))
            out.append((r.query_name, calls))
    return out


def log_binom_sf(k, n, p):
    """log P(X >= k), X ~ Binomial(n, p), exact."""
    if k <= 0:
        return 0.0
    if p <= 0:
        return -math.inf
    if p >= 1:
        return 0.0
    terms = [math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
             + i * math.log(p) + (n - i) * math.log1p(-p) for i in range(k, n + 1)]
    m = max(terms)
    return m + math.log(sum(math.exp(t - m) for t in terms))


def per_site(seqs):
    """site -> Counter of calls."""
    d = defaultdict(Counter)
    for _, calls in seqs:
        for p, call in calls:
            d[p][call] += 1
    return d


def summarize(recs):
    seqs = [c for _, c in recs]
    c = Counter(call for s in seqs for _, call in s)
    minor_sites = {p for s in seqs for p, call in s if call == "minor"}
    multi = [s for s in seqs if len(s) >= 2]
    mixed = sum(1 for s in multi if {"minor", "major"} <= {call for _, call in s})
    n_calls = sum(c.values())
    share = c["minor"] / (c["minor"] + c["major"]) if c["minor"] + c["major"] else float("nan")
    return share, minor_sites, (mixed / len(multi) if multi else float("nan")), len(multi), \
        ((c["other"]) / n_calls if n_calls else float("nan")), n_calls


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--snps", required=True)
    ap.add_argument("--input-bam", required=True, help="every read aligned to the major haplotype")
    ap.add_argument("--output-bam", required=True)
    ap.add_argument("--partition", choices=("duplo", "coord"), required=True)
    ap.add_argument("--minor", default="var1")
    ap.add_argument("--label", required=True)
    ap.add_argument("--summary", required=True)
    a = ap.parse_args()

    snps = {}
    for ln in list(open(a.snps))[1:]:
        p, maj, mnr = ln.rstrip("\n").split("\t")
        snps[int(p)] = (maj, mnr)

    # Truth: alleles carried by the molecules over their full fragment spans.
    mol = {}
    with open(a.truth) as f:
        hdr = next(f).rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(hdr)}
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            mol.setdefault(c[ix["dup_family"]], (c[ix["seq_id"]], int(c[ix["frag_start"]]), int(c[ix["frag_end"]])))
    t_minor = t_major = 0
    t_sites = set()
    t_site = defaultdict(Counter)                # site -> molecules carrying minor / major
    for hap, s, e in mol.values():
        for p in snps:
            if s <= p < e:
                if hap == a.minor:
                    t_minor += 1; t_sites.add(p); t_site[p]["minor"] += 1
                else:
                    t_major += 1; t_site[p]["major"] += 1
    read_hap = {}
    with open(a.truth) as f:
        next(f)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            read_hap[c[ix["read_id"]]] = c[ix["seq_id"]]

    in_recs = site_calls(a.input_bam, snps)
    inp = summarize(in_recs)
    keep = (lambda r: not r.is_duplicate) if a.partition == "coord" else (lambda r: True)
    out_recs = site_calls(a.output_bam, snps, keep)
    out = summarize(out_recs)

    # Sequencing-error background: minor calls in input reads whose true parent is a major molecule.
    bg = per_site([(n, c) for n, c in in_recs if read_hap.get(n) not in (None, a.minor)])
    tot = Counter()
    for c in bg.values():
        tot.update(c)
    pooled = (tot["minor"] + 0.5) / (sum(tot.values()) + 1)

    def rate(p):
        c = bg.get(p)
        n = sum(c.values()) if c else 0
        return (c["minor"] + 0.5) / (n + 1) if n >= 50 else pooled

    def supported(site_counts):
        alpha = math.log(0.05 / max(1, len(t_sites)))
        hit = 0
        for p in t_sites:
            c = site_counts.get(p, Counter())
            n = sum(c.values())
            if n and log_binom_sf(c["minor"], n, rate(p)) < alpha:
                hit += 1
        return hit

    def maf_error(site_counts):
        errs = []
        for p in t_sites:
            c = site_counts.get(p, Counter())
            if c["minor"] + c["major"] == 0:
                continue
            truth = t_site[p]["minor"] / (t_site[p]["minor"] + t_site[p]["major"])
            errs.append(c["minor"] / (c["minor"] + c["major"]) - truth)
        if not errs:
            return float("nan"), float("nan"), 0
        return sum(abs(e) for e in errs) / len(errs), sum(errs) / len(errs), len(errs)

    in_sites, out_sites = per_site(in_recs), per_site(out_recs)

    new = not os.path.exists(a.summary)
    with open(a.summary, "a") as o:
        if new:
            o.write("divergence\tminor_frac\tacc\tpartition\tmetric\tgroup\tvalue\tn\n")

        def row(metric, group, value, n):
            o.write(f"{a.label}\t{a.partition}\t{metric}\t{group}\t{value:.6g}\t{n}\n")

        row("minor_allele_share", "truth", t_minor / (t_minor + t_major) if t_minor + t_major else float("nan"), t_minor + t_major)
        row("minor_allele_share", "input", inp[0], inp[5])
        row("minor_allele_share", "output", out[0], out[5])
        nt = len(t_sites)
        for grp, sc in (("input", in_sites), ("output", out_sites)):
            row("minor_sites_supported", grp, supported(sc) / nt if nt else float("nan"), nt)
            mae, bias, ns = maf_error(sc)
            row("site_maf_abs_error", grp, mae, ns)
            row("site_maf_bias", grp, bias, ns)
        row("background_minor_call_rate", "input_major_reads", pooled, sum(tot.values()))
        row("minor_sites_any_call", "input", len(inp[1] & t_sites) / nt if nt else float("nan"), nt)
        row("minor_sites_any_call", "output", len(out[1] & t_sites) / nt if nt else float("nan"), nt)
        row("mixed_sequences", "input", inp[2], inp[3])          # baseline: sequencing error alone
        row("mixed_sequences", "output", out[2], out[3])
        row("other_allele_calls", "output", out[4], out[5])
    print(f"{a.label.replace(chr(9), ' ')} {a.partition} alleles: minor share truth "
          f"{t_minor / max(1, t_minor + t_major):.4f} input {inp[0]:.4f} output {out[0]:.4f}; "
          f"minor sites supported {supported(out_sites)}/{nt} (any call {len(out[1] & t_sites)}); "
          f"site MAF error {maf_error(out_sites)[0]:.4f}; background {pooled:.4f}; mixed {out[2]:.3f}")


if __name__ == "__main__":
    main()
