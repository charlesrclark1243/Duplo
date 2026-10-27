#!/usr/bin/env python3
"""Haplotype stability across a dilution series on the fixed reference MN073106.1.

Every dilution of one serum sample carries the same virus population, so a method that reconstructs
it reliably should report the same variable sites and haplotypes at every point. For each arm (e.g.
duplo, picard_sub) and each replicate, every dilution point is compared with the replicate's most
concentrated point (bc01):

  sites      RVHaplo's variable (SNV) sites: count, and Jaccard overlap with bc01's sites
  haps       number of haplotypes reported
  match      abundance-weighted identity of each haplotype to its best-matching bc01 haplotype
             (minimap2 -x asm20, identity = matches / alignment length over the best hit), and the
             abundance-weighted share of haplotype bases covered by that hit
  abundance  total variation distance between bc01's haplotype abundances and this point's, after
             each haplotype's abundance is given to its best-matching bc01 haplotype (a hit of at least
             --min-identity identity); abundance without such a hit counts as unmatched (0 = same
             profile, 1 = disjoint)

Writes one row per arm x replicate x point that has an output directory, with its run status: ok,
failed (RVHaplo ran but returned no haplotype; its variable sites are still read), skipped, or
unfinished (no .done marker yet: queued, running, or stopped at the time limit), so a point that has
not finished is never mistaken for one with no haplotypes.
  fixedref_stability.py --dir results/haplotypes_fixedref --arms duplo,picard_sub --out stability.tsv
"""
import argparse
import os
import re
import subprocess
import tempfile


def read_haps(path):
    haps, name, seq = [], None, []
    if not os.path.exists(path):
        return haps
    for ln in open(path):
        if ln.startswith(">"):
            if name:
                haps.append((name, "".join(seq)))
            name, seq = ln[1:].strip(), []
        else:
            seq.append(ln.strip())
    if name:
        haps.append((name, "".join(seq)))
    out = []
    for n, s in haps:
        m = re.search(r"abundance_([0-9.eE-]+)", n)
        out.append((n.split()[0], s, float(m.group(1)) if m else 0.0))
    return out


def read_sites(path):
    return set(map(int, open(path).read().split())) if os.path.exists(path) else set()


def best_hits(query, target):
    """minimap2 asm20 PAF of query haplotypes against target haplotypes -> best hit per query."""
    with tempfile.TemporaryDirectory() as td:
        q, t = os.path.join(td, "q.fa"), os.path.join(td, "t.fa")
        open(q, "w").write("".join(f">{n}\n{s}\n" for n, s, _ in query))
        open(t, "w").write("".join(f">{n}\n{s}\n" for n, s, _ in target))
        paf = subprocess.run(["minimap2", "-x", "asm20", "-c", "--secondary=no", t, q],
                             capture_output=True, text=True, check=True).stdout
    best = {}
    for ln in paf.splitlines():
        c = ln.split("\t")
        qn, qlen, qs, qe, matches, alen = c[0], int(c[1]), int(c[2]), int(c[3]), int(c[9]), int(c[10])
        if qn not in best or alen > best[qn][2]:
            best[qn] = (matches / alen, (qe - qs) / qlen, alen, c[5])
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--arms", default="duplo,picard_sub")
    ap.add_argument("--ref", default="MN073106.1")
    ap.add_argument("--min-identity", type=float, default=0.99)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for arm in a.arms.split(","):
        for rep in ("apr03", "apr07", "apr15"):
            run = lambda bc: os.path.join(a.dir, f"{arm}_{rep}_{bc}", "runs", a.ref)
            ref_haps, ref_sites = read_haps(os.path.join(run("bc01"), "rvhaplo_haplotypes.fasta")), \
                read_sites(os.path.join(run("bc01"), "rvhaplo_snv.txt"))
            for i in range(1, 10):
                bc = f"bc{i:02d}"
                d = run(bc)
                if not os.path.isdir(os.path.dirname(os.path.dirname(d))):
                    continue
                st = os.path.join(os.path.dirname(d), f"{a.ref}.status")
                status = (open(st).read().split() or ["?"])[0] if os.path.exists(d + ".done") and os.path.exists(st) \
                    else "unfinished"
                haps, sites = read_haps(os.path.join(d, "rvhaplo_haplotypes.fasta")), read_sites(os.path.join(d, "rvhaplo_snv.txt"))
                union = sites | ref_sites
                jac = len(sites & ref_sites) / len(union) if union else float("nan")
                ident = cov = tvd = float("nan")
                if bc != "bc01" and haps and ref_haps:
                    hits = best_hits(haps, ref_haps)
                    w = sum(ab for _, _, ab in haps) or 1.0
                    ident = sum(ab * hits.get(n, (0.0, 0.0, 0, None))[0] for n, _, ab in haps) / w
                    cov = sum(ab * hits.get(n, (0.0, 0.0, 0, None))[1] for n, _, ab in haps) / w
                    wr = sum(ab for _, _, ab in ref_haps) or 1.0
                    prof = {n: 0.0 for n, _, _ in ref_haps}
                    unmatched = 0.0
                    for n, _, ab in haps:
                        h = hits.get(n)
                        if h and h[0] >= a.min_identity:
                            prof[h[3]] += ab / w
                        else:
                            unmatched += ab / w
                    tvd = 0.5 * (sum(abs(prof[n] - ab / wr) for n, _, ab in ref_haps) + unmatched)
                elif bc != "bc01" and ref_haps:
                    tvd = 1.0
                rows.append((arm, rep, bc, len(haps), len(sites), jac, ident, cov, tvd, status))
    with open(a.out, "w") as o:
        o.write("arm\treplicate\tdilution\thaplotypes\tsnv_sites\tsites_jaccard_vs_bc01\t"
                "hap_identity_vs_bc01\thap_covered_vs_bc01\tabundance_tvd_vs_bc01\tstatus\n")
        for r in rows:
            o.write("\t".join(map(str, r[:5])) + "".join(f"\t{x:.4f}" for x in r[5:9]) + f"\t{r[9]}\n")
    print(f"wrote {len(rows)} rows -> {a.out}")


if __name__ == "__main__":
    main()
