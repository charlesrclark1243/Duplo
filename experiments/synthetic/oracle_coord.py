#!/usr/bin/env python3
"""Oracle coordinate-based deduplication on the held-out synthetic libraries.

A coordinate-based marker (Picard MarkDuplicates, SAMtools markdup, FastDup) groups single-end
reads by reference, clipping-adjusted 5' position, and strand in its alignment. Here the
alignment is replaced by the truth: every read is placed at its true source accession and
fragment coordinates. Every synthetic read is on the forward strand of its fragment, and every
fragment is a forward substring of its source (checked on the PBSIM3 MAF and refs_combined.fa),
so the 5' key is (source, fragment start). This removes every alignment error and every
unaligned read, and isolates what the single-end grouping rule itself costs. A second criterion
also requires the fragment end to agree (source, start, end): an upper bound for a
coordinate-based marker that compares both ends.

Scored exactly as the main benchmark (score_full_1m.py): family-capped read level and pair level,
over on-target (viral), off-target (host), and all reads.

  oracle_coord.py --libs s2026,s2027,s2028 --out results/oracle_coord/oracle_scores.tsv
"""
import argparse
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_full_1m import SCOPES, pair_level, read_level, sizes  # noqa: E402

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.environ.get("DATA_DIR", os.path.join(os.path.dirname(REPO), "data"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--libs", default="s2026,s2027,s2028")
    ap.add_argument("--accs", default="acc090,acc095,acc099")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as o:
        o.write("lib\tacc\tcriterion\tscope\tread_P\tread_R\tread_F1\tpair_P\tpair_R\tpair_F1\n")
        for lib in a.libs.split(","):
            for acc in a.accs.split(","):
                fam, ftype = {}, {}
                g5, g53 = defaultdict(list), defaultdict(list)
                with open(f"{DATA}/Synth_heldout_{lib}/{acc}/truth.tsv") as f:
                    next(f)
                    for ln in f:
                        c = ln.rstrip("\n").split("\t")
                        r = c[0]
                        fam[r], ftype[r] = c[3], c[4]
                        g5[(c[5], c[8])].append(r)
                        g53[(c[5], c[8], c[9])].append(r)
                for crit, groups in (("oracle_5prime", g5), ("oracle_both_ends", g53)):
                    clusters = [m for m in groups.values() if len(m) >= 2]
                    marked = {r for m in clusters for r in m[1:]}
                    for scope, keep in SCOPES:
                        k = (lambda kp: (lambda r: kp(ftype, r)))(keep)
                        size = sizes(fam, k)
                        rl = read_level(marked, fam, size, k)
                        pl = pair_level(clusters, fam, size, k)
                        o.write("\t".join([lib, acc, crit, scope] + [f"{x:.4f}" for x in rl + pl]) + "\n")
                        o.flush()
                print(f"{lib} {acc} done", flush=True)


if __name__ == "__main__":
    main()
