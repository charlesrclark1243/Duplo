#!/usr/bin/env python3
"""Duplicate classification (dup_class_level in score_full_1m.py) for every method of the main
comparison on one held-out dataset, from the groups each method's existing output defines.

A read is a duplicate if its DNA fragment produced two or more reads; a method calls it one if it
places the read in a group of two or more (no read is set aside as the one retained). Methods and
the groups used, all as in the published scoring (score_full_1m.py):
  Duplo, TLS-BLAT          {acc}_clusters.json (crop 0; TLS-BLAT with each kept read added to its list,
                           clusters_json_telsvirus, then collapsed to connected components)
  pbmarkdup, FASTX, CD-HIT-DUP, seqkit, TrieDedup, dupaway
                           {acc}_{tool}_clusters.json of the baselines adapter
  picard, samtools, FastDup  position groups of {acc}.sorted.bam (reference, clip-adjusted 5'
                           position, strand), one shared partition
Clumpify reports no groups and is not scored. Pairwise P/R/F1 are recomputed from the same groups
and written alongside, so a run can be checked against the published pair_F1.

  score_dup_class.py --dataset DIR --duplo-dir D --blat-dir B --baselines-dir BL --bam-dir M \
      [--accs acc090 acc095 acc099] --tsv out.tsv
Any of --duplo-dir/--blat-dir/--baselines-dir/--bam-dir may be omitted to skip those methods.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_full_1m import (SCOPES, cc_partition, clusters_bam, clusters_json, clusters_json_telsvirus,  # noqa: E402
                           dup_class_level, load_truth, pair_level, sizes)

BASELINES = [("pbmarkdup", "pbmarkdup"), ("fastx", "FASTX"), ("cdhitdup", "CD-HIT-DUP"),
             ("seqkit", "seqkit"), ("triededup", "TrieDedup"), ("dupaway", "dupaway")]
MARKERS = ["picard", "samtools", "FastDup"]


def fmt(x):
    return "NA" if x is None or x != x else f"{x:.6f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--duplo-dir", default="")
    ap.add_argument("--blat-dir", default="")
    ap.add_argument("--baselines-dir", default="")
    ap.add_argument("--bam-dir", default="", help="holds {acc}.sorted.bam (reference-based methods)")
    ap.add_argument("--accs", nargs="+", default=["acc090", "acc095", "acc099"])
    ap.add_argument("--tsv", required=True)
    a = ap.parse_args()
    rows = []
    for acc in a.accs:
        fam, ftype = load_truth(f"{a.dataset}/{acc}/truth.tsv")
        methods = {}
        if a.duplo_dir:
            methods["Duplo"] = clusters_json(f"{a.duplo_dir}/{acc}_clusters.json")
        if a.blat_dir:
            c = clusters_json_telsvirus(f"{a.blat_dir}/{acc}_clusters.json")
            methods["TLS-BLAT"] = cc_partition(c) if c is not None else None
        if a.baselines_dir:
            for tool, label in BASELINES:
                methods[label] = clusters_json(f"{a.baselines_dir}/{acc}_{tool}_clusters.json")
        if a.bam_dir:
            cb = clusters_bam(f"{a.bam_dir}/{acc}.sorted.bam")
            for m in MARKERS:
                methods[m] = cb
        for scope, pred in SCOPES:
            keep = (lambda p: (lambda r: p(ftype, r)))(pred)
            size = sizes(fam, keep)
            for meth, cl in methods.items():
                if cl is None:
                    rows.append([acc, scope, meth] + ["NA"] * 6)
                    print(f"{acc} {meth}: no groups found", file=sys.stderr)
                    continue
                pl = pair_level(cl, fam, size, keep)
                dl = dup_class_level(cl, fam, size, keep)
                rows.append([acc, scope, meth] + [fmt(x) for x in pl + dl])
        print(f"{acc} done", file=sys.stderr)
    os.makedirs(os.path.dirname(os.path.abspath(a.tsv)), exist_ok=True)
    with open(a.tsv, "w") as f:
        f.write("accuracy\tscope\tmethod\tpair_P\tpair_R\tpair_F1\tdup_P\tdup_R\tdup_F1\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    print(f"wrote {a.tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
