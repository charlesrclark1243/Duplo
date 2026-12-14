#!/usr/bin/env python3
"""B-cubed rescoring of the full held-out datasets (main-text Figure 2, Supplementary Tables S1-S4, S8).

Recomputes, for every method whose grouping is available, the pairwise metrics (as a check against the
published tables) and the B-cubed metrics (score_full_1m.b3_level), per accuracy and scope, at the default
(moderate) setting. Groupings are rebuilt exactly as score_full_1m.py builds them:
  Duplo, Duplo (crop 0)          clusters_json(<dir>/<acc>_clusters.json)
  TLS-BLAT, TLS-BLAT (crop 0)    cc_partition(clusters_json_telsvirus(<dir>/<acc>_clusters.json))
  Coord_full, Coord_removed      clusters_bam(<dir>/<acc>.sorted.bam)   (5' position + strand)
  baselines                      clusters_json(<dir>/<acc>_<tool>_clusters.json)  (Clumpify has none)
Published pairwise values (full_1m/moderate/SCORES.tsv, markdup_hostref/SCORES_hostref.tsv,
degraded_reference scores_exact.tsv) are joined in, with the absolute difference, so a grouping that was
not rebuilt faithfully shows up as a nonzero difference.

  b3_rescore.py --dataset DIR --out TSV [--duplo DIR] [--duplo-crop0 DIR] [--blat DIR] [--blat-crop0 DIR]
                [--hostref DIR] [--removed DIR] [--baselines DIR]
                [--pub-scores TSV] [--pub-hostref TSV] [--pub-removed TSV]
"""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_full_1m import (BASELINE_TOOLS, SCOPES, b3_level, cc_partition, clusters_bam,  # noqa: E402
                           clusters_json, clusters_json_telsvirus, load_truth, pair_level, sizes)

ACCS = ["acc090", "acc095", "acc099"]


def published(path, method, tier=None):
    """{(accuracy, scope): pair_F1} for one method of a published score table."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("method") == method and (tier is None or r.get("tier") == tier) and r.get("pair_F1") not in (None, "NA"):
                out[(r["accuracy"], r["scope"])] = float(r["pair_F1"])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--out", required=True)
    for k in ("duplo", "duplo-crop0", "blat", "blat-crop0", "hostref", "removed", "baselines",
              "pub-scores", "pub-hostref", "pub-removed"):
        ap.add_argument(f"--{k}", default="")
    a = ap.parse_args()

    # method -> (grouping loader per accuracy, published pair_F1 lookup)
    pub = {"Duplo": published(a.pub_scores, "Duplo"), "TLS-BLAT": published(a.pub_scores, "TLS-BLAT"),
           "Coord_full": published(a.pub_hostref, "picard"),
           "Coord_removed": published(a.pub_removed, "Picard", tier="exact")}
    methods = []
    if a.duplo:       methods.append(("Duplo", lambda acc: clusters_json(f"{a.duplo}/{acc}_clusters.json")))
    if a.duplo_crop0: methods.append(("Duplo (crop 0)", lambda acc: clusters_json(f"{a.duplo_crop0}/{acc}_clusters.json")))
    if a.blat:        methods.append(("TLS-BLAT", lambda acc: cc_partition(clusters_json_telsvirus(f"{a.blat}/{acc}_clusters.json") or [])
                                      if os.path.exists(f"{a.blat}/{acc}_clusters.json") else None))
    if a.blat_crop0:  methods.append(("TLS-BLAT (crop 0)", lambda acc: cc_partition(clusters_json_telsvirus(f"{a.blat_crop0}/{acc}_clusters.json") or [])
                                      if os.path.exists(f"{a.blat_crop0}/{acc}_clusters.json") else None))
    if a.hostref:     methods.append(("Coord_full", lambda acc: clusters_bam(f"{a.hostref}/{acc}.sorted.bam")))
    if a.removed:     methods.append(("Coord_removed", lambda acc: clusters_bam(f"{a.removed}/{acc}.sorted.bam")))
    if a.baselines:
        for tool, label in BASELINE_TOOLS:
            if tool == "clumpify":
                continue
            methods.append((label, (lambda t: lambda acc: clusters_json(f"{a.baselines}/{acc}_{t}_clusters.json"))(tool)))
            pub[label] = published(a.pub_scores, label)

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as o:
        o.write("accuracy\tscope\tmethod\tpair_P\tpair_R\tpair_F1\tb3_P\tb3_R\tb3_F1\tpub_pair_F1\tabs_diff\n")
        for acc in ACCS:
            fam, ftype = load_truth(f"{a.dataset}/{acc}/truth.tsv")
            for name, load in methods:
                cl = load(acc)
                if cl is None:
                    print(f"{acc} {name}: no grouping, skipped", file=sys.stderr)
                    continue
                for scope, pred in SCOPES:
                    keep = (lambda p: (lambda r: p(ftype, r)))(pred)
                    size = sizes(fam, keep)
                    pp = pair_level(cl, fam, size, keep)
                    bb = b3_level(cl, fam, size, keep)
                    pv = pub.get(name.replace(" (crop 0)", "") if "crop 0" not in name else "", {}).get((acc, scope))
                    diff = f"{abs(pp[2] - pv):.6f}" if pv is not None else "NA"
                    o.write("\t".join([acc, scope, name] + [f"{v:.6f}" for v in pp + bb]
                                      + [f"{pv:.6f}" if pv is not None else "NA", diff]) + "\n")
                    print(f"{acc} {scope:10s} {name:18s} pair F1 {pp[2]:.4f} (pub {pv if pv is not None else 'NA'})  B3 P/R/F1 {bb[0]:.4f}/{bb[1]:.4f}/{bb[2]:.4f}")
                o.flush()


if __name__ == "__main__":
    main()
