#!/usr/bin/env python3
"""Where do Duplo's pair-level false positives come from?

Every read pair that Duplo places in one cluster but that derives from two different parents is
a false pair. This script classifies each false pair by how the two parents relate, using the
library's own ground truth:

    identical         the two parents have identical sequence: unavoidable for any UMI-free method
    same_ends         same source genome, fragment ends within --end-tol bp at both ends
    overlap           same source genome, overlapping fragments with different ends
    same_genome       same source genome, non-overlapping fragments
    related_genome    different source genomes, parent identity >= --related (ANI matrix)
    unrelated         different source genomes, parent identity < --related
    other_genome      different source genomes, identity unknown (no matrix, or parent not in it)

and reports, per accuracy, stage and scope, how many false pairs fall in each class, alongside the
true pairs, so precision can be reconciled with the benchmark scorer. Pairs are counted exactly as
the scorer counts them: a cluster with n_f reads of parent f and n_g of parent g contributes
n_f * n_g false pairs between them.

Stages: 'presplit' is Duplo's clustering before the endpoint filter, 'final' after it. Comparing
them shows which kinds of false pair the filter removes and which it lets through.

It also reports how concentrated the errors are: the share of all false pairs that sit in the
largest 10 and largest 1% of clusters, since pairs grow quadratically with cluster size.

  diagnose_false_pairs.py --library LIB --duplo-dir DIR [--ani-u8 M.npy --ani-ids M.ids] --tsv out.tsv
"""
import argparse
import gzip
import hashlib
import json
import os
import sys
from collections import Counter, defaultdict

CLASSES = ["identical", "same_ends", "overlap", "same_genome", "related_genome", "unrelated",
           "other_genome"]


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name is not None:
                    yield name, "".join(buf).upper()
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if name is not None:
        yield name, "".join(buf).upper()


def load_truth(path):
    """read -> (founder, ftype)."""
    out = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ri, fi, ti = hdr.index("read_id"), hdr.index("dup_family"), hdr.index("ftype")
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            out[c[ri]] = (c[fi], c[ti])
    return out


def load_founders(path):
    """founder -> (seq_id, start, end)."""
    out = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        fi, si = hdr.index("founder_id"), hdr.index("seq_id")
        a, b = hdr.index("frag_start"), hdr.index("frag_end")
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            out[c[fi]] = (c[si], int(c[a]), int(c[b]))
    return out


def load_clusters(path):
    with open(path) as fh:
        d = json.load(fh)
    return [m for k, m in d.items() if str(k) != "-1" and len(m) >= 2]


class AniLookup:
    """Parent-pair identity from the dense uint8 matrix, read one row at a time (memory-mapped)."""

    def __init__(self, npy, ids):
        import numpy as np
        self.np = np
        self.M = np.load(npy, mmap_mode="r")
        self.idx = {ln.strip(): i for i, ln in enumerate(open(ids))}
        self.cache_row, self.row = None, None

    def get(self, f, g):
        i, j = self.idx.get(f), self.idx.get(g)
        if i is None or j is None:
            return None
        if self.cache_row != i:
            self.row = self.np.asarray(self.M[i])
            self.cache_row = i
        return float(self.row[j]) / 255.0


def classify(f, g, seqhash, founders, ani, end_tol, related):
    if seqhash.get(f) is not None and seqhash.get(f) == seqhash.get(g):
        return "identical"
    sf, sg = founders.get(f), founders.get(g)
    if sf and sg and sf[0] == sg[0]:
        if abs(sf[1] - sg[1]) <= end_tol and abs(sf[2] - sg[2]) <= end_tol:
            return "same_ends"
        if sf[1] < sg[2] and sg[1] < sf[2]:
            return "overlap"
        return "same_genome"
    if ani is None:
        return "other_genome"
    v = ani.get(f, g)
    if v is None:
        return "other_genome"
    return "related_genome" if v >= related else "unrelated"


def analyse(clusters, truth, scope, seqhash, founders, ani, end_tol, related):
    keep = {"viral": lambda t: t == "TELSEQ", "background": lambda t: t == "BG",
            "overall": lambda t: True}[scope]
    fp = Counter()
    tp = 0
    per_cluster_fp = []
    # Group each cluster's founder pairs by the first founder, so the ANI matrix row is read once.
    pairs_by_f = defaultdict(list)
    for m in clusters:
        counts = Counter(truth[r][0] for r in m if r in truth and keep(truth[r][1]))
        fams = sorted(counts)
        tp += sum(n * (n - 1) // 2 for n in counts.values())
        cfp = 0
        for a in range(len(fams)):
            for b in range(a + 1, len(fams)):
                w = counts[fams[a]] * counts[fams[b]]
                pairs_by_f[fams[a]].append((fams[b], w))
                cfp += w
        per_cluster_fp.append(cfp)
    for f in sorted(pairs_by_f):
        for g, w in pairs_by_f[f]:
            fp[classify(f, g, seqhash, founders, ani, end_tol, related)] += w
    total_fp = sum(fp.values())
    per_cluster_fp.sort(reverse=True)
    top10 = sum(per_cluster_fp[:10])
    top1pct = sum(per_cluster_fp[:max(1, len(per_cluster_fp) // 100)])
    return tp, fp, total_fp, top10, top1pct, len(clusters), max((len(m) for m in clusters), default=0)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--library", required=True,
                    help="library dir with founders.fa, founders.tsv and acc0*/truth.tsv")
    ap.add_argument("--duplo-dir", required=True,
                    help="Duplo output dir with {acc}_clusters.json and {acc}_presplit_clusters.json")
    ap.add_argument("--accs", default="acc090,acc095,acc099")
    ap.add_argument("--ani-u8", help="dense uint8 parent-ANI matrix (.npy); optional")
    ap.add_argument("--ani-ids", help="its row ids (.ids); required with --ani-u8")
    ap.add_argument("--end-tol", type=int, default=25,
                    help="max end offset (bp) for 'same_ends' (default 25, as make_obs_family.py)")
    ap.add_argument("--related", type=float, default=0.90,
                    help="parent identity separating related from unrelated genomes (default 0.90)")
    ap.add_argument("--tsv", required=True)
    a = ap.parse_args()

    seqhash = {f: hashlib.blake2b(s.encode(), digest_size=16).digest()
               for f, s in read_fasta(os.path.join(a.library, "founders.fa"))}
    founders = load_founders(os.path.join(a.library, "founders.tsv"))
    ani = AniLookup(a.ani_u8, a.ani_ids) if a.ani_u8 else None
    if ani is None:
        print("no ANI matrix: different-genome false pairs are reported as other_genome",
              file=sys.stderr)

    rows = []
    for acc in a.accs.split(","):
        truth = load_truth(os.path.join(a.library, acc, "truth.tsv"))
        for stage, fname in (("presplit", f"{acc}_presplit_clusters.json"),
                             ("final", f"{acc}_clusters.json")):
            path = os.path.join(a.duplo_dir, fname)
            if not os.path.exists(path):
                print(f"WARNING: {path} missing, {acc} {stage} skipped", file=sys.stderr)
                continue
            clusters = load_clusters(path)
            for scope in ("viral", "background", "overall"):
                tp, fp, tot, top10, top1, ncl, mx = analyse(
                    clusters, truth, scope, seqhash, founders, ani, a.end_tol, a.related)
                prec = tp / (tp + tot) if tp + tot else float("nan")
                rows.append([acc, stage, scope, ncl, mx, tp, tot, prec, top10 / tot if tot else 0.0,
                             top1 / tot if tot else 0.0] + [fp[c] for c in CLASSES]
                            + [fp[c] / tot if tot else 0.0 for c in CLASSES])
                print(f"{acc} {stage:8} {scope:10} pair_P={prec:.3f}  false pairs: "
                      + "  ".join(f"{c}={fp[c] / tot:.1%}" for c in CLASSES if tot)
                      + f"  | top-10 clusters hold {top10 / tot if tot else 0:.1%}",
                      file=sys.stderr)

    hdr = (["accuracy", "stage", "scope", "n_clusters", "max_cluster", "true_pairs", "false_pairs",
            "pair_precision", "fp_share_top10_clusters", "fp_share_top1pct_clusters"]
           + [f"fp_{c}" for c in CLASSES] + [f"frac_{c}" for c in CLASSES])
    with open(a.tsv, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join(f"{x:.6f}" if isinstance(x, float) else str(x) for x in r) + "\n")
    print(f"wrote {a.tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
