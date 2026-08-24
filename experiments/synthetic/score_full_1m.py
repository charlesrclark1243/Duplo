#!/usr/bin/env python3
"""Score the full-1M dedup benchmark for all four tools: Duplo, Picard, samtools, TLS-BLAT.

Reports pair-level and read-level precision/recall/F1, broken out by scope:
  - viral       : on-target reads (truth ftype == TELSEQ)
  - background  : off-target reads (truth ftype == BG; mostly host carryover)
  - overall     : viral + background together (the realistic full-sample metric)

Ground truth: truth.tsv column `dup_family` (reads sharing a founder are true PCR duplicates).

Method cluster sources:
  - Picard / samtools : coordinate position-groups reconstructed from the sorted BAM
                        (both tools mark duplicates by 5' coordinate on single-end reads).
                        read-level "marked" set comes from each tool's flagged (0x400) read IDs.
  - Duplo/ TLS-BLAT   : {sample}_clusters.json produced by each pipeline.
                        BLAT's output is NOT a partition (a read appears in many per-read
                        duplicate lists), so its clusters are collapsed to connected
                        components before scoring; otherwise pair-level double-counts (recall > 1).
"""
import os, json, argparse
from math import comb
from collections import Counter, defaultdict


def load_truth(p):
    fam, ftype = {}, {}
    with open(p) as f:
        next(f)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            fam[c[0]] = c[3]      # dup_family
            ftype[c[0]] = c[4]    # TELSEQ (viral on-target) | BG (background/host)
    return fam, ftype


def sizes(fam, keep):
    s = Counter()
    for r, fo in fam.items():
        if keep(r):
            s[fo] += 1
    return s


def read_level(marked, fam, size, keep):
    """Family-capped read-level: a family of size k contributes at most k-1 duplicates."""
    N = sum(size.values()); F = len(size); td = N - F
    per = Counter()
    for r in marked:
        fo = fam.get(r)
        if fo and keep(r):
            per[fo] += 1
    TP = sum(min(per[f], size[f] - 1) for f in per)
    FP = sum(max(0, per[f] - (size[f] - 1)) for f in per)
    FN = td - TP
    P = TP / (TP + FP) if TP + FP else 1.0
    R = TP / (TP + FN) if TP + FN else 0.0
    return P, R, (2 * TP / (2 * TP + FP + FN) if 2 * TP + FP + FN else 0.0)


def pair_level(clusters, fam, size, keep):
    """Rand-style pair-level over co-clustered read pairs (scope-restricted)."""
    sf = sum(comb(s, 2) for s in size.values()); sc = TP = 0
    for m in clusters:
        mv = [x for x in m if x in fam and keep(x)]
        if len(mv) < 2:
            continue
        sc += comb(len(mv), 2)
        cf = Counter(fam[x] for x in mv)
        TP += sum(comb(n, 2) for n in cf.values())
    FP = sc - TP; FN = sf - TP
    P = TP / (TP + FP) if TP + FP else 1.0
    R = TP / (TP + FN) if TP + FN else 0.0
    return P, R, (2 * TP / (2 * TP + FP + FN) if 2 * TP + FP + FN else 0.0)


def clusters_json(p):
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    return [m for c, m in d.items() if str(c) != "-1" and len(m) >= 2]


def clusters_bam(p):
    import pysam
    if not os.path.exists(p):
        return None
    g = defaultdict(list)
    with pysam.AlignmentFile(p, "rb") as b:
        for r in b:
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            cig = r.cigartuples
            if r.is_reverse:
                pos = r.reference_end
                if cig and cig[-1][0] in (4, 5):
                    pos += cig[-1][1]
                k = (r.reference_id, pos, "-")
            else:
                pos = r.reference_start
                if cig and cig[0][0] in (4, 5):
                    pos -= cig[0][1]
                k = (r.reference_id, pos, "+")
            g[k].append(r.query_name)
    return [m for m in g.values() if len(m) >= 2]


def cc_partition(clusters):
    """Collapse overlapping cluster lists into connected components (a proper partition)."""
    parent = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for m in clusters:
        if not m:
            continue
        r0 = find(m[0])
        for x in m[1:]:
            parent[find(x)] = r0
    comp = defaultdict(list)
    for x in parent:
        comp[find(x)].append(x)
    return [v for v in comp.values() if len(v) >= 2]


def marked_from_clusters(cl):
    return {r for m in cl for r in m[1:]}


def marked_txt(p):
    return {ln.strip() for ln in open(p)} if os.path.exists(p) else None


# (file-prefix, display label) for the third-party deduplicators, in table order.
BASELINE_TOOLS = [
    ("fastx",     "FASTX"),
    ("fastuniq",  "FastUniq"),
    ("cdhitdup",  "CD-HIT-DUP"),
    ("seqkit",    "seqkit"),
    ("clumpify",  "Clumpify"),
    ("triededup", "TrieDedup"),
    ("dupaway",   "dupaway"),
]

SCOPES = [
    ("viral",      lambda ft, r: ft.get(r) == "TELSEQ"),
    ("background", lambda ft, r: ft.get(r) == "BG"),
    ("overall",    lambda ft, r: r in ft),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True, help="RAmpSim dataset dir with acc0{90,95,99}/truth.tsv")
    ap.add_argument("--markdup-dir", required=True, help="holds {acc}.sorted.bam + {acc}.{picard,smdup}_dups.txt")
    ap.add_argument("--duplo-dir", required=True, help="holds {acc}_clusters.json from Duplo")
    ap.add_argument("--blat-dir", default="", help="holds {acc}_clusters.json from TLS-BLAT (optional)")
    ap.add_argument("--baselines-dir", default="",
                    help="holds {acc}_{tool}_dups.txt (+ optional _clusters.json) for the "
                         "third-party deduplicators (optional)")
    ap.add_argument("--tsv", default="", help="also write the table here as TSV")
    ap.add_argument("--accs", nargs="+", default=["acc090", "acc095", "acc099"])
    args = ap.parse_args()

    base = args.markdup_dir
    d2c = args.duplo_dir
    blat = args.blat_dir

    rows = []
    for acc in args.accs:
        fam, ftype = load_truth(f"{args.dataset}/{acc}/truth.tsv")
        cbam = clusters_bam(f"{base}/{acc}.sorted.bam")
        cd2c = clusters_json(f"{d2c}/{acc}_clusters.json")
        cblat = clusters_json(f"{blat}/{acc}_clusters.json") if blat else None
        if cblat is not None:
            cblat = cc_partition(cblat)
        methods = {
            "picard":   (cbam, marked_txt(f"{base}/{acc}.picard_dups.txt")),
            "samtools": (cbam, marked_txt(f"{base}/{acc}.smdup_dups.txt")),
            "Duplo":    (cd2c, marked_from_clusters(cd2c) if cd2c is not None else None),
            "TLS-BLAT": (cblat, marked_from_clusters(cblat) if cblat is not None else None),
        }
        # Third-party baselines. Each contributes a dups.txt (removed read IDs) and, when its
        # partition could be established, a clusters.json. A tool with dups.txt but no
        # clusters.json is scored read-level only -- see baselines/adapters.py, which refuses to
        # invent a partition it could not verify against the tool's own removals.
        if args.baselines_dir:
            for tool, label in BASELINE_TOOLS:
                dups = marked_txt(f"{args.baselines_dir}/{acc}_{tool}_dups.txt")
                if dups is None:
                    continue
                cl = clusters_json(f"{args.baselines_dir}/{acc}_{tool}_clusters.json")
                methods[label] = (cl, dups)
        for scope, pred in SCOPES:
            keep = (lambda p: (lambda r: pred(ftype, r)))(pred)
            size = sizes(fam, keep)
            for meth, (cl, marked) in methods.items():
                # Pair- and read-level are reported independently: a tool whose partition could
                # not be established still has a valid removal set, so it is scored read-level
                # with pair-level left n/a rather than dropped from the table entirely.
                if cl is None and marked is None:
                    rows.append((acc, scope, meth, None, None)); continue
                pl = pair_level(cl, fam, size, keep) if cl is not None else None
                rl = read_level(marked, fam, size, keep) if marked is not None else None
                rows.append((acc, scope, meth, pl, rl))

    if args.tsv:
        with open(args.tsv, "w") as fh:
            fh.write("accuracy\tscope\tmethod\tpair_P\tpair_R\tpair_F1\tread_P\tread_R\tread_F1\n")
            for acc, scope, meth, pl, rl in rows:
                p = "NA\tNA\tNA" if pl is None else f"{pl[0]:.4f}\t{pl[1]:.4f}\t{pl[2]:.4f}"
                r = "NA\tNA\tNA" if rl is None else f"{rl[0]:.4f}\t{rl[1]:.4f}\t{rl[2]:.4f}"
                fh.write(f"{acc}\t{scope}\t{meth}\t{p}\t{r}\n")

    print_table(rows, args.accs)


def print_table(rows, accs):
    """One block per accuracy x scope; methods as rows, pair- and read-level side by side."""
    W = 82
    print()
    print("=" * W)
    print("FULL 1M-READ SYNTHETIC BENCHMARK".center(W))
    print("Duplo vs 10 deduplicators".center(W))
    print("=" * W)
    for acc in accs:
        for scope in [s for s, _ in SCOPES]:
            sel = [r for r in rows if r[0] == acc and r[1] == scope]
            if not sel:
                continue
            print(f"\n{acc}  |  scope: {scope}")
            print(f"  {'method':14} {'':2}{'--------- PAIR ---------':>24}  {'--------- READ ---------':>24}")
            print(f"  {'':14} {'':2}{'P':>7} {'R':>7} {'F1':>7}  {'P':>7} {'R':>7} {'F1':>7}")
            print("  " + "-" * (W - 4))
            # best F1 per level gets a marker so the winner is readable at a glance
            best_p = max((r[3][2] for r in sel if r[3]), default=None)
            best_r = max((r[4][2] for r in sel if r[4]), default=None)
            for _, _, meth, pl, rl in sel:
                if pl is None:
                    pc = f"{'n/a':>7} {'n/a':>7} {'n/a':>7}"
                else:
                    mp = "*" if best_p is not None and pl[2] == best_p else " "
                    pc = f"{pl[0]:7.3f} {pl[1]:7.3f} {pl[2]:6.3f}{mp}"
                if rl is None:
                    rc = f"{'n/a':>7} {'n/a':>7} {'n/a':>7}"
                else:
                    mr = "*" if best_r is not None and rl[2] == best_r else " "
                    rc = f"{rl[0]:7.3f} {rl[1]:7.3f} {rl[2]:6.3f}{mr}"
                print(f"  {meth:14} {'':2}{pc} {rc}")
    print("\n" + "=" * W)
    print("* = best F1 in that block.  pair = Rand-style over co-clustered read pairs;")
    print("  read = family-capped (a family of size k contributes at most k-1 duplicates).")
    print("=" * W)


if __name__ == "__main__":
    main()
