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
    # Precision is undefined when nothing is called (TP+FP == 0): NaN, not 1.0, so a tool that
    # removed nothing never shows as perfectly precise. F1 is still 0 whenever duplicates exist.
    N = sum(size.values()); F = len(size); td = N - F
    per = Counter()
    for r in marked:
        fo = fam.get(r)
        if fo and keep(r):
            per[fo] += 1
    TP = sum(min(per[f], size[f] - 1) for f in per)
    FP = sum(max(0, per[f] - (size[f] - 1)) for f in per)
    FN = td - TP
    P = TP / (TP + FP) if TP + FP else float("nan")
    R = TP / (TP + FN) if TP + FN else 0.0
    return P, R, (2 * TP / (2 * TP + FP + FN) if 2 * TP + FP + FN else 0.0)


def pair_level(clusters, fam, size, keep):
    """Rand-style pair-level over co-clustered read pairs (scope-restricted)."""
    # Precision is undefined when nothing is called (TP+FP == 0): NaN, not 1.0, so a tool that
    # removed nothing never shows as perfectly precise. F1 is still 0 whenever duplicates exist.
    sf = sum(comb(s, 2) for s in size.values()); sc = TP = 0
    for m in clusters:
        mv = [x for x in m if x in fam and keep(x)]
        if len(mv) < 2:
            continue
        sc += comb(len(mv), 2)
        cf = Counter(fam[x] for x in mv)
        TP += sum(comb(n, 2) for n in cf.values())
    FP = sc - TP; FN = sf - TP
    P = TP / (TP + FP) if TP + FP else float("nan")
    R = TP / (TP + FN) if TP + FN else 0.0
    return P, R, (2 * TP / (2 * TP + FP + FN) if 2 * TP + FP + FN else 0.0)


def dup_class_level(clusters, fam, size, keep):
    """Duplicate classification over reads (added 2026-12-01, user's definition).

    For each in-scope read: is it a duplicate (its DNA fragment produced two or more in-scope
    reads), and did the method call it one (place it in an output group of two or more reads)?
    No read is set aside as the one to retain: every member of a true duplicate set is a positive,
    and every member of a predicted group, its representative or consensus included, is a call.
    A group's size is its full size, so a read grouped only with out-of-scope reads is still called.
    Merging the reads of two duplicate sets costs nothing here; the pairwise metrics measure that.
    """
    called = set()
    for m in clusters or []:
        if len(m) >= 2:
            called.update(x for x in m if x in fam and keep(x))
    pos = {r for r in fam if keep(r) and size[fam[r]] >= 2}
    TP = len(called & pos); FP = len(called - pos); FN = len(pos - called)
    P = TP / (TP + FP) if TP + FP else float("nan")
    R = TP / (TP + FN) if TP + FN else 0.0
    return P, R, (2 * TP / (2 * TP + FP + FN) if 2 * TP + FP + FN else 0.0)


def b3_level(clusters, fam, size, keep):
    """B-cubed (Bagga & Baldwin 1998) precision, recall, F1 over reads (added 2026-11-17).

    Every read with a truth label is an item; a read in no output group is its own singleton group.
    Per read: precision = share of its group with its source read (family); recall = share of its
    family in its group. Averaged over reads, so a group of n reads weighs n, not n^2 as in pair_level.
    """
    N = sum(size.values()); Ps = Rs = 0.0; seen = set()
    for m in clusters or []:
        mv = [x for x in m if x in fam and keep(x) and x not in seen]
        if not mv:
            continue
        seen.update(mv); L = len(mv)
        for f, n in Counter(fam[x] for x in mv).items():
            Ps += n * n / L; Rs += n * n / size[f]
    for x, f in fam.items():
        if keep(x) and x not in seen:
            Ps += 1.0; Rs += 1.0 / size[f]
    P = Ps / N if N else float("nan"); R = Rs / N if N else 0.0
    return P, R, (2 * P * R / (P + R) if N and P + R else 0.0)


def clusters_json(p):
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    return [m for c, m in d.items() if str(c) != "-1" and len(m) >= 2]


def clusters_json_telsvirus(p):
    """TELSVirus groups. Its clusters.json (blat_clusters_json.patch) is find_dupes()'s dict
    {kept read: [the reads BLAT matched to it]}: the kept read appears only as the key (BLAT self-hits are
    excluded), so it is added to its own list here. clusters_json() reads only the lists, which left every
    kept read out of its group and dropped kept reads with a single match together with that match
    (fixed 2026-12-13; before then TELSVirus was under-scored). Collapse the result with cc_partition()."""
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    return [[k] + list(m) for k, m in d.items() if str(k) != "-1" and m]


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
    ("pbmarkdup", "pbmarkdup"),
    ("fastx",     "FASTX"),
    ("cdhitdup",  "CD-HIT-DUP"),
    ("seqkit",    "seqkit"),
    ("clumpify",  "Clumpify"),
    ("triededup", "TrieDedup"),
    ("dupaway",   "dupaway"),
]

# Coordinate-based markers, all scored off the same sorted BAM (Step 1 of run_full_1m.sh).
# (--exclude name, display label, dups-file infix written by markdup.sh)
MARKDUP_TOOLS = [
    ("picard",   "picard",   "picard"),
    ("samtools", "samtools", "smdup"),
    ("fastdup",  "FastDup",  "fastdup"),
]
MARKDUP_METHODS = [l for _, l, _ in MARKDUP_TOOLS]
# The two clustering pipelines (Steps 2 and 3), each emitting {acc}_clusters.json.
DUPLO_TELSVIRUS_TOOLS = [("duplo", "Duplo"), ("telsvirus", "TLS-BLAT")]
DUPLO_TELSVIRUS_METHODS = [l for _, l in DUPLO_TELSVIRUS_TOOLS]
BASELINE_LABELS = [l for _, l in BASELINE_TOOLS]

# Method groups that can be recomputed on their own and merged back into an existing TSV.
UPDATE_GROUPS = {"markdup": MARKDUP_METHODS, "duplo_telsvirus": DUPLO_TELSVIRUS_METHODS,
                 "baselines": BASELINE_LABELS}

# --exclude name -> display label, for every method in the table.
EXCLUDE_NAMES = dict([(t, l) for t, l, _ in MARKDUP_TOOLS] + DUPLO_TELSVIRUS_TOOLS + BASELINE_TOOLS)

# Row order within each accuracy x scope block, so a merged table reads like a full run.
METHOD_ORDER = MARKDUP_METHODS + DUPLO_TELSVIRUS_METHODS + BASELINE_LABELS

SCOPES = [
    ("viral",      lambda ft, r: ft.get(r) == "TELSEQ"),
    ("background", lambda ft, r: ft.get(r) == "BG"),
    ("overall",    lambda ft, r: r in ft),
]


def rows_from_tsv(path):
    """Read a previously written SCORES.tsv back into the in-memory row form.

    'NA' triples become None, so a method that was pair-level n/a stays n/a rather than being
    resurrected as zeros.
    """
    out = []
    with open(path) as fh:
        next(fh, None)
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) < 9:
                continue
            trio = lambda a, b, d: None if c[a] == "NA" else (float(c[a]), float(c[b]), float(c[d]))
            out.append((c[0], c[1], c[2], trio(3, 4, 5), trio(6, 7, 8)))
    return out


def merge_rows(old_rows, new_rows, recomputed):
    """Replace rows for the recomputed methods, keeping every other method's rows from the file.

    Ordering is rebuilt canonically (accuracy, then scope, then METHOD_ORDER) so the merged file
    and the table read the same as a full run, regardless of the order rows were written in.
    """
    # Drop rows for any method no longer in METHOD_ORDER as well as the ones being replaced.
    # Without that, retiring a tool leaves its rows in the TSV for good: FastUniq was removed
    # from the harness and its stale rows still merged forward, so the table kept reporting a
    # tool that is no longer run.
    retired = sorted({r[2] for r in old_rows if r[2] not in METHOD_ORDER})
    if retired:
        print(f"note: dropping rows for retired method(s): {', '.join(retired)}")
    kept = [r for r in old_rows if r[2] in METHOD_ORDER and r[2] not in recomputed]
    merged = kept + list(new_rows)

    scope_order = [s for s, _ in SCOPES]
    def key(r):
        acc, scope, meth = r[0], r[1], r[2]
        return (acc,
                scope_order.index(scope) if scope in scope_order else len(scope_order),
                METHOD_ORDER.index(meth) if meth in METHOD_ORDER else len(METHOD_ORDER),
                meth)
    merged.sort(key=key)

    # A method neither re-run nor present in the file vanishes from the table silently. That is
    # how FastDup -- a Step 1 method, which --baselines-only skips -- produced no rows at all
    # after it was added. Name anything missing and say which group would populate it.
    present = {r[2] for r in merged}
    missing = [m for m in METHOD_ORDER if m not in present]
    if missing:
        print(f"WARNING: no rows for {', '.join(missing)} -- absent from the TSV and not "
              f"recomputed here.")
        for grp, members in UPDATE_GROUPS.items():
            need = [m for m in missing if m in members]
            if need:
                print(f"         {', '.join(need)}: re-run with --update {grp}")
        other = [m for m in missing if not any(m in v for v in UPDATE_GROUPS.values())]
        if other:
            print(f"         {', '.join(other)}: only produced by a full run.")
    return merged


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
    ap.add_argument("--exclude", default="",
                    help="comma list of tools that were NOT run: " + ", ".join(EXCLUDE_NAMES) +
                         ". They are not loaded, and their existing rows in --tsv are KEPT "
                         "rather than replaced -- skipping a tool must not destroy a result "
                         "already in the file.")
    ap.add_argument("--update", default="",
                    help="comma list of method GROUPS to recompute and merge into an existing "
                         "--tsv: 'markdup' (picard, samtools, FastDup), 'duplo_telsvirus' (Duplo, "
                         "TLS-BLAT) and/or 'baselines'. Rows for every other method are carried "
                         "over from the file untouched, and the printed table is rendered from "
                         "the merged result so it still shows all methods. Requires --tsv to exist.")
    args = ap.parse_args()

    base = args.markdup_dir
    d2c = args.duplo_dir
    blat = args.blat_dir

    # Re-scoring only the baselines must not silently drop the other tools: their rows are read
    # back from the existing TSV rather than recomputed, which also avoids re-reading the
    # multi-GB sorted BAMs that picard/samtools scoring needs.
    update = [g.strip() for g in args.update.split(",") if g.strip()]
    bad = [g for g in update if g not in UPDATE_GROUPS]
    if bad:
        raise SystemExit(f"--update: unknown group(s) {', '.join(bad)}; "
                         f"choose from {', '.join(UPDATE_GROUPS)}")
    if update:
        if not args.tsv or not os.path.exists(args.tsv):
            raise SystemExit("--update needs an existing --tsv to merge into")
        if "baselines" in update and not args.baselines_dir:
            raise SystemExit("--update baselines needs --baselines-dir")
    excluded = {t.strip() for t in args.exclude.split(",") if t.strip()}
    bad = sorted(excluded - set(EXCLUDE_NAMES))
    if bad:
        raise SystemExit(f"--exclude: unknown tool(s) {', '.join(bad)}; "
                         f"choose from {', '.join(EXCLUDE_NAMES)}")
    excluded_labels = {EXCLUDE_NAMES[t] for t in excluded}
    # An excluded tool was not re-run, so it must not be in the replaced set: otherwise the merge
    # drops its old rows and the tool silently disappears from the table.
    recomputed = {m for g in (update or UPDATE_GROUPS) for m in UPDATE_GROUPS[g]} - excluded_labels
    # A selective run with no BLAT output to read (TELSVirus clone missing) must not overwrite
    # BLAT's existing rows with n/a.
    if update and "TLS-BLAT" in recomputed and not blat:
        print("note: no --blat-dir; TLS-BLAT rows carried over, not recomputed")
        recomputed.discard("TLS-BLAT")
    # A full run that excludes tools merges too, so excluding never destroys an existing result.
    merge = bool(update) or bool(excluded_labels and args.tsv and os.path.exists(args.tsv))
    if excluded_labels and merge:
        print(f"note: excluded (existing rows preserved): {', '.join(sorted(excluded_labels))}")

    rows = []
    for acc in args.accs:
        fam, ftype = load_truth(f"{args.dataset}/{acc}/truth.tsv")
        # Build only the methods being recomputed; everything else is carried over from the TSV,
        # which also avoids re-reading the multi-GB sorted BAM when no Step 1 tool is scored.
        methods = {}
        if recomputed & set(MARKDUP_METHODS):
            cbam = clusters_bam(f"{base}/{acc}.sorted.bam")
            # FastDup's own --help states it "Use[s] the same algorithm as picard
            # MarkDuplicates and output[s] identical results", so it shares Picard's
            # pair-level source (coordinate position-groups from the same sorted BAM) and
            # differs only in its own flagged-read set. Its rows are expected to match
            # Picard's; a divergence means one of the two is not behaving as documented.
            for _, label, infix in MARKDUP_TOOLS:
                if label in recomputed:
                    methods[label] = (cbam, marked_txt(f"{base}/{acc}.{infix}_dups.txt"))
        if "Duplo" in recomputed:
            cd2c = clusters_json(f"{d2c}/{acc}_clusters.json")
            methods["Duplo"] = (cd2c, marked_from_clusters(cd2c) if cd2c is not None else None)
        if "TLS-BLAT" in recomputed:
            cblat = clusters_json_telsvirus(f"{blat}/{acc}_clusters.json") if blat else None
            if cblat is not None:
                cblat = cc_partition(cblat)
            methods["TLS-BLAT"] = (cblat, marked_from_clusters(cblat) if cblat is not None else None)
        # Third-party baselines. Each contributes a dups.txt (removed read IDs) and, when its
        # partition could be established, a clusters.json. A tool with dups.txt but no
        # clusters.json is scored read-level only -- see baselines/adapters.py, which refuses to
        # invent a partition it could not verify against the tool's own removals.
        if args.baselines_dir:
            for tool, label in BASELINE_TOOLS:
                if label not in recomputed:
                    continue
                dups = marked_txt(f"{args.baselines_dir}/{acc}_{tool}_dups.txt")
                if dups is None:
                    continue
                # Clumpify is read-level only (a substitution budget, not an exact-sequence
                # partition); ignore any clusters.json an older adapter run left behind.
                cl = (None if tool == "clumpify" else
                      clusters_json(f"{args.baselines_dir}/{acc}_{tool}_clusters.json"))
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

    if merge:
        rows = merge_rows(rows_from_tsv(args.tsv), rows, recomputed)

    # A merging run rewrites the canonical results file IN PLACE, carrying some of its rows
    # over from the copy being replaced. Keep the previous version so a bad merge is recoverable.
    if merge and args.tsv and os.path.exists(args.tsv):
        bak = args.tsv + ".bak"
        with open(args.tsv) as src, open(bak, "w") as dst:
            dst.write(src.read())
        print(f"backed up previous scores -> {bak}")

    if args.tsv:
        with open(args.tsv, "w") as fh:
            fh.write("accuracy\tscope\tmethod\tpair_P\tpair_R\tpair_F1\tread_P\tread_R\tread_F1\n")
            for acc, scope, meth, pl, rl in rows:
                # 6dp, not 4: --update-baselines re-reads the non-recomputed rows from this file
                # and prints them at 3dp, and 4dp storage can round the other way on the way back
                # (0.99949 -> "0.9995" -> prints 1.000 instead of 0.999). 6dp makes the round
                # trip display-stable, so a merged table matches a full run digit for digit.
                p = "NA\tNA\tNA" if pl is None else f"{pl[0]:.6f}\t{pl[1]:.6f}\t{pl[2]:.6f}"
                r = "NA\tNA\tNA" if rl is None else f"{rl[0]:.6f}\t{rl[1]:.6f}\t{rl[2]:.6f}"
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
