#!/usr/bin/env python3
"""
Aggregate metrics across the DNA-fragment similarity subsets (Supplementary Note S2, Figure S2).

Scans the grid (out-root/grid.tsv) and, for each combo x accuracy, scores whatever
tool outputs are present (re-runnable as results land). The level column holds:
  dup   duplicate classification (dup_class_level), reported in the paper
  pair  pairwise classification (Rand-style pair level), reported in the paper
  b3    B-cubed over reads, from the same grouping (not reported in the paper)
  read  family-capped read level, for tools that report only the reads they keep (not reported)
The reference-based methods' groups come from BAM position groups, as in score_full_1m.py.

Outputs sweep_results.tsv: label x y k_sd achieved sim_mean accuracy tool level
                           precision recall f1 setting

With --setting, Duplo/TLS-BLAT are read from that setting's run ids (sweep_<setting>_<label>,
sweep_blat_<setting>_<label>) and Clumpify/CD-HIT-DUP from their <setting>-suffixed files. Tools
with no setting-dependent parameter are scored under moderate only.

  python3 score_gradient.py --out-root .../Synth_sweep --repo . \
      [--blat-results $TELSVIRUS_REPO/results/rampsim_synth] \
      --out sweep_results.tsv
"""
import argparse, os, sys, json, gzip
from math import comb
from collections import Counter, defaultdict

ACCS = ["acc090", "acc095", "acc099"]

# (file-prefix, display label) for the third-party deduplicators. Same set and same labels as
# score_full_1m.py so a tool means the same thing in both figures. The ones whose parameter
# comes from the setting write <acc>_<prefix>_<setting>_* files (run_gradient.sh).
BASELINE_TOOLS = [
    ("pbmarkdup", "pbmarkdup"),
    ("fastx",     "FASTX"),
    ("cdhitdup",  "CD-HIT-DUP"),
    ("seqkit",    "seqkit"),
    ("clumpify",  "Clumpify"),
    ("triededup", "TrieDedup"),
    ("dupaway",   "dupaway"),
]
SETTING_BASELINES = {"clumpify", "cdhitdup", "dupaway"}
# Scored read-level only, whatever files exist. Clumpify's criterion is a substitution budget, so
# an exact-sequence partition is not its partition; older adapter runs still wrote one whenever
# the removals happened to match (always at subs=0, only for empty removals otherwise), which
# gave pair rows for some settings/accuracies and not others.
READ_LEVEL_ONLY = {"clumpify"}

# Coordinate markers, each scored against every reference condition it was run under:
# (display suffix, BAM/dups infix). "" is the original viral-panel-only alignment; ".hostref"
# is viral panel + Sus scrofa host (run_markdup_hostref.sh), reported as separate tools.
MARKDUP_REFS = [("", ""), (" (viral+host)", ".hostref")]


def load_truth(p):
    fam, size = {}, Counter()
    with open(p) as f:
        next(f)
        for ln in f:
            c = ln.split("\t"); fam[c[0]] = c[3]; size[c[3]] += 1
    return fam, size


def marked_txt(p):
    return {ln.strip() for ln in open(p) if ln.strip()}


def marked_fq(p):
    s = set()
    with gzip.open(p, "rt") as fh:
        while True:
            h = fh.readline()
            if not h: break
            fh.readline(); fh.readline(); fh.readline()
            s.add(h[1:].split()[0])
    return s


def read_level(marked, fam, size):
    # Precision is undefined when nothing is called (TP+FP == 0): NaN, not 1.0, so a tool that
    # removed nothing never shows as perfectly precise. F1 is still 0 whenever duplicates exist.
    N = sum(size.values()); F = len(size); td = N - F
    per = Counter()
    for r in marked:
        fo = fam.get(r)
        if fo: per[fo] += 1
    TP = sum(min(per[f], size[f] - 1) for f in per)
    FP = sum(max(0, per[f] - (size[f] - 1)) for f in per)
    FN = td - TP
    rec = TP / (TP + FN) if TP + FN else 0.0
    pre = TP / (TP + FP) if TP + FP else float("nan")
    f1 = 2 * TP / (2 * TP + FP + FN) if (2 * TP + FP + FN) else 0.0
    return pre, rec, f1


def clusters_json(p):
    d = json.load(open(p))
    return [m for c, m in d.items() if str(c) != "-1" and len(m) >= 2]


def clusters_json_telsvirus(p):
    """TELSVirus groups: {kept read: [its BLAT matches]}, the kept read only as the key, so it is added to its
    own list (as score_full_1m.clusters_json_telsvirus; fixed 2026-12-13, before which every kept read was
    left out of its group)."""
    d = json.load(open(p))
    return [[k] + list(m) for k, m in d.items() if str(k) != "-1" and m]


def cc_partition(clusters):
    """Collapse overlapping cluster lists into connected components (a proper partition).
    BLAT emits per-read duplicate lists, so a read appears in many clusters; scoring those
    directly double-counts pairs (recall > 1). Union-find yields one group per read."""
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


def clusters_bam(p):
    import pysam
    g = defaultdict(list)
    with pysam.AlignmentFile(p, "rb") as b:
        for r in b:
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            cig = r.cigartuples
            if r.is_reverse:
                pos = r.reference_end
                if cig and cig[-1][0] in (4, 5): pos += cig[-1][1]
                k = (r.reference_id, pos, "-")
            else:
                pos = r.reference_start
                if cig and cig[0][0] in (4, 5): pos -= cig[0][1]
                k = (r.reference_id, pos, "+")
            g[k].append(r.query_name)
    return [m for m in g.values() if len(m) >= 2]


def pair_level(clusters, fam, size):
    # Precision is undefined when nothing is called (TP+FP == 0): NaN, not 1.0, so a tool that
    # removed nothing never shows as perfectly precise. F1 is still 0 whenever duplicates exist.
    sf = sum(comb(s, 2) for s in size.values()); sc = 0; TP = 0
    for m in clusters:
        sc += comb(len(m), 2)
        cf = Counter(fam[x] for x in m if x in fam)
        TP += sum(comb(n, 2) for n in cf.values())
    FP = sc - TP; FN = sf - TP
    rec = TP / (TP + FN) if TP + FN else 0.0
    pre = TP / (TP + FP) if TP + FP else float("nan")
    f1 = 2 * TP / (2 * TP + FP + FN) if (2 * TP + FP + FN) else 0.0
    return pre, rec, f1


def b3_level(clusters, fam, size):
    """B-cubed (Bagga & Baldwin 1998) precision, recall, F1 over reads (added 2026-11-17; not a paper metric).

    Every read with a truth label is an item; a read in no output group is its own singleton group.
    Per read: precision = share of its group with its source read (family); recall = share of its
    family in its group. Averaged over reads, so a group of n reads weighs n, not n^2 as in pair_level.
    """
    N = len(fam); Ps = Rs = 0.0; seen = set()
    for m in clusters or []:
        mv = [x for x in m if x in fam and x not in seen]
        if not mv:
            continue
        seen.update(mv); L = len(mv)
        for f, n in Counter(fam[x] for x in mv).items():
            Ps += n * n / L; Rs += n * n / size[f]
    for x, f in fam.items():
        if x not in seen:
            Ps += 1.0; Rs += 1.0 / size[f]
    P = Ps / N if N else float("nan"); R = Rs / N if N else 0.0
    return P, R, (2 * P * R / (P + R) if N and P + R else 0.0)


def dup_class_level(clusters, fam, size):
    """Duplicate classification over reads (added 2026-12-01; as in score_full_1m.dup_class_level).

    A read is a duplicate if its DNA fragment produced two or more reads, and is called one if the
    method places it in a group of two or more; no read is set aside as the one retained.
    """
    called = set()
    for m in clusters or []:
        if len(m) >= 2:
            called.update(x for x in m if x in fam)
    pos = {r for r, f in fam.items() if size[f] >= 2}
    TP = len(called & pos); FP = len(called - pos); FN = len(pos - called)
    P = TP / (TP + FP) if TP + FP else float("nan")
    R = TP / (TP + FN) if TP + FN else 0.0
    return P, R, (2 * TP / (2 * TP + FP + FN) if 2 * TP + FP + FN else 0.0)


def first_existing(paths):
    for p in paths:
        if os.path.exists(p) and os.path.getsize(p) > 0:
            return p
    return None


def first_blat_dups(paths):
    """Like first_existing, but an EMPTY duplicates.txt counts when its rule's .done marker
    exists: BLAT then genuinely found no duplicates. Skipping those dropped 85 of 130 strict
    acc090 cells and scored the read-level mean over the remaining 45 only."""
    for p in paths:
        if not os.path.exists(p):
            continue
        done = p.replace("_duplicates.txt", "_find_duplcates.done")   # (sic) rule's spelling
        if os.path.getsize(p) > 0 or os.path.exists(done):
            return p
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-root", required=True)
    ap.add_argument("--repo", default=".")
    ap.add_argument("--blat-results", default=None,
                    help="dir holding sweep_blat_* outputs (default: search common spots)")
    ap.add_argument("--out", default="sweep_results.tsv")
    ap.add_argument("--setting", default=None,
                    help="score this setting's outputs (loose/moderate/strict); omit for the "
                         "untagged legacy layout")
    args = ap.parse_args()
    st = args.setting
    tag = f"{st}_" if st else ""
    # Setting-independent tools (markdup, most baselines) run under moderate only.
    fixed_tools = st in (None, "moderate")
    repo = os.path.abspath(args.repo)
    d2c_root = os.path.join(repo, "results", "rampsim_synth")
    # TLS-BLAT runs in the TELSVirus clone, so look there first.
    _tv = os.environ.get("TELSVIRUS_REPO", "")
    blat_roots = [args.blat_results] if args.blat_results else [
        p for p in [
            os.path.join(_tv, "results/rampsim_synth") if _tv else None,
            os.path.join(repo, "results/rampsim_synth"),
            os.path.join(repo, "results/rampsim_blat_synth"),
        ] if p
    ]

    grid = os.path.join(args.out_root, "grid.tsv")
    rows_out = []
    with open(grid) as g:
        next(g)
        combos = [ln.rstrip("\n").split("\t") for ln in g]

    for lbl, x, y, k, seed, ach, smin, smean, smax in combos:
        for acc in ACCS:
            tp = os.path.join(args.out_root, lbl, "truth", f"{acc}.truth.tsv")
            if not os.path.exists(tp):
                continue
            fam, size = load_truth(tp)
            def emit(tool, level, pre, rec, f1):
                rows_out.append((lbl, x, y, seed, ach, smean, acc, tool, level, pre, rec, f1,
                                 st or ""))
            def emit_groups(tool, cl):   # pairwise and B-cubed from the same grouping
                emit(tool, "pair", *pair_level(cl, fam, size))
                emit(tool, "b3", *b3_level(cl, fam, size))
                emit(tool, "dup", *dup_class_level(cl, fam, size))
            # read-level marked sets
            marks = {}
            d2c_dup = os.path.join(d2c_root, f"sweep_{tag}{lbl}", f"{acc}_dup_reads.fastq.gz")
            if os.path.exists(d2c_dup): marks["Duplo"] = marked_fq(d2c_dup)
            tls = first_blat_dups([os.path.join(r, f"sweep_blat_{tag}{lbl}", f"{acc}_duplicates.txt") for r in blat_roots])
            if tls: marks["TLS"] = marked_txt(tls)
            if fixed_tools:
                for sfx, ref in MARKDUP_REFS:
                    for tool, inf in (("Picard", "picard"), ("samtools", "smdup"),
                                      ("FastDup", "fastdup")):
                        p = os.path.join(args.out_root, lbl, f"pos_{acc}{ref}.{inf}_dups.txt")
                        if os.path.exists(p): marks[tool + sfx] = marked_txt(p)
            for tool, mk in marks.items():
                emit(tool, "read", *read_level(mk, fam, size))
            # pair-level
            d2c_cl = os.path.join(d2c_root, f"sweep_{tag}{lbl}", f"{acc}_clusters.json")
            if os.path.exists(d2c_cl):
                emit_groups("Duplo", clusters_json(d2c_cl))
            tls_cl = first_existing([os.path.join(r, f"sweep_blat_{tag}{lbl}", f"{acc}_clusters.json") for r in blat_roots])
            if tls_cl:
                emit_groups("TLS", cc_partition(clusters_json_telsvirus(tls_cl)))
            # FastDup reimplements Picard, so it shares Picard's coordinate
            # position-groups for pair-level (same sorted BAM).
            for sfx, ref in (MARKDUP_REFS if fixed_tools else ()):
                for tool, suf in (("Picard", "picard"), ("samtools", "smdup"),
                                  ("FastDup", "picard")):
                    bam = os.path.join(args.out_root, lbl, f"pos_{acc}{ref}.{suf}.bam")
                    if os.path.exists(bam):
                        emit_groups(tool + sfx, clusters_bam(bam))

            # Third-party baselines, written per cell by run_gradient.sh in the same two-file
            # convention the full-1M benchmark uses: a dups.txt (removed read IDs) always, and a
            # clusters.json only where the tool's partition could be established. A tool with
            # dups.txt but no clusters.json is scored read-level only rather than dropped --
            # see baselines/adapters.py, which refuses to invent an unverifiable partition.
            for tool, label in BASELINE_TOOLS:
                if tool in SETTING_BASELINES and st:
                    base = os.path.join(args.out_root, lbl, f"{acc}_{tool}_{st}")
                    # fastq-dupaway only gained a setting later; a moderate run from before that
                    # wrote the untagged name, with the same parameters (--compare-seq tight).
                    if st == "moderate" and not os.path.exists(f"{base}_dups.txt"):
                        base = os.path.join(args.out_root, lbl, f"{acc}_{tool}")
                elif fixed_tools:
                    base = os.path.join(args.out_root, lbl, f"{acc}_{tool}")
                else:
                    continue
                dups = f"{base}_dups.txt"
                if not os.path.exists(dups):
                    continue
                emit(label, "read", *read_level(marked_txt(dups), fam, size))
                cl = f"{base}_clusters.json"
                if os.path.exists(cl) and tool not in READ_LEVEL_ONLY:
                    emit_groups(label, clusters_json(cl))

    with open(args.out, "w") as o:
        o.write("label\tx\ty\tseed\tachieved\tsim_mean\taccuracy\ttool\tlevel\tprecision\trecall\tf1"
                "\tsetting\n")
        for r in rows_out:
            o.write("\t".join(str(v) if not isinstance(v, float) else f"{v:.4f}" for v in r) + "\n")
    print(f"scored {len(rows_out)} (combo x acc x tool x level) rows -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
