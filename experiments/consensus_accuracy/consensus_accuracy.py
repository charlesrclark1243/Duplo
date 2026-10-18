#!/usr/bin/env python3
"""Consensus accuracy: is Duplo's SPOA consensus closer to the true parent than a single read?

Subcommands
-----------
run        one library x accuracy cell -> <out>/<lib>_<acc>.per_cluster.tsv (+ .skipped.tsv, .timing.txt)
summarize  combine cell TSVs -> per_cluster.tsv, summary.tsv, consensus_vs_members.png

Per sampled cluster (>= 2 members), the consensus is computed twice with `spoa -r 0`:
  consensus_identity          members in cluster-JSON order (index 0 = representative)
  consensus_identity_fqorder  members in trimmed-FASTQ order, which is the order
                              duplo_extract_consensus_inputs writes them for the pipeline
Identity = 1 - edit distance / query length, edlib HW (infix) mode, query = consensus or
read, target = majority parent (founders.fa, uppercased: host founders are soft-masked); the better of forward / reverse complement.
"""
import argparse
import gzip
import json
import os
import random
import statistics
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from multiprocessing import Pool

import edlib

SIZE_BINS = ["2", "3-5", "6-20", ">20"]
SAMPLE_SEED = 2026
COLUMNS = [
    "library", "accuracy", "cluster_id", "size", "size_bin", "purity", "scope",
    "majority_parent", "consensus_identity", "consensus_identity_fqorder",
    "rep_identity", "mean_member_identity", "median_member_identity",
    "best_member_identity", "consensus_len", "consensus_rc", "n_members_rc",
]
_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def size_bin(n):
    return "2" if n == 2 else "3-5" if n <= 5 else "6-20" if n <= 20 else ">20"


def revcomp(s):
    return s.translate(_RC)[::-1]


def identity(query, target):
    """Return (identity, used_reverse_complement)."""
    best, rc = -1.0, False
    for q, is_rc in ((query, False), (revcomp(query), True)):
        ed = edlib.align(q, target, mode="HW", task="distance")["editDistance"]
        ident = 1.0 - ed / len(q)
        if ident > best:
            best, rc = ident, is_rc
    return best, rc


def read_fasta(path, wanted=None):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None and (wanted is None or name in wanted):
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None and (wanted is None or name in wanted):
        seqs[name] = "".join(buf)
    return seqs


def stratified_sample(clusters, n_total, rng):
    """Equal allocation over size bins; a bin smaller than its share is taken whole and
    the remainder is redistributed over the other bins."""
    by_bin = defaultdict(list)
    for cid in sorted(clusters, key=int):
        by_bin[size_bin(len(clusters[cid]))].append(cid)
    alloc, remaining, open_bins = {}, n_total, [b for b in SIZE_BINS if by_bin[b]]
    while open_bins:
        share = remaining // len(open_bins)
        small = [b for b in open_bins if len(by_bin[b]) <= share]
        if not small:
            extra = remaining - share * len(open_bins)
            for i, b in enumerate(open_bins):
                alloc[b] = share + (1 if i < extra else 0)
            break
        for b in small:
            alloc[b] = len(by_bin[b])
            remaining -= alloc[b]
            open_bins.remove(b)
    picked = []
    for b in SIZE_BINS:
        k = alloc.get(b, 0)
        picked.extend(by_bin[b] if k >= len(by_bin[b]) else rng.sample(by_bin[b], k))
    return picked, {b: (alloc.get(b, 0), len(by_bin[b])) for b in SIZE_BINS}


def run_spoa(spoa, seqs, tmpdir):
    with tempfile.NamedTemporaryFile("w", suffix=".fasta", dir=tmpdir, delete=False) as fh:
        for i, s in enumerate(seqs):
            fh.write(f">r{i}\n{s}\n")
        path = fh.name
    try:
        out = subprocess.run([spoa, "-r", "0", path], capture_output=True, text=True, check=True).stdout
    finally:
        os.unlink(path)
    lines = out.split("\n")
    if not lines or lines[0].split()[0] != ">Consensus":
        raise RuntimeError(f"unexpected spoa output header: {lines[0][:50]!r}")
    return "".join(lines[1:]).strip()


def process_cluster(task):
    cid, seqs_cluster, seqs_fq, parent, spoa, tmpdir = task
    try:
        cons = run_spoa(spoa, seqs_cluster, tmpdir)
        cons_fq = run_spoa(spoa, seqs_fq, tmpdir)
    except Exception as e:  # noqa: BLE001 - recorded as a skip
        return cid, None, f"spoa_failed: {e}"
    if not cons or not cons_fq:
        return cid, None, "empty_consensus"
    c_id, c_rc = identity(cons, parent)
    cfq_id, _ = identity(cons_fq, parent)
    members = [identity(s, parent) for s in seqs_cluster]
    m_ids = [m[0] for m in members]
    return cid, {
        "consensus_identity": c_id,
        "consensus_identity_fqorder": cfq_id,
        "rep_identity": m_ids[0],
        "mean_member_identity": statistics.fmean(m_ids),
        "median_member_identity": statistics.median(m_ids),
        "best_member_identity": max(m_ids),
        "consensus_len": len(cons),
        "consensus_rc": int(c_rc),
        "n_members_rc": sum(m[1] for m in members),
    }, None


def cmd_run(a):
    t0 = time.time()
    clusters_all = json.load(open(a.clusters))
    clusters = {k: v for k, v in clusters_all.items() if k != "-1" and len(v) >= 2}
    rng = random.Random(SAMPLE_SEED)
    picked, alloc = stratified_sample(clusters, a.n, rng)
    needed = {r for cid in picked for r in clusters[cid]}

    truth = {}
    with open(a.truth) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i_id, i_fam, i_ft = hdr.index("read_id"), hdr.index("dup_family"), hdr.index("ftype")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[i_id] in needed:
                truth[f[i_id]] = (f[i_fam], f[i_ft])

    reads, fq_pos = {}, {}
    with gzip.open(a.reads, "rt") as fh:
        for pos, header in enumerate(fh):
            seq = next(fh).rstrip("\n")
            next(fh)
            next(fh)
            rid = header[1:].split()[0]
            if rid in needed:
                reads[rid], fq_pos[rid] = seq, pos

    skipped, tasks, meta = [], [], {}
    for cid in picked:
        mem = clusters[cid]
        missing = [r for r in mem if r not in reads or r not in truth]
        if missing:
            skipped.append((cid, len(mem), f"missing_read_or_truth:{len(missing)}"))
            continue
        fams = Counter(truth[r][0] for r in mem)
        top = max(fams.values())
        maj = min((f for f, c in fams.items() if c == top), key=lambda f: int(f.lstrip("F")))
        ftypes = Counter(truth[r][1] for r in mem if truth[r][0] == maj)
        scope = {"TELSEQ": "on-target", "BG": "off-target"}[ftypes.most_common(1)[0][0]]
        meta[cid] = (len(mem), top / len(mem), scope, maj)
    founders = read_fasta(a.founders, wanted={m[3] for m in meta.values()})
    for cid, (n, _, _, maj) in meta.items():
        if maj not in founders:
            skipped.append((cid, n, f"parent_not_in_founders:{maj}"))
            continue
        mem = clusters[cid]
        tasks.append((cid, [reads[r] for r in mem],
                      [reads[r] for r in sorted(mem, key=fq_pos.__getitem__)],
                      founders[maj].upper(), a.spoa, a.tmpdir))
    t_load = time.time() - t0

    os.makedirs(a.out, exist_ok=True)
    stem = os.path.join(a.out, f"{a.library}_{a.accuracy}")
    rows = []
    with Pool(a.threads) as pool:
        for cid, res, err in pool.imap_unordered(process_cluster, tasks, chunksize=4):
            if res is None:
                skipped.append((cid, meta[cid][0], err))
                continue
            n, purity, scope, maj = meta[cid]
            rows.append({"library": a.library, "accuracy": a.accuracy, "cluster_id": cid,
                         "size": n, "size_bin": size_bin(n), "purity": purity, "scope": scope,
                         "majority_parent": maj, **res})
    rows.sort(key=lambda r: int(r["cluster_id"]))
    with open(stem + ".per_cluster.tsv", "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.6f}" if isinstance(r[c], float) else str(r[c])
                               for c in COLUMNS) + "\n")
    with open(stem + ".skipped.tsv", "w") as fh:
        fh.write("cluster_id\tsize\treason\n")
        for s in skipped:
            fh.write("\t".join(map(str, s)) + "\n")
    t_total = time.time() - t0
    with open(stem + ".timing.txt", "w") as fh:
        fh.write(f"clusters_ge2\t{len(clusters)}\nrequested\t{a.n}\nsampled\t{len(picked)}\n"
                 f"written\t{len(rows)}\nskipped\t{len(skipped)}\nthreads\t{a.threads}\n"
                 f"load_seconds\t{t_load:.1f}\ncompute_seconds\t{t_total - t_load:.1f}\n"
                 f"total_seconds\t{t_total:.1f}\n")
        for b in SIZE_BINS:
            fh.write(f"alloc_{b}\t{alloc[b][0]}/{alloc[b][1]}\n")
    print(open(stem + ".timing.txt").read(), end="")


def cmd_summarize(a):
    import pandas as pd

    df = pd.concat([pd.read_csv(p, sep="\t", dtype={"cluster_id": str}) for p in a.inputs],
                   ignore_index=True)
    df.to_csv(os.path.join(a.out, "per_cluster.tsv"), sep="\t", index=False, float_format="%.6f")
    df["purity_class"] = df["purity"].map(lambda p: "pure" if p >= 1.0 else "impure")
    df["cons_beats_rep"] = df["consensus_identity"] > df["rep_identity"]
    df["consfq_beats_rep"] = df["consensus_identity_fqorder"] > df["rep_identity"]
    keys = ["library", "accuracy", "scope", "purity_class", "size_bin"]
    g = df.groupby(keys, observed=True)
    summ = g.agg(
        n_clusters=("cluster_id", "size"),
        median_consensus_identity=("consensus_identity", "median"),
        median_rep_identity=("rep_identity", "median"),
        median_mean_member_identity=("mean_member_identity", "median"),
        frac_consensus_beats_rep=("cons_beats_rep", "mean"),
        median_consensus_identity_fqorder=("consensus_identity_fqorder", "median"),
        frac_consensus_fqorder_beats_rep=("consfq_beats_rep", "mean"),
    ).reset_index()
    order = {"purity_class": ["pure", "impure"], "size_bin": SIZE_BINS,
             "scope": ["on-target", "off-target"]}
    for k, v in order.items():
        summ[k] = pd.Categorical(summ[k], v, ordered=True)
    summ = summ.sort_values(keys).reset_index(drop=True)
    summ.to_csv(os.path.join(a.out, "summary.tsv"), sep="\t", index=False, float_format="%.4f")
    with pd.option_context("display.max_rows", None, "display.width", 250,
                           "display.float_format", "{:.4f}".format):
        print(summ.to_string(index=False))
    plot(df, os.path.join(a.out, "consensus_vs_members.png"))


def plot(df, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Ordinal blue ramp (steps 250/400/550/700), validated with validate_palette.js --ordinal.
    colors = dict(zip(SIZE_BINS, ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]))
    ink, ink2, grid = "#0b0b0b", "#52514e", "#e4e3df"
    accs = sorted(df["accuracy"].unique())
    lo = min(df["consensus_identity"].min(), df["mean_member_identity"].min())
    lo = max(0.0, lo - 0.01)
    fig, axes = plt.subplots(1, len(accs), figsize=(4.2 * len(accs), 4.4), sharex=True,
                             sharey=True, facecolor="white")
    axes = [axes] if len(accs) == 1 else axes
    for ax, acc in zip(axes, accs):
        ax.set_facecolor("white")
        sub = df[df["accuracy"] == acc]
        ax.plot([lo, 1], [lo, 1], color=ink2, lw=1, ls="--", zorder=1)
        for b in SIZE_BINS:
            s = sub[sub["size_bin"] == b]
            ax.scatter(s["mean_member_identity"], s["consensus_identity"], s=4, alpha=0.35,
                       color=colors[b], edgecolors="none", label=f"size {b}", zorder=2,
                       rasterized=True)
        ax.set_title(f"{acc}  (n={len(sub):,})", color=ink, fontsize=11)
        ax.set_xlim(lo, 1.002)
        ax.set_ylim(lo, 1.002)
        ax.set_xlabel("mean member identity to parent", color=ink2)
        ax.grid(color=grid, lw=0.6)
        ax.tick_params(colors=ink2)
        for sp in ax.spines.values():
            sp.set_color(grid)
    axes[0].set_ylabel("consensus identity to parent", color=ink2)
    leg = axes[-1].legend(loc="lower right", markerscale=4, frameon=False, title="cluster size")
    for h in leg.legend_handles:
        h.set_alpha(1)
    fig.suptitle("SPOA consensus vs. mean member identity (dashed: y = x; libraries pooled)",
                 color=ink, fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor=fig.get_facecolor())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("run")
    r.add_argument("--library", required=True)
    r.add_argument("--accuracy", required=True)
    r.add_argument("--clusters", required=True)
    r.add_argument("--reads", required=True)
    r.add_argument("--truth", required=True)
    r.add_argument("--founders", required=True)
    r.add_argument("--n", type=int, default=20000)
    r.add_argument("--threads", type=int, default=os.cpu_count())
    r.add_argument("--spoa", default="spoa")
    r.add_argument("--tmpdir", default=tempfile.gettempdir())
    r.add_argument("--out", required=True)
    s = sp.add_parser("summarize")
    s.add_argument("--out", required=True)
    s.add_argument("inputs", nargs="+")
    a = p.parse_args()
    {"run": cmd_run, "summarize": cmd_summarize}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
