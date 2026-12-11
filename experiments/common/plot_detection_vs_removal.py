#!/usr/bin/env python3
"""One-panel check that deduplication works as expected on enriched metagenomic samples: for every
sample and tool, the share of viral reads the tool removed (x) against the share of the viruses
detected before deduplication that are still detected after it (y). A deduplicator that removes
PCR duplicates without losing biological signal sits at the top, as far right as its duplicate
removal goes.

"Detected" is the criterion of the TELSVirus paper (Meneguzzi et al. 2025): at least --min-reads
(default 1) reads aligned to any panel accession of the virus (Reads in <prefix>_virus.tsv). The
stricter criterion of the TELSVirus pipeline's target selection, at least one panel reference of the
virus covered over 80% of its length (TargetsAboveMinCov > 0, set by abundance_profiles.py
--min-cov), is reported alongside as a secondary column. Viral reads are reads aligned to the viral panel (OnTargetReads in
<prefix>_metrics.tsv), so host reads, which only Duplo deduplicates, do not count. Samples with no
virus detected before deduplication are left out. Per-tool totals go to <out>_summary.tsv.

<out>_table.tsv (and <out>_table.tex, rows for the paper) has one row per tool, plus a
before-deduplication row: viral reads removed (median, range over samples), detections kept,
samples whose most abundant virus is unchanged by deduplication, the most abundant virus over all
samples pooled with its most abundant accession in brackets (a sanity check), and the mean
absolute change in a virus's share of viral reads, in percentage points, over every virus x sample
in which the virus holds at least --min-share (1%) of viral reads before or after.

Prespecified check that share changes reflect amplification rather than distortion (written before
the oral results were in): for every virus x sample with at least --min-reads-rate (20) reads before
deduplication, a tool's per-virus removal rate (1 - reads after / reads before) is compared with
Picard MarkDuplicates' removal rate for the same virus and sample, an independent, coordinate-based
estimate of how heavily that virus was copied. Reported per tool as the Spearman correlation over
virus x sample pairs (removal_vs_picard_spearman, with n). A tool that removes PCR excess should
remove most from the viruses Picard also finds most duplicated.

  plot_detection_vs_removal.py --prefix results/experiments/oral/oral_abundance \
      --out results/experiments/oral/oral_detection_vs_removal
"""
import argparse
import csv
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
# tool -> (label, colour, marker); same colours as the synthetic figures. SAMtools is drawn
# hollow because it nearly coincides with Picard.
TOOLS = {
    "duplo":     ("Duplo", "#2a78d6", "o"),
    "picard":    ("Picard MarkDuplicates", "#eb6834", "s"),
    "samtools":  ("SAMtools markdup", "#eb6834", "D"),
    "fastdup":   ("FastDup", "#f5a47f", "p"),          # added 2026-12-02
    "blat":      ("TELSVirus", "#1baf7a", "^"),
    "pbmarkdup": ("pbmarkdup", "#eda100", "v"),
}


def rows(path):
    with open(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prefix", required=True, help="abundance_profiles.py --out-prefix")
    ap.add_argument("--tools", default="duplo,picard,samtools,blat,pbmarkdup")
    ap.add_argument("--min-share", type=float, default=1.0,
                    help="mean change only over viruses with at least this %% of viral reads before or after")
    ap.add_argument("--out", required=True, help="output prefix (.png/.pdf/_summary.tsv)")
    ap.add_argument("--min-reads", type=float, default=1,
                    help="reads needed to call a virus detected (TELSVirus paper: 1)")
    ap.add_argument("--min-reads-rate", type=float, default=20,
                    help="reads before deduplication needed for a virus x sample in the Picard comparison")
    a = ap.parse_args()

    detected = defaultdict(set)                       # (tool, rep, sample) -> viruses, >= min-reads
    detected_cov = defaultdict(set)                   # same, >= 80% of a reference covered
    vreads = defaultdict(dict)                        # (tool, rep, sample) -> {virus: reads}
    for r in rows(f"{a.prefix}_virus.tsv"):
        key = (r["Tool"], r["Replicate"], r["Titration"])
        vreads[key][r["Virus"]] = float(r["Reads"] or 0)
        if float(r["Reads"] or 0) >= a.min_reads:
            detected[key].add(r["Virus"])
        if float(r["TargetsAboveMinCov"] or 0) > 0:
            detected_cov[key].add(r["Virus"])

    def removal_rates(tool):                          # (rep, sample, virus) -> fraction removed
        out = {}
        for (t, rep, s), v in vreads.items():
            if t != tool:
                continue
            pre = vreads.get(("pre_dedup", rep, s), {})
            for virus, n_pre in pre.items():
                if n_pre >= a.min_reads_rate:
                    out[(rep, s, virus)] = 1 - v.get(virus, 0) / n_pre
        return out

    def spearman(x, y):
        def ranks(v):
            o = sorted(range(len(v)), key=v.__getitem__); r = [0.0] * len(v); i = 0
            while i < len(v):
                j = i
                while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]:
                    j += 1
                for k in range(i, j + 1):
                    r[o[k]] = (i + j) / 2
                i = j + 1
            return r
        if len(x) < 3:
            return float("nan")
        rx, ry = ranks(x), ranks(y); mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
        num = sum((a_ - mx) * (b_ - my) for a_, b_ in zip(rx, ry))
        den = (sum((a_ - mx) ** 2 for a_ in rx) * sum((b_ - my) ** 2 for b_ in ry)) ** 0.5
        return num / den if den else float("nan")
    picard_rates = removal_rates("picard")

    def shares(key):                                  # {virus: % of viral reads}
        v = vreads.get(key, {}); tot = sum(v.values())
        return {k: 100 * x / tot for k, x in v.items()} if tot else {}
    removed = {}                                      # (tool, rep, sample) -> % viral reads removed
    for r in rows(f"{a.prefix}_metrics.tsv"):
        try:
            removed[(r["Tool"], r["Replicate"], r["Titration"])] = \
                100 * (1 - float(r["OnTargetReads"]) / float(r["OnTargetReads_PreDedup"]))
        except (ValueError, ZeroDivisionError):
            pass

    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    summary = []
    for t in a.tools.split(","):
        lab, col, mk = TOOLS.get(t, (t, INK2, "o"))
        xs, ys, kept, total, lost = [], [], 0, 0, 0
        for (tool, rep, s), x in removed.items():
            if tool != t:
                continue
            before = detected.get(("pre_dedup", rep, s), set())
            if not before:
                continue
            after = detected.get((t, rep, s), set())
            k = len(before & after)
            xs.append(x); ys.append(100 * k / len(before))
            kept += k; total += len(before); lost += len(before) - k
        if not xs:
            print(f"{t}: no rows, skipped")
            continue
        ax.scatter(xs, ys, s=22, marker=mk, lw=1.1, alpha=0.75, zorder=3, label=lab,
                   facecolors="none" if t == "samtools" else col, edgecolors=col)
        summary.append((t, len(xs), f"{min(xs):.1f}", f"{max(xs):.1f}", total, kept, lost))
    ax.set_xlabel("Viral reads removed (%)")
    ax.set_ylabel("Viruses still detected (%)")
    ax.set_xlim(-3, 103)
    ax.set_ylim(min(80, ax.get_ylim()[0]), 102)
    ax.grid(color=GRID, lw=0.8, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=300)
        print("wrote", f"{a.out}.{ext}")
    with open(f"{a.out}_summary.tsv", "w") as o:
        o.write("tool\tsamples\tviral_removed_min_pct\tviral_removed_max_pct\t"
                "detections_before\tdetections_kept\tdetections_lost\n")
        for r in summary:
            o.write("\t".join(map(str, r)) + "\n")
    print("wrote", f"{a.out}_summary.tsv")

    # ---- per-tool table -------------------------------------------------------------------
    # Most abundant virus over all samples pooled (reads summed), with its most abundant accession
    acc_reads = defaultdict(lambda: defaultdict(float))       # tool -> (virus, accession) -> reads
    for r in rows(f"{a.prefix}_accession.tsv"):
        acc_reads[r["Tool"]][(r["Virus"], r["Accession"])] += float(r["Reads"] or 0)

    def top_virus(tool):
        per_virus = defaultdict(float)
        for (v, _), n in acc_reads[tool].items():
            per_virus[v] += n
        if not per_virus:
            return ""
        v = max(per_virus, key=per_virus.get)
        acc = max((k for k in acc_reads[tool] if k[0] == v), key=acc_reads[tool].get)[1]
        return f"{v} [{acc}]"

    def med(v):
        v = sorted(v); n = len(v)
        return (v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2) if n else float("nan")
    table = [("Before deduplication", "", "", "", "", "", "", "", top_virus("pre_dedup"), "", "", "", "", "")]
    for t in a.tools.split(","):
        keys = [(tool, rep, s) for (tool, rep, s) in removed if tool == t]
        if not keys:
            continue
        rem = [removed[k] for k in keys]
        before_n = kept = top_same = n_top = before_cov = kept_cov = 0
        changes = []                                  # |after - before| share, pts, per virus x sample
        for _, rep, s in keys:
            pre_key = ("pre_dedup", rep, s)
            b = detected.get(pre_key, set())
            before_n += len(b); kept += len(b & detected.get((t, rep, s), set()))
            bc = detected_cov.get(pre_key, set())
            before_cov += len(bc); kept_cov += len(bc & detected_cov.get((t, rep, s), set()))
            sb, sa = shares(pre_key), shares((t, rep, s))
            if sb and sa:
                n_top += 1
                top_same += max(sb, key=sb.get) == max(sa, key=sa.get)
                changes += [abs(sa.get(v, 0) - sb.get(v, 0)) for v in set(sa) | set(sb)
                            if max(sa.get(v, 0), sb.get(v, 0)) >= a.min_share]
        mean_change = sum(changes) / len(changes) if changes else float("nan")
        own = removal_rates(t); common = sorted(set(own) & set(picard_rates))
        rho = spearman([own[k] for k in common], [picard_rates[k] for k in common]) if t != "picard" else float("nan")
        table.append((TOOLS.get(t, (t,))[0], f"{med(rem):.1f}", f"{min(rem):.1f}", f"{max(rem):.1f}",
                      kept, before_n, top_same, n_top, top_virus(t), f"{mean_change:.2f}",
                      kept_cov, before_cov, f"{rho:.2f}", len(common)))
    with open(f"{a.out}_table.tsv", "w") as o:
        o.write("tool\tviral_removed_median\tviral_removed_min\tviral_removed_max\tdetections_kept\t"
                "detections_before\ttop_virus_unchanged\tsamples\tmost_abundant_virus[accession]\t"
                "mean_abs_change_in_virus_share_pts\tdetections_kept_cov80\tdetections_before_cov80\t"
                "removal_vs_picard_spearman\tremoval_vs_picard_n\n")
        for r in table:
            o.write("\t".join(map(str, r)) + "\n")
    # Main-text Table 2 keeps five columns (removal, detections kept, top virus unchanged, share change,
    # rho vs Picard);
    # the TSV above keeps every column for the supplement.
    with open(f"{a.out}_table.tex", "w") as o:
        for (lab, m, lo, hi, k, nb, ts, ns, tv, mc, kc, nbc, rho, nr) in table:
            if not m:                                 # the before-deduplication row
                continue
            rho_t = "--" if rho == "nan" else rho
            o.write(f"        {lab} & {m} ({lo}--{hi}) & {k} / {nb} & {ts} / {ns} & {mc} & {rho_t} \\\\\n")
    print("wrote", f"{a.out}_table.tsv", "and", f"{a.out}_table.tex")

if __name__ == "__main__":
    main()
