#!/usr/bin/env python3
"""Numbers quoted in the paper that no other script produces.

Each subcommand recomputes one such number from the run outputs, so that every figure in the
manuscript has a committed producer. Paths are arguments with the published defaults, so the same
commands work unchanged on the outputs of a later rerun.

  paper_numbers.py serum-spearman      Results, Methods: rho of percentage deduplicated vs dilution step
  paper_numbers.py catchall-bins       Methods: reads left in the catch-all length bin
  paper_numbers.py prrsv-refset        Methods: the PRRSV reference set's size and composition
  paper_numbers.py fig4-outliers       Supplementary Methods: sampled groups below the plotted range
  paper_numbers.py table-s9            Additional file 2, Table S9: the oral dataset names

Run them all through slurm/common/paper_numbers.sh, which writes one report.
"""
import argparse
import csv
import glob
import gzip
import json
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D = os.environ.get("DUPLO_REPO", REPO)

# Dilution points excluded from the serum comparisons: mean depth of MN073106.1 at or below 25x
# before deduplication (main-text Methods, Serum dilution series).
LOW_DEPTH = {("apr03", "bc08"), ("apr03", "bc09"), ("apr07", "bc07")}
REPS = {"apr03": 1, "apr07": 2, "apr15": 3}


def spearman(xs, ys):
    """Spearman rho with the average rank for ties; no SciPy dependency."""
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = ranks(xs), ranks(ys)
    n = len(xs)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    return num / den if den else float("nan")


def rows(path):
    with open(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def serum_spearman(a):
    """Results and Methods: the percentage of PRRSV-aligned reads deduplicated rises with dilution
    step. One rho per method over the dilution points above the depth cut-off."""
    kept = {}
    for p in a.read_metrics:
        for r in rows(p):
            kept[(r["arm"], r["titration"], r["barcode"])] = int(r["reads_aligned"])
    arms = sorted({k[0] for k in kept} - {"pre_dedup"})
    print(f"{'method':<16}{'n':>4}  {'rho':>7}   points used")
    for arm in arms:
        xs, ys, used = [], [], []
        for (a_, rep, bc), n in sorted(kept.items()):
            if a_ != arm or (rep, bc) in LOW_DEPTH:
                continue
            before = kept.get(("pre_dedup", rep, bc))
            if not before:
                continue
            pct = 100.0 * (before - n) / before
            xs.append(int(bc[2:]))          # dilution step 1..9
            ys.append(pct)
            used.append(f"dilutions-{REPS[rep]}-{int(bc[2:])}")
        if len(xs) > 2:
            print(f"{arm:<16}{len(xs):>4}  {spearman(xs, ys):>7.4f}   {len(used)} datasets")


def catchall_bins(a):
    """Methods, length binning: how many reads the catch-all bin was left holding. The authoritative
    count is the non_hq_discarded entry of <sample>_length_bins.json; the trimmer's 'Discarded reads'
    log line carries the same number and is used when the JSON was cleaned up after the run."""
    def from_json(p):
        d = json.load(open(p))
        v = d.get("non_hq_discarded")
        if v is None and isinstance(d, dict):
            for k in d:
                if isinstance(d[k], dict) and "non_hq_discarded" in d[k]:
                    v = d[k]["non_hq_discarded"]
                    break
        return len(v) if isinstance(v, list) else (0 if v is None else int(v))

    def from_log(p):
        with open(p, errors="ignore") as fh:
            for line in fh:
                m = re.search(r"Discarded reads:\s*(\d+)", line)
                if m:
                    return int(m.group(1))
        return None

    for label, pattern in a.globs:
        counts, src = [], ""
        js = sorted(glob.glob(pattern.replace("_length_bins.log", "_length_bins.json")))
        if js:
            counts, src = [from_json(p) for p in js], "length_bins.json"
        else:
            counts = [n for n in (from_log(p) for p in sorted(glob.glob(pattern))) if n is not None]
            src = "length_bins.log"
        if counts:
            print(f"{label:<28} {len(counts):>4} runs   catch-all held {min(counts)}-{max(counts)} reads  ({src})")
        else:
            print(f"{label:<28} NO INPUT: neither length_bins.json nor .log at {pattern}")
            print(f"{'':<28}        (intermediates were cleaned up; a rerun recreates them)")


def prrsv_refset(a):
    """Methods, serum dilution series: the PRRSV reference set the reference-based methods aligned
    to. Counts the sequences, their length range, and the three groups it is built from."""
    names, lengths, cur = [], [], 0
    with open(a.fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    lengths.append(cur)
                cur = 0
                names.append(line[1:].split()[0])
            else:
                cur += len(line.strip())
    if cur:
        lengths.append(cur)
    panel = set()
    if os.path.exists(a.panel):
        with open(a.panel) as fh:
            for line in fh:
                if line.startswith(">"):
                    panel.add(line[1:].split()[0].split(".")[0])
    mvdl = [n for n in names if "MVDL" in n]
    in_panel = [n for n in names if n.split(".")[0] in panel]
    other = len(names) - len(mvdl) - len(in_panel)
    print(f"sequences:            {len(names):,}")
    print(f"length range:         {min(lengths):,}-{max(lengths):,} bp")
    print(f"also in the viral database: {len(in_panel):,}")
    print(f"further GenBank accessions: {other:,}")
    print(f"MVDL-PRRSV genomes:         {len(mvdl):,}")


def fig4_outliers(a):
    """Supplementary Methods: sampled groups whose consensus or read identity falls below the axis
    range of main-text Figure 4, which the figure therefore does not show."""
    n = low = 0
    with open(a.per_cluster) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("scope") != a.scope:
                continue
            n += 1
            vals = [r.get("consensus_identity_fqorder"), r.get("mean_member_identity")]
            try:
                if any(v not in (None, "", "NA") and float(v) < a.floor for v in vals):
                    low += 1
            except ValueError:
                pass
    print(f"scope {a.scope}: {n:,} sampled groups; {low} below {a.floor} on either axis "
          f"(not shown in Figure 4)")


def table_s9(a):
    """Additional file 2, Table S9: the oral fluid datasets, numbered in order of SRA accession."""
    accs = sorted({os.path.basename(p).split("_clusters.json")[0]
                   for p in glob.glob(os.path.join(a.oral_dir, "*_clusters.json"))
                   if "_presplit_" not in p})
    print("**Dataset**\t**SRA accession**")
    for i, acc in enumerate(accs, 1):
        print(f"oral-fluids-{i}\t{acc}")
    print(f"# {len(accs)} datasets", file=sys.stderr)


def search_cost(a):
    """Results and Discussion: the compute the two core_nt searches cost. Node-hours are the summed
    wall time of the completed array tasks, read from the scheduler's accounting records."""
    import subprocess
    for label, jid in a.jobs:
        out = subprocess.run(["sacct", "-j", jid, "-X", "-n", "-P", "-o", "Elapsed,State"],
                             capture_output=True, text=True).stdout
        tot = n = 0
        for line in out.strip().split("\n"):
            if not line or "|" not in line:
                continue
            el, st = line.split("|")[:2]
            if st != "COMPLETED":
                continue
            days, _, rest = el.rpartition("-") if "-" in el else ("0", "", el)
            h, m, sec = (rest.split(":") + ["0", "0"])[:3]
            tot += int(days) * 24 + int(h) + int(m) / 60 + float(sec) / 3600
            n += 1
        if n:
            print(f"{label:<34} job {jid}: {n:>3} tasks, {tot:7.1f} node-hours")
        else:
            print(f"{label:<34} job {jid}: NO INPUT (not in the scheduler's accounting any more)")
    print("  (ratio quoted in the Discussion: consensus / raw reads)")


def telsvirus_names(a):
    """Methods, virus counting: one NCBI species can carry several TELSVirus database names, and two
    names span two species. Counts both from the accession-to-species map."""
    import collections
    panel = set()
    if a.panel and os.path.exists(a.panel):
        with open(a.panel) as fh:
            for line in fh:
                if line.startswith(">"):
                    panel.add(line[1:].split()[0])
    per_species, per_name, accs = collections.defaultdict(set), collections.defaultdict(set), set()
    for r in rows(a.species_map):
        if panel and r["accession"] not in panel:
            continue       # the strain database carries rows for accessions outside the viral database
        accs.add(r["accession"])
        per_species[r["species_name"]].add(r["table_label"])
        per_name[r["table_label"]].add(r["species_name"])
    print("species carrying several TELSVirus names (top 5):")
    for sp, names in sorted(per_species.items(), key=lambda kv: -len(kv[1]))[:5]:
        print(f"  {len(names):>3}  {sp}")
    print("TELSVirus names spanning more than one species:")
    for nm, sps in sorted(per_name.items()):
        if len(sps) > 1:
            print(f"  {nm}: {', '.join(sorted(sps))}")
    for want in a.named:
        hit = [(sp, len(v)) for sp, v in per_species.items() if want.lower() in sp.lower()]
        for sp, k in hit:
            print(f"  named in the paper: {sp} carries {k} TELSVirus names")
    print(f"distinct NCBI species over {len(accs):,} viral-database accessions: {len(per_species)}")


def gradient_viral_share(a):
    """Note S2: at each similarity floor of the DNA-fragment gradient, the share of a subset's
    fragments that are viral rather than host."""
    import collections
    per_floor = collections.defaultdict(list)
    for d in a.chain_dirs:
        for f in sorted(glob.glob(os.path.join(d, "ch_*", "selected_founders.txt"))):
            floor = re.search(r"ch_y([0-9.]+)_s", f)
            if not floor:
                continue
            n = v = 0
            with open(f) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    c = line.rstrip("\n").split("\t")
                    # the file appends a pairwise-similarity block after the fragment table,
                    # so count only rows whose ftype is an actual fragment class
                    if len(c) < 2 or c[1] not in ("BG", "TELSEQ"):
                        continue
                    n += 1
                    v += c[1] == "TELSEQ"
            if n:
                per_floor[float(floor.group(1))].append(100.0 * v / n)
    print(f"{'floor':>8}{'subsets':>9}{'mean viral %':>14}{'min':>8}")
    for fl in sorted(per_floor):
        xs = per_floor[fl]
        print(f"{fl:>8.3f}{len(xs):>9}{sum(xs)/len(xs):>14.1f}{min(xs):>8.1f}")


def ablation_group_counts(a):
    """Note S7: how the number of duplicate groups and the largest group change when one partitioner
    is replaced. Counts groups of two or more reads in each run's clusters.json."""
    def counts(p):
        cl = json.load(open(p))
        sizes = [len(v) for k, v in cl.items() if str(k) != "-1" and len(v) > 1]
        return len(sizes), (max(sizes) if sizes else 0)
    print(f"{'variant':<12}{'dataset':<10}{'accuracy':<10}{'groups':>10}{'vs baseline':>13}"
          f"{'largest':>10}{'vs base':>10}")
    deltas, grew = [], []
    for root in a.roots:
        ds = os.path.basename(os.path.dirname(root))
        base = {}
        for acc in a.accs:
            p = os.path.join(root, "baseline", f"{acc}_clusters.json")
            if os.path.exists(p):
                base[acc] = counts(p)
        if not base:
            print(f"NO INPUT: no baseline clusters.json under {root}")
            continue
        for v in a.variants:
            for acc in a.accs:
                p = os.path.join(root, v, f"{acc}_clusters.json")
                if not os.path.exists(p) or acc not in base:
                    continue
                g, mx = counts(p)
                bg, bmx = base[acc]
                d = 100.0 * (g - bg) / bg
                print(f"{v:<12}{ds:<10}{acc:<10}{g:>10,}{d:>12.1f}%{mx:>10,}{mx-bmx:>+10,}")
                if v == a.claim_variant:
                    deltas.append(d)
                    grew.append(mx > bmx)
    if deltas:
        print(f"\n{a.claim_variant}: groups fell by {-max(deltas):.0f}--{-min(deltas):.0f}%"
              f"; largest group grew in {sum(grew)} of {len(grew)} runs")


def note_s10_composition(a):
    """Note S10: how the simulated DNA fragments are distributed over viruses and accessions."""
    import collections
    per_virus, acc_per_virus = collections.Counter(), collections.defaultdict(set)
    name = {}
    if os.path.exists(a.strain_db):
        for line in open(a.strain_db):
            c = line.rstrip("\n").split("\t")
            if len(c) >= 2:
                name[c[0].split(".")[0]] = c[1].strip()
    total = 0
    for r in rows(a.founders):
        if r.get("ftype") != "TELSEQ":
            continue
        total += 1
        v = name.get(r["seq_id"].split(".")[0], r["seq_id"])
        per_virus[v] += 1
        acc_per_virus[v].add(r["seq_id"])
    print(f"viral fragments: {total:,}  over {len(per_virus)} virus names")
    for v, n in per_virus.most_common(a.top):
        print(f"  {n:>7,} ({100.0*n/total:>4.1f}%)  {len(acc_per_virus[v]):>5} accessions  {v}")
    if not a.groups:
        return
    print("\ngrouped (a virus is counted once per group its name matches):")
    for label, pats in (g.split("=", 1) for g in a.groups):
        hits = [v for v in per_virus if any(re.search(x, v, re.I) for x in pats.split("|"))]
        n = sum(per_virus[v] for v in hits)
        accs = set().union(*(acc_per_virus[v] for v in hits)) if hits else set()
        print(f"  {n:>7,} ({100.0*n/total:>4.1f}%)  {len(accs):>5} accessions  "
              f"{label} [{len(hits)} names]")


# Table 2 of the TELSVirus study (Meneguzzi et al. 2025, doi 10.1093/molbev/msaf261, p. 10):
# genome fraction (%) and coverage depth (reads) for PRRSV accession MN073106 across the nine
# serial dilutions of one of the three PRRSV-positive serum samples. Transcribed from the
# published table; the non-monotonic depths at dilutions 7-9 (24, 109, 180) are as published.
TELSVIRUS_TABLE2 = {1: (100.0, 5420), 2: (100.0, 5248), 3: (100.0, 4941), 4: (100.0, 4669),
                    5: (99.8, 3277), 6: (88.2, 415), 7: (98.8, 24), 8: (98.3, 109), 9: (98.5, 180)}


def telsvirus_table2(a):
    """Note S9, soft-clip cutoff: whether our scoring at a soft-clip cutoff of 1.0 reproduces
    Table 2 of the TELSVirus study, and how far the TELSVirus default of 0.5 moves it."""
    if not os.path.exists(a.compare):
        print(f"NO INPUT: {a.compare} (run slurm/serum/titrations_sftclp05.sh)")
        return
    ours = {}
    for r in rows(a.compare):
        if r["titration"] != a.rep or r["arm"] != a.arm:
            continue
        d = int(r["barcode"].replace("bc", ""))
        ours[d] = (float(r["gf_10"]), float(r["depth_10"]), float(r["gf_05"]), float(r["depth_05"]))
    if not ours:
        print(f"NO INPUT: no {a.arm} rows for {a.rep} in {a.compare}")
        return
    print(f"replicate {a.rep} ({a.arm}) against Table 2 of the TELSVirus study")
    print(f"{'dil':>4}{'pub gf':>8}{'our gf':>8}{'d pts':>7}"
          f"{'pub depth':>11}{'our depth':>11}{'d %':>8}{'  gf@0.5':>9}{'depth@0.5':>11}")
    dep_pct, gf_pts = [], []
    for d in sorted(TELSVIRUS_TABLE2):
        pgf, pdep = TELSVIRUS_TABLE2[d]
        if d not in ours:
            print(f"{d:>4}{pgf:>8.1f}{'--':>8}{'--':>7}{pdep:>11,}{'  (not scored)':>30}")
            continue
        gf, dep, gf5, dep5 = ours[d]
        dp = 100.0 * (dep - pdep) / pdep
        gp = gf - pgf
        dep_pct.append(abs(dp)); gf_pts.append(abs(gp))
        print(f"{d:>4}{pgf:>8.1f}{gf:>8.2f}{gp:>+7.2f}{pdep:>11,}{dep:>11.2f}{dp:>+8.2f}"
              f"{gf5:>9.2f}{dep5:>11.2f}")
    for lab, xs, unit in (("depth", dep_pct, "%"), ("genome fraction", gf_pts, " points")):
        for thr in a.thresholds:
            print(f"  {lab} within {thr}{unit}: {sum(x <= thr + 1e-9 for x in xs)} of {len(xs)} points"
                  f" (largest difference {max(xs):.2f}{unit})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("serum-spearman")
    p.add_argument("--read-metrics", nargs="+", dest="read_metrics",
                   default=[f"{D}/results/read_metrics_split/read_metrics.tsv",
                            f"{D}/results/read_metrics_fastdup/read_metrics.tsv"])
    p.set_defaults(fn=serum_spearman)

    p = sub.add_parser("catchall-bins")
    p.add_argument("--globs", nargs="+", default=None)
    p.set_defaults(fn=catchall_bins)

    p = sub.add_parser("prrsv-refset")
    p.add_argument("--fasta", default=f"{D}/resources/all_prrsv.genomes.fna")
    p.add_argument("--panel", default=f"{D}/resources/allvirusgenomes_poly-a_removed_hand_edit.fasta")
    p.set_defaults(fn=prrsv_refset)

    p = sub.add_parser("fig4-outliers")
    p.add_argument("--per-cluster", dest="per_cluster",
                   default=f"{D}/results/consensus_accuracy_v2_crop0/per_cluster.tsv")
    p.add_argument("--scope", default="on-target")
    p.add_argument("--floor", type=float, default=0.7)
    p.set_defaults(fn=fig4_outliers)

    p = sub.add_parser("table-s9")
    p.add_argument("--oral-dir", dest="oral_dir", default=f"{D}/results/oral_samples")
    p.set_defaults(fn=table_s9)

    p = sub.add_parser("search-cost")
    p.add_argument("--jobs", nargs="+", default=None)
    p.set_defaults(fn=search_cost)

    p = sub.add_parser("telsvirus-names")
    p.add_argument("--species-map", dest="species_map",
                   default=f"{D}/results/experiments/oral/species_map/species_map.tsv")
    p.add_argument("--panel", default=f"{D}/resources/allvirusgenomes_poly-a_removed_hand_edit.fasta",
                   help="restrict to the viral database's accessions (the paper's 58,221)")
    p.add_argument("--named", nargs="+", default=["influenzae", "alphagastro", "rabies"])
    p.set_defaults(fn=telsvirus_names)

    p = sub.add_parser("gradient-viral-share")
    p.add_argument("--chain-dirs", nargs="+", dest="chain_dirs", default=None)
    p.set_defaults(fn=gradient_viral_share)

    p = sub.add_parser("ablation-group-counts")
    p.add_argument("--roots", nargs="+",
                   default=[f"{os.path.dirname(D)}/Duplo-ablations/results/ablations_crop0/{s}/duplo"
                            for s in ("s2026", "s2027", "s2028")])
    p.add_argument("--variants", nargs="+", default=["seq_leiden", "anchor_cc"])
    p.add_argument("--claim-variant", dest="claim_variant", default="anchor_cc",
                   help="the variant the Note S7 group-count range is quoted for "
                        "(single linkage in the endpoint filter)")
    p.add_argument("--accs", nargs="+", default=["acc090", "acc095", "acc099"])
    p.set_defaults(fn=ablation_group_counts)

    p = sub.add_parser("telsvirus-table2")
    p.add_argument("--compare",
                   default=f"{D}/results/experiments/titrations/sftclp05_20261011/sftclp05_vs_10.tsv")
    p.add_argument("--rep", default="apr07", help="the replicate that corresponds to Table 2")
    p.add_argument("--arm", default="pre_dedup", help="Table 2 is scored before deduplication")
    p.add_argument("--thresholds", nargs="+", type=float, default=[0.6, 0.7])
    p.set_defaults(fn=telsvirus_table2)

    p = sub.add_parser("note-s10-composition")
    p.add_argument("--founders", default=f"{os.environ.get('DATA_DIR', os.path.dirname(D) + '/data')}/Synth_heldout_s2026/founders.tsv")
    p.add_argument("--strain-db", dest="strain_db", default=f"{D}/resources/strain_db.tsv")
    p.add_argument("--top", type=int, default=8)
    p.add_argument("--groups", nargs="+",
                   default=["influenza A=^Influenza A", "rotavirus A=^Rotavirus A",
                            "porcine adenoviruses=^Porcine adenovirus"],
                   help="LABEL=regex|regex aggregates over the per-strain names")
    p.set_defaults(fn=note_s10_composition)

    a = ap.parse_args()
    if a.cmd == "search-cost" and not a.jobs:
        a.jobs = [("consensus sequences (56 chunks)", "51600984"), ("raw member reads", "51600983")]
    elif a.cmd == "search-cost":
        a.jobs = [(j, j) for j in a.jobs]
    if a.cmd == "gradient-viral-share" and not a.chain_dirs:
        dd = os.environ.get("DATA_DIR", os.path.dirname(D) + "/data")
        a.chain_dirs = [f"{dd}/Synth_heldout_s2026_chain", f"{dd}/Synth_heldout_s2026_chain_ext"]
    if a.cmd == "catchall-bins" and not a.globs:
        a.globs = [("enrich-viral (simulated)", f"{D}/results/heldout/s*/crop0/full_1m_duplo/*/acc0*_length_bins.log"),
                   ("dilution series", f"{D}/results/titrations/*/bc*_length_bins.log"),
                   ("oral fluid", f"{D}/results/oral_samples/*_length_bins.log")]
    elif a.cmd == "catchall-bins":
        a.globs = [(g, g) for g in a.globs]
    a.fn(a)


if __name__ == "__main__":
    main()
