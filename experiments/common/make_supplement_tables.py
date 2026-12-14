#!/usr/bin/env python3
"""Build every supplementary data table from the result files, write each one between its markers in
the paper's additional-file-2.tex (--tex; default $PAPER_DIR/additional-file-2.tex, PAPER_DIR
defaulting to the manuscript's Overleaf clone next to this repository, ../6907c2b0a70a4aa1298490c7),
then publish every table of that file as Additional file 2 (Genome Biology's convention: tables as
XLSX, not in the PDF supplement): Additional_file_2.xlsx, one sheet per table with the caption's first
sentence as its title and the rest as its description, plus additional-file-2/ (one TSV per table,
manifest.tsv, notes.txt) that experiments/common/export_xlsx.py can turn back into the same workbook.

    % AUTO-BEGIN <name>
    ...replaced on every run...
    % AUTO-END <name>

Prose in the .tex is never touched; only the blocks between markers are. A block whose source is
missing is left as it was and reported, so a partial rerun cannot blank a table.

    python3 experiments/common/make_supplement_tables.py            # rewrite the blocks
    python3 experiments/common/make_supplement_tables.py --check    # report differences only
    python3 experiments/common/make_supplement_tables.py --only table-s31   # one block
    python3 experiments/common/make_supplement_tables.py --only none        # only re-export the XLSX

Sources (paths relative to the directory holding Duplo/ and Duplo-ablations/):
  benchmark      Duplo/results/heldout/s{2026,2027,2028}/full_1m/{loose,moderate,strict}/SCORES.tsv
  coordinate     Duplo/results/heldout/s*/markdup_hostref/SCORES_hostref.tsv (viral panel + host,
                 the complete reference of the paper; full_1m/*/SCORES.tsv holds a viral-only run
                 of the same markers, which the paper does not report)
  degradation    Duplo-ablations/results/degraded_reference/Synth_heldout_s*/{DEGRADED,PANELS}.tsv
  bound          Duplo-ablations/results/sequence_ceiling/Synth_heldout_s*/ceiling.tsv
  ablations      Duplo-ablations/results/{ablations/Synth_heldout_s2026,ablations_s2027,ablations_s2028}/ABLATIONS.tsv
  false pairs    Duplo-ablations/results/diagnosis/s*_moderate.tsv (+ s2026_moderate_related080.tsv)
  consensus      Duplo-ablations/results/consensus_accuracy_v2/per_cluster.tsv (headline scoring)
                 Duplo-ablations/results/consensus_accuracy_v3/per_cluster.tsv (cropped-target rescoring)
  serum reads    Duplo/results/read_metrics_split/read_metrics.tsv (reads aligned to MN073106.1;
                 slurm/serum/read_metrics.sh)
  real consensus Duplo/results/consensus_vs_members_ed/{*_per_cluster.tsv,*_summary.tsv} (Equation 2 identity;
                 slurm/serum/consensus_vs_members_ed.sh)
  serum          Duplo/results/experiments/titrations/uncapped/uncapped.tsv (every arm, no depth cap;
                 slurm/serum/titrations_uncapped.sh);
                 Duplo/results/picard_singleref/start_saturation/start_saturation.tsv
  fixed ref      Duplo/results/haplotypes_fixedref/stability_full.tsv (fixedref_stability.py on the
                 full-output arms of slurm/haplotypes/rvhaplo_fixedref_full.sh)
"""
import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

# This repository and the ablations worktree, side by side by default; override with DUPLO_REPO and
# ABLATIONS_REPO.
D = os.environ.get("DUPLO_REPO", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
A = os.path.join(os.environ.get("ABLATIONS_REPO", os.path.join(os.path.dirname(D), "Duplo-ablations")), "results")


def M(sub):
    """Results of a job on the main branch: this repository's results/<sub>, or the ablations
    worktree's, where the paper's runs wrote them."""
    own = os.path.join(D, "results", sub)
    return own if os.path.exists(own) else os.path.join(A, sub)
# The manuscript is edited in its Overleaf git clone, beside this repository (paper/hpg/ is retired).
PAPER = os.environ.get("PAPER_DIR", os.path.join(os.path.dirname(D), "6907c2b0a70a4aa1298490c7"))
# The tables are Additional file 2 (XLSX, Genome Biology's convention): typeset in additional-file-2.tex,
# which the PDF supplement (supplementary.tex, Additional file 1) does not include.
TEX = os.path.join(PAPER, "additional-file-2.tex")
WORKBOOK_TITLE = "Additional file 2: Supplementary Tables S1–S12 for “Duplo: Reference-Free Deduplication for Long Reads”"
LIBS = [("s2026", 1), ("s2027", 2), ("s2028", 3)]
ACCS = ["acc090", "acc095", "acc099"]
ACC_HDR = r"0.9 & 0.95 & 0.99"   # dataset suffixes (enrich-viral-N-0.9 ...); no "accuracy" (R13, 2026-12-03)
ACC_LABEL = {"acc090": "0.9", "acc095": "0.95", "acc099": "0.99"}
NAMES = {  # SCORES method -> label, in table order
    "Duplo": r"\textbf{\ours}", "TLS-BLAT": "TELSVirus",
    "picard": "MarkDuplicates", "samtools": "markdup", "FastDup": "FastDup",   # R9 (2026-12-03): short names
    "pbmarkdup": r"pbmarkdup", "FASTX": "FASTX Collapser", "CD-HIT-DUP": "CD-HIT-DUP",
    "seqkit": r"seqkit rmdup", "Clumpify": "BBTools Clumpify", "Dedupe": "BBTools Dedupe", "TrieDedup": "TrieDedup",
    "dupaway": "Fastq-dupaway",
}
COORD = ["picard", "samtools", "FastDup"]
EXACT = ["FASTX", "CD-HIT-DUP", "seqkit", "Clumpify", "Dedupe", "TrieDedup", "dupaway"]
TUNABLE = ["Duplo", "TLS-BLAT", "CD-HIT-DUP", "Clumpify", "dupaway"]
SCOPE = {"overall": "all reads", "viral": "on-target (viral) reads", "background": "off-target (host) reads"}


def num(v, nd=3):
    """'--' for undefined (NaN: the tool removed nothing), 'n/a' for not scored (NA)."""
    if isinstance(v, str):
        return "n/a" if v == "NA" else ("--" if v.lower() == "nan" else v)
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "--"
    return f"{v:.{nd}f}"


def read_scores(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def crop0(s, duplo_path, tls_path=None):
    """All simulated results use crop_len=0 (simulated reads carry no barcodes or primers): replace the
    Duplo rows, and the TELSVirus rows when a crop-0 TELSVirus run exists, with those of the crop-0 runs
    (crop0_full1m.sh, crop0_full1m_tls.sh, crop0_mixed_strands.sh). Other methods do not crop."""
    swap = [("Duplo", duplo_path)] + ([("TLS-BLAT", tls_path)] if tls_path is not None else [])
    for method, path in swap:
        c = read_scores(path) if not isinstance(path, pd.DataFrame) else path
        c = c[c.method == method]
        if c.empty:
            raise SystemExit(f"no {method} rows in {path}")
        s = pd.concat([s[s.method != method], c[s.columns.intersection(c.columns)]], ignore_index=True)
    return s


def crop0_paths(lib, setting):
    base = f"{D}/results/heldout/{lib}/crop0/full_1m"
    tls = f"{base}/moderate/SCORES_tls.tsv" if setting == "moderate" else None
    return f"{base}/{setting}/SCORES.tsv", tls


def dupclass(s, path):
    """Duplicate classification (2026-12-01) in place of the retain-one duplicate removal metric: the read_P/R/F1
    columns of every method get its dup_P/R/F1 from a score_dup_class.py file (same groups, so pair_* equal the
    published values). A method without groups there gets NA (Clumpify: see clumpify())."""
    d = read_scores(path).set_index(["accuracy", "scope", "method"])
    s = s.copy()
    for col in ("P", "R", "F1"):
        s[f"read_{col}"] = [d.loc[(a, sc, m), f"dup_{col}"] if (a, sc, m) in d.index else "NA"
                            for a, sc, m in zip(s.accuracy, s.scope, s.method)]
    return s


def clumpify(s, lib, setting):
    """Clumpify's duplicate and pairwise classification, from the groups it prints with printduplicates=t
    (slurm/synthetic/clumpify_groups.sh, 2026-12-07); the full_1m scores have none for it."""
    d = read_scores(f"{D}/results/clumpify_groups/SCORES.tsv")
    d = d[(d.dataset == f"forward_{lib}") & (d.setting == setting)].set_index(["accuracy", "scope"])
    s = s.copy()
    for i in s.index[s.method == "Clumpify"]:
        r = d.loc[(s.at[i, "accuracy"], s.at[i, "scope"])]
        for col in ("P", "R", "F1"):
            s.at[i, f"read_{col}"], s.at[i, f"pair_{col}"] = r[f"dup_{col}"], r[f"pair_{col}"]
    return s


def dedupe(s, lib, setting):
    """BBTools Dedupe (dedupe.sh) at its defaults (slurm/synthetic/dedupe_bench.sh, 2026-12-10), groups from
    mergenames=t; only the default setting is reported. Appends its rows (the full_1m scores have none)."""
    if setting != "moderate":
        return s
    d = read_scores(f"{D}/results/dedupe_sh/SCORES.tsv")
    d = d[(d.dataset == f"forward_{lib}") & (d.setting == "default")].drop_duplicates(["accuracy", "scope"], keep="last")
    rows = [{"accuracy": r.accuracy, "scope": r.scope, "method": "Dedupe",
             **{f"read_{c}": getattr(r, f"dup_{c}") for c in ("P", "R", "F1")},
             **{f"pair_{c}": getattr(r, f"pair_{c}") for c in ("P", "R", "F1")}} for r in d.itertuples()]
    assert len(rows) == 9, (lib, len(rows))
    return pd.concat([s[s.method != "Dedupe"], pd.DataFrame(rows)], ignore_index=True)


def scores(lib, setting):
    s = crop0(read_scores(f"{D}/results/heldout/{lib}/full_1m/{setting}/SCORES.tsv"), *crop0_paths(lib, setting))
    if setting == "moderate":
        h = read_scores(f"{D}/results/heldout/{lib}/markdup_hostref/SCORES_hostref.tsv")
        s = pd.concat([s[~s.method.isin(COORD)], h])
        # Tables S1-S4: duplicate classification (slurm/synthetic/score_dup_class.sh, 2026-12-01)
        s = dupclass(s, f"{D}/results/heldout/{lib}/dupclass/SCORES_dupclass_complete.tsv")
        s = clumpify(s.reset_index(drop=True), lib, setting)
        s = dedupe(s, lib, setting)
    return s


def get(s, acc, scope, method, col):
    r = s[(s.accuracy == acc) & (s.scope == scope) & (s.method == method)]
    if r.empty:
        return None
    v = r.iloc[0][col]
    return v if v in ("NA",) else float(v)


def fl(v):
    return v if isinstance(v, float) else np.nan


# --------------------------------------------------------------------------- tables S2-S4
PRF_HEAD = (r"\toprule" "\n"
            r"& \multicolumn{3}{c}{\textbf{Precision}} & \multicolumn{3}{c}{\textbf{Recall}} & \multicolumn{3}{c}{\textbf{$F_1$-score}} \\" "\n"
            r"\cmidrule(lr){2-4} \cmidrule(lr){5-7} \cmidrule(lr){8-10}" "\n"
            rf"\textbf{{Method}} & {ACC_HDR} & {ACC_HDR} & {ACC_HDR} \\" "\n")


def prf_rows(s, scope, level, methods, labels=None, bold_best=True):
    cols = [f"{level}_P", f"{level}_R", f"{level}_F1"]
    best = {}
    if bold_best:
        for a in ACCS:
            f = [fl(get(s, a, scope, m, cols[2])) for m in methods]
            best[a] = np.nanmax(f) if not all(np.isnan(f)) else None
    out = []
    for m in methods:
        cells = []
        for c in cols:
            for a in ACCS:
                v = get(s, a, scope, m, c)
                t = num(v)
                if bold_best and c == cols[2] and isinstance(v, float) and best[a] is not None \
                        and round(v, 3) == round(best[a], 3):
                    t = rf"\textbf{{{t}}}"
                cells.append(t)
        out.append(f"{(labels or NAMES)[m]} & " + " & ".join(cells) + r" \\")
    return "\n".join(out)


REDUCED_LABEL = {m: NAMES[m] + ", reduced viral database" for m in COORD}


def reduced(lib):
    """MarkDuplicates, markdup, and FastDup on the viral database without the dataset's source genomes
    (score_dup_class.sh, 2026-12-01: SCORES_dupclass_reduced.tsv), in the read_* / pair_* columns."""
    d = read_scores(f"{D}/results/heldout/{lib}/dupclass/SCORES_dupclass_reduced.tsv")
    return d.rename(columns={f"dup_{c}": f"read_{c}" for c in ("P", "R", "F1")})


def table_full(lib, n, scope):
    s, r = scores(lib, "moderate"), reduced(lib)
    methods = list(NAMES)
    body = [PRF_HEAD, r"\midrule", r"\multicolumn{10}{l}{\textit{Duplicate classification}} \\", r"\midrule",
            prf_rows(s, scope, "read", methods), prf_rows(r, scope, "read", COORD, REDUCED_LABEL, bold_best=False),
            r"\midrule", r"\multicolumn{10}{l}{\textit{Pairwise classification}} \\", r"\midrule",
            prf_rows(s, scope, "pair", methods), prf_rows(r, scope, "pair", COORD, REDUCED_LABEL, bold_best=False),
            r"\bottomrule"]
    return tabx(body, 9)


def tabx(body, ncols, first=r">{\raggedright\arraybackslash}X"):
    return ("\\begin{tabularx}{\\textwidth}{" + first + " *{" + str(ncols) + "}{c}}\n"
            + "\n".join(body) + "\n\\end{tabularx}")


# --------------------------------------------------------------------------- table S1
def table_s1():
    rows = [r"\toprule",
            r"& & \multicolumn{3}{c}{\textbf{Duplicate classification $F_1$}} & \multicolumn{3}{c}{\textbf{Pairwise classification $F_1$}} \\",
            r"\cmidrule(lr){3-5} \cmidrule(lr){6-8}",
            rf"\textbf{{Method}} & \textbf{{Reads}} & {ACC_HDR} & {ACC_HDR} \\"]
    for lib, n in LIBS:
        s = scores(lib, "moderate")
        deg = pd.read_csv(f"{M('degraded_reference')}/Synth_heldout_{lib}/DEGRADED.tsv", sep="\t")
        ceil = pd.read_csv(f"{M('sequence_ceiling')}/Synth_heldout_{lib}/ceiling.tsv", sep="\t")
        coll = 1 - ceil[(ceil.scope == "viral") & (ceil.ceiling == "exact")].pair_P.iloc[0]
        nsrc = SOURCES[lib]
        rows += [r"\midrule",
                 rf"\multicolumn{{8}}{{l}}{{\textit{{enrich-viral-{n} ({nsrc:,} source genomes; on-target collision rate {100*coll:.1f}\%)}}}} \\".replace(",", "{,}"),
                 r"\midrule"]
        # best F1 over the "all reads" rows, per column
        best_rows = {"Duplo": "Duplo", "coord": "picard", "TLS-BLAT": "TLS-BLAT", "pbmarkdup": "pbmarkdup"}

        def exact_best(a, lvl):
            v = [fl(get(s, a, "overall", m, f"{lvl}_F1")) for m in EXACT]
            return np.nanmax(v)

        best = {}
        for lvl in ("read", "pair"):
            for a in ACCS:
                cand = [fl(get(s, a, "overall", m, f"{lvl}_F1")) for m in best_rows.values()]
                cand.append(exact_best(a, lvl))
                best[(lvl, a)] = round(np.nanmax(cand), 3)

        def cells(getter, scope, bold):
            out = []
            for lvl in ("read", "pair"):
                for a in ACCS:
                    v = getter(a, lvl, scope)
                    t = num(v)
                    if bold and isinstance(v, float) and round(v, 3) == best[(lvl, a)]:
                        t = rf"\textbf{{{t}}}"
                    out.append(t)
            return " & ".join(out)

        def sc(m):
            return lambda a, lvl, scope: get(s, a, scope, m, f"{lvl}_F1")

        for label, m in ((r"\textbf{\ours}", "Duplo"), (r"Coordinate-based$^{a}$", "picard")):
            for i, (scope, lab) in enumerate((("overall", "all"), ("viral", "on-target"), ("background", "off-target"))):
                rows.append(f"{label if i == 0 else ''} & {lab} & {cells(sc(m), scope, scope == 'overall')} \\\\")
        red = read_scores(f"{D}/results/heldout/{lib}/dupclass/SCORES_dupclass_reduced.tsv")  # 2026-12-01
        dsc = lambda a, lvl, scope: float(red[(red.accuracy == a) & (red.scope == "viral") & (red.method == "picard")][
            "dup_F1" if lvl == "read" else "pair_F1"].iloc[0])
        rows.append(rf"Coordinate-based, sources removed$^{{c}}$ & on-target & {cells(dsc, 'viral', False)} \\")
        rows.append(rf"TELSVirus & all & {cells(sc('TLS-BLAT'), 'overall', True)} \\")
        rows.append(rf"pbmarkdup & all & {cells(sc('pbmarkdup'), 'overall', True)} \\")
        eb = lambda a, lvl, scope: exact_best(a, lvl)
        rows.append(rf"Other reference-free methods$^{{b}}$ & all & {cells(eb, 'overall', True)} \\")
    rows.append(r"\bottomrule")
    return ("\\begin{tabularx}{\\textwidth}{>{\\raggedright\\arraybackslash}X l *{6}{c}}\n"
            + "\n".join(rows) + "\n\\end{tabularx}")


# --------------------------------------------------------------------------- tables S5-S7
def table_settings(lib):
    body = [PRF_HEAD]
    for setting in ("loose", "strict"):
        s = scores(lib, setting)
        for lvl, name in (("read", "readwise"), ("pair", "pairwise")):
            body += [r"\midrule", rf"\multicolumn{{10}}{{l}}{{\textit{{{setting.capitalize()} setting, {name}}}}} \\", r"\midrule",
                     prf_rows(s, "overall", lvl, TUNABLE, bold_best=False)]
    body.append(r"\bottomrule")
    return tabx(body, 9)


# --------------------------------------------------------------------------- tables S8-S9
TIERS = [("full", "Complete database"), ("exact", "Sources removed"), ("id99", r"$\geq$99\% relatives removed"),
         ("id97", r"$\geq$97\% relatives removed"), ("id95", r"$\geq$95\% relatives removed")]


def table_degraded(lib):
    s = scores(lib, "moderate")
    deg = pd.read_csv(f"{M('degraded_reference')}/Synth_heldout_{lib}/DEGRADED.tsv", sep="\t")
    body = [PRF_HEAD]
    for lvl, name in (("read", "Readwise"), ("pair", "Pairwise")):
        body += [r"\midrule", rf"\multicolumn{{10}}{{l}}{{\textit{{{name}, on-target (viral) reads}}}} \\", r"\midrule"]
        body.append(prf_rows(s, "viral", lvl, ["Duplo"], {"Duplo": r"\textbf{\ours} (no reference)"}, bold_best=False))
        body.append(r"\multicolumn{10}{l}{Picard MarkDuplicates, viral database:} \\")
        for t, lab in TIERS:
            cells = []
            for c in ("P", "R", "F1"):
                for a in ACCS:
                    r = deg[(deg.tier == t) & (deg.accuracy == a) & (deg.scope == "viral") & (deg.method == "Picard")]
                    cells.append(num(float(r[f"{lvl}_{c}"].iloc[0])))
            body.append(rf"\quad {lab} & " + " & ".join(cells) + r" \\")
    body.append(r"\bottomrule")
    return tabx(body, 9)


def table_panels():
    rows = [r"\toprule",
            r"& & & & & & \multicolumn{3}{c}{\textbf{On-target reads unaligned (\%)}} \\",
            r"\cmidrule(lr){7-9}",
            rf"\textbf{{Condition}} & \textbf{{Threshold}} & \textbf{{Removed}} & \textbf{{Kept}} & \textbf{{Nearest (median)}} & \textbf{{No relative}} & {ACC_HDR} \\"]
    for lib, n in LIBS:
        p = pd.read_csv(f"{M('degraded_reference')}/Synth_heldout_{lib}/PANELS.tsv", sep="\t", dtype=str)
        deg = pd.read_csv(f"{M('degraded_reference')}/Synth_heldout_{lib}/DEGRADED.tsv", sep="\t")
        rows += [r"\midrule", rf"\multicolumn{{9}}{{l}}{{\textit{{enrich-viral-{n} ({SOURCES[lib]:,} source genomes)}}}} \\".replace(",", "{,}")]
        for t, lab in TIERS:
            r = p[p.tier == t].iloc[0]
            med = float(r.nearest_median)
            med_t = "n.d." if med == 0 else f"{med:.3f}"
            un = [f"{100*float(deg[(deg.tier == t) & (deg.accuracy == a) & (deg.scope == 'viral') & (deg.method == 'Picard')].frac_unmapped.iloc[0]):.1f}" for a in ACCS]
            thr = "--" if r.threshold == "-" else r.threshold
            rows.append(f"{lab} & {thr} & {int(r.removed):,} & {int(r.kept):,} & {med_t} & {int(r.sources_with_no_relative):,} & ".replace(",", "{,}") + " & ".join(un) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{lccccc ccc}\n" + "\n".join(rows) + "\n\\end{tabular}"


# --------------------------------------------------------------------------- table S10
ABL = {"s2026": "ablations/Synth_heldout_s2026", "s2027": "ablations_s2027", "s2028": "ablations_s2028"}
VARIANTS = [("baseline", "Single linkage", "Leiden-CPM"), ("seq_leiden", "Leiden-CPM", "Leiden-CPM"),
            ("anchor_cc", "Single linkage", "Single linkage")]


def table_ablations():
    rows = [r"\toprule",
            r"& & \multicolumn{3}{c}{\textbf{Pairwise $F_1$}} & \multicolumn{3}{c}{\textbf{Readwise $F_1$}} & \multicolumn{3}{c}{\textbf{Largest group}} \\",
            r"\cmidrule(lr){3-5} \cmidrule(lr){6-8} \cmidrule(lr){9-11}",
            rf"\textbf{{Read graph}} & \textbf{{Anchor graph}} & {ACC_HDR} & {ACC_HDR} & {ACC_HDR} \\"]
    for lib, n in LIBS:
        t = pd.read_csv(f"{A}/{ABL[lib]}/ABLATIONS.tsv", sep="\t")
        rows += [r"\midrule", rf"\multicolumn{{11}}{{l}}{{\textit{{enrich-viral-{n}}}}} \\"]
        for v, rg, ag in VARIANTS:
            r = t[(t.scope == "overall") & (t.variant == v)].set_index("accuracy")
            cells = [num(r.loc[a, "pair_F1"]) for a in ACCS] + [num(r.loc[a, "read_F1"]) for a in ACCS] \
                + [f"{int(r.loc[a, 'max_cluster']):,}".replace(",", "{,}") for a in ACCS]
            rows.append(f"{rg} & {ag} & " + " & ".join(cells) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{ll *{9}{c}}\n" + "\n".join(rows) + "\n\\end{tabular}"


# --------------------------------------------------------------------------- table S11
TOOLS_SERUM = [("pre_dedup", "Before"), ("duplo", r"\ours"), ("blat", "TELSVirus"),
               ("picard", "MarkDuplicates"), ("samtools", "markdup")]
# pbmarkdup equals Before and is not shown; FastDup has no uncapped values. The caption says both.
REP = {"apr03": 1, "apr07": 2, "apr15": 3}


def dname(rep, bc):
    """Serum dataset name dilutions-R-D (2026-12-05): R = replicate 1-3, D = dilution 1 (bc01) to 9 (bc09)."""
    return f"dilutions-{REP.get(rep, rep)}-{int(str(bc)[2:])}"


def table_serum():
    m = pd.read_csv(f"{D}/results/experiments/titrations/uncapped/uncapped.tsv", sep="\t")
    head = " & ".join(rf"\multicolumn{{2}}{{c}}{{{lab}}}" for _, lab in TOOLS_SERUM)
    rule = " ".join(rf"\cmidrule(lr){{{2+2*i}-{3+2*i}}}" for i in range(len(TOOLS_SERUM)))
    rows = [r"\toprule", rf"& {head} \\", rule,
            r"\textbf{Dataset} & " + " & ".join(["Coverage & Depth"] * len(TOOLS_SERUM)) + r" \\"]
    for s in ("apr03", "apr07", "apr15"):
        rows += [r"\midrule"]
        for bc in sorted(m[m.Sample == s].Titration.unique()):
            cells = []
            for tool, _ in TOOLS_SERUM:
                r = m[(m.Sample == s) & (m.Titration == bc) & (m.Tool == tool)].iloc[0]
                cells += [f"{r.GenomeFrac:.2f}", f"{r.MeanDepth:,.1f}".replace(",", "{,}")]
            rows.append(f"{dname(s, bc)} & " + " & ".join(cells) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l *{" + str(2 * len(TOOLS_SERUM)) + "}{r}}\n" + "\n".join(rows) + "\n\\end{tabular}"


# --------------------------------------------------------------------------- table S12
FP = [("frac_identical", "Identical sequence"), ("frac_same_ends", "Same genome, ends within 25~bp"),
      ("frac_overlap", "Same genome, overlapping"), ("frac_same_genome", "Same genome, no overlap"),
      ("frac_related_genome", r"Different genomes, $\geq$90\% identical"),
      ("frac_unrelated", r"Different genomes, $<$90\% identical")]


def table_false_pairs():
    rows = [r"\toprule", r"& \multicolumn{3}{c}{\textbf{enrich-viral-1}} & \multicolumn{3}{c}{\textbf{enrich-viral-2}} & \multicolumn{3}{c}{\textbf{enrich-viral-3}} \\",
            r"\cmidrule(lr){2-4} \cmidrule(lr){5-7} \cmidrule(lr){8-10}",
            rf" & {ACC_HDR} & {ACC_HDR} & {ACC_HDR} \\", r"\midrule"]
    T = {lib: pd.read_csv(f"{M('diagnosis')}/{lib}_moderate.tsv", sep="\t") for lib, _ in LIBS}

    def val(lib, a, stage, col):
        t = T[lib]
        return t[(t.accuracy == a) & (t.stage == stage) & (t.scope == "viral")][col].iloc[0]

    def line(label, f):
        return label + " & " + " & ".join(f(lib, a) for lib, _ in LIBS for a in ACCS) + r" \\"

    rows.append(line("Pair precision, before filter", lambda l, a: num(val(l, a, "presplit", "pair_precision"))))
    rows.append(line("Pair precision, after filter", lambda l, a: num(val(l, a, "final", "pair_precision"))))
    rows.append(line(r"False pairs removed by filter (\%)", lambda l, a: f"{100*(1 - val(l, a, 'final', 'false_pairs')/val(l, a, 'presplit', 'false_pairs')):.0f}"))
    rows.append(line(r"True pairs kept by filter (\%)", lambda l, a: f"{100*val(l, a, 'final', 'true_pairs')/val(l, a, 'presplit', 'true_pairs'):.0f}"))
    rows += [r"\midrule", r"\multicolumn{10}{l}{\textit{Composition of false pairs after the filter (\%)}} \\"]
    for col, lab in FP:
        rows.append(line(lab, lambda l, a, col=col: f"{100*val(l, a, 'final', col):.1f}"))
    r80 = pd.read_csv(f"{M('diagnosis')}/s2026_moderate_related080.tsv", sep="\t")
    rows.append(r"\quad of which $<$80\% identical & " + " & ".join(
        f"{100*r80[(r80.accuracy == a) & (r80.stage == 'final') & (r80.scope == 'viral')].frac_unrelated.iloc[0]:.1f}" for a in ACCS)
        + " & -- & -- & -- & -- & -- & -- \\\\")
    rows += [r"\midrule", line(r"False pairs in largest 1\% of groups (\%)", lambda l, a: f"{100*val(l, a, 'final', 'fp_share_top1pct_clusters'):.0f}")]
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l *{9}{c}}\n" + "\n".join(rows) + "\n\\end{tabular}"


# --------------------------------------------------------------------------- table S13
def table_picard_singleref():
    t = pd.read_csv(f"{D}/results/picard_singleref/start_saturation/start_saturation.tsv", sep="\t")
    assert (t.ReadsOut == t.KeysOut).all() and (t.MaxReadsPerKeyOut == 1).all()
    rows = [r"\toprule", r"\textbf{Dataset} & \textbf{Aligned reads} & \textbf{Distinct keys} & \textbf{Reads kept} & \textbf{Keys / ceiling} \\", r"\midrule"]
    f = lambda x: f"{int(x):,}".replace(",", "{,}")
    for _, r in t.sort_values(["Titration", "Barcode"]).iterrows():
        rows.append(f"{dname(r.Titration, r.Barcode)} & {f(r.ReadsIn)} & {f(r.KeysIn)} & {f(r.ReadsOut)} & {r.KeysInOverCeiling:.2f} \\\\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{lrrrr}\n" + "\n".join(rows) + "\n\\end{tabular}"


# --------------------------------------------------------------------------- tables S14-S15
SIZES = ["2", "3-5", "6-20", ">20"]


def consensus_frames():
    v2 = pd.read_csv(f"{M('consensus_accuracy_v2_crop0')}/per_cluster.tsv", sep="\t")  # crop-0 clusters
    v3 = pd.read_csv(f"{M('consensus_accuracy_v3')}/per_cluster.tsv", sep="\t")
    for v in (v2, v3):
        v["cls"] = np.where(v.tied_majority == 1, "tied", np.where(v.purity == 1, "pure", "impure"))
    return v2[v2.scope == "on-target"], v3[v3.scope == "on-target"]


def table_consensus_sizes():
    v2, _ = consensus_frames()
    rows = [r"\toprule",
            r"& & \multicolumn{3}{c}{\textbf{Median identity}} & \multicolumn{3}{c}{\textbf{Consensus vs.\ best read (\%)}} \\",
            r"\cmidrule(lr){3-5} \cmidrule(lr){6-8}",
            r"\textbf{Datasets} & \textbf{Size} & \textbf{Consensus} & \textbf{Drawn read} & \textbf{Groups} & \textbf{Higher} & \textbf{Equal} & \textbf{Lower} \\"]
    p = v2[v2.cls == "pure"]
    for a in ACCS:
        rows.append(r"\midrule")
        for i, sz in enumerate(SIZES):
            g = p[(p.accuracy == a) & (p.size_bin == sz)]
            c, b = g.consensus_identity_fqorder, g.best_member_identity
            rows.append(f"{ACC_LABEL[a] if i == 0 else ''} & {sz.replace('-', '--').replace('>', '$>$')} & {c.median():.3f} & {g.random_member_identity.median():.3f} & {len(g):,} & "
                        .replace(",", "{,}") + f"{100*(c > b).mean():.0f} & {100*(c == b).mean():.0f} & {100*(c < b).mean():.0f} \\\\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{llrrrrrr}\n" + "\n".join(rows) + "\n\\end{tabular}"


def wmedian(x, w):
    if len(x) == 0:
        return np.nan
    o = np.argsort(x.values)
    x, w = x.values[o], w.values[o]
    return x[np.searchsorted(np.cumsum(w) / w.sum(), 0.5)]


def table_consensus_rescoring():
    v2, v3 = consensus_frames()
    rows = [r"\toprule", r"& & \multicolumn{3}{c}{\textbf{Infix to majority source read}} & \multicolumn{3}{c}{\textbf{Cropped majority source read}} \\",
            r"\cmidrule(lr){3-5} \cmidrule(lr){6-8}",
            rf"\textbf{{Groups}} & \textbf{{Size}} & {ACC_HDR} & {ACC_HDR} \\", r"\midrule"]
    for cls, lab in (("pure", "Pure"), ("impure", "Unique majority"), ("tied", "Tied majority")):
        for sz, szlab in (("2", "2"), ("3+", r"$\geq$3")):
            cells = []
            for v in (v2, v3):
                for a in ACCS:
                    g = v[(v.cls == cls) & (v.accuracy == a)]
                    g = g[g.size_bin == "2"] if sz == "2" else g[g.size_bin != "2"]
                    cells.append(num(wmedian(g.consensus_identity_fqorder, g.sample_weight)))
            rows.append(f"{lab} & {szlab} & " + " & ".join(cells) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{ll *{6}{c}}\n" + "\n".join(rows) + "\n\\end{tabular}"



# --------------------------------------------------------------------------- tables S16-S17
def table_serum_reads():
    """Reads aligned to MN073106.1 before and after each tool (slurm/serum/read_metrics.sh)."""
    # FastDup (added 2026-12-02) is counted in its own file by slurm/serum/read_metrics.sh (fastdup case)
    rm = pd.concat([pd.read_csv(f"{D}/results/read_metrics_split/read_metrics.tsv", sep="\t"),
                    pd.read_csv(f"{D}/results/read_metrics_fastdup/read_metrics.tsv", sep="\t")])
    arms = [("duplo", r"\ours"), ("picard", "MarkDuplicates"), ("samtools", "markdup"), ("fastdup", "FastDup"),
            ("telsvirus", "TELSVirus")]
    head = " & ".join(rf"\multicolumn{{2}}{{c}}{{{lab}}}" for _, lab in arms)
    rule = " ".join(rf"\cmidrule(lr){{{3+2*i}-{4+2*i}}}" for i in range(len(arms)))
    rows = [r"\toprule", rf"& \textbf{{Before}} & {head} \\", rule,
            r"\textbf{Dataset} & Reads & " + " & ".join([r"Reads & \shortstack{Deduplicated\\(\%)}"] * len(arms)) + r" \\"]
    f = lambda x: f"{int(x):,}".replace(",", "{,}")
    for s in ("apr03", "apr07", "apr15"):
        rows += [r"\midrule"]
        for bc in sorted(rm[(rm.titration == s) & (rm.arm == "pre_dedup")].barcode):
            g = lambda a: int(rm[(rm.arm == a) & (rm.titration == s) & (rm.barcode == bc)].reads_aligned.iloc[0])
            pre = g("pre_dedup")
            cells = [f(pre)]
            for a, _ in arms:
                n = g(a); cells += [f(n), f"{100 * (1 - n / pre):.1f}" if pre else "--"]
            rows.append(f"{dname(s, bc)} & " + " & ".join(cells) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l r *{" + str(2 * len(arms)) + "}{r}}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_consensus_real():
    """Each consensus against its own cluster's reads on MN073106.1, identity by the paper's
    Equation 2 (consensus_vs_members_ed.py)."""
    import glob
    R = f"{D}/results/consensus_vs_members_ed"
    files = glob.glob(f"{R}/*_per_cluster.tsv")
    if not files:
        raise FileNotFoundError(f"{R}/*_per_cluster.tsv")
    d = pd.concat([pd.read_csv(x, sep="\t") for x in files])
    d["diff"] = d.cons_identity - d.mean_member_identity
    s = pd.concat([pd.read_csv(x, sep="\t") for x in glob.glob(f"{R}/*_summary.tsv")])
    rows = [r"\toprule",
            r"& & \multicolumn{2}{c}{\textbf{Median identity}} & & & & \multicolumn{2}{c}{\textbf{Per point}} \\",
            r"\cmidrule(lr){3-4} \cmidrule(lr){8-9}",
            r"\textbf{Size} & \textbf{Groups} & \textbf{Consensus} & \textbf{Own reads} & \textbf{Gain} & "
            r"\textbf{Above mean (\%)} & \textbf{$\geq$ best (\%)} & \textbf{Points} & \textbf{Gain range} \\", r"\midrule"]
    for lab, lo, hi in SIZE_RANGES:
        g = d[(d["size"] >= lo) & (d["size"] <= hi)]
        x = s[(s.size_bin == lab) & (s.clusters >= 20)]
        rows.append(f"{lab.replace('-', '--').replace('>', '$>$')} & {len(g):,} & ".replace(",", "{,}")
                    + f"{g.cons_identity.median():.3f} & {g.mean_member_identity.median():.3f} & "
                    f"{g['diff'].median():+.3f} & {100 * (g['diff'] > 0).mean():.0f} & "
                    f"{100 * (g.cons_identity >= g.best_member_identity).mean():.0f} & {len(x)} & "
                    f"{x.median_paired_diff.min():+.3f} to {x.median_paired_diff.max():+.3f} \\\\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l r rr r rr r l}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_end_diversity():
    """Distinct fragment ends (5- and 10-bp windows) and identity per arm (read_metrics_split run, 2026-10-11)."""
    t = pd.read_csv(f"{D}/results/read_metrics_split/read_metrics.tsv", sep="\t")
    f = lambda x: f"{int(round(x)):,}".replace(",", "{,}")
    hdr = r"\textbf{Before} & \textbf{\ours} & \textbf{Random} & \textbf{Picard}"
    rows = [r"\toprule",
            r"& \multicolumn{4}{c}{\textbf{Distinct source reads, 5~bp}} & \multicolumn{4}{c}{\textbf{Distinct source reads, 10~bp}} & \multicolumn{3}{c}{\textbf{Median identity to MN073106.1}} \\",
            r"\cmidrule(lr){2-5} \cmidrule(lr){6-9} \cmidrule(lr){10-12}",
            rf"\textbf{{Dataset}} & {hdr} & {hdr} & \textbf{{Input}} & \textbf{{Consensus}} & \textbf{{Ungrouped}} \\"]
    for s in ("apr03", "apr07", "apr15"):
        rows += [r"\midrule"]
        for bc in sorted(t[(t.titration == s) & (t.arm == "duplo")].barcode):
            g = lambda arm, c: t[(t.arm == arm) & (t.titration == s) & (t.barcode == bc)][c].iloc[0]
            cells = []
            for w in ("w5", "w10"):
                c = f"distinct_ends_{w}"
                sub = np.mean([g(f"subsample_s{i}", c) for i in (1, 2, 3)])
                cells += [f(g("pre_dedup", c)), f(g("duplo", c)), f(sub), f(g("picard", c))]
            ids = [g(a, "identity_median") for a in ("pre_dedup", "duplo_cons", "duplo_single")]
            rows.append(f"{dname(s, bc)} & " + " & ".join(cells) + " & " + " & ".join(num(float(x)) for x in ids) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l rrrr rrrr rrr}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_rare_parent():
    """Parent survival: on-target parents left without a representative of their own, Duplo against
    the coordinate-based partition (complete reference); rare_parent_survival.py, 2026-10-12."""
    t = pd.read_csv(f"{D}/results/rare_parent/summary.tsv", sep="\t")
    accs = ["acc090", "acc095", "acc099"]
    def pct(sub):
        g = sub.groupby(["partition", "acc"])[["parents", "absorbed"]].sum()
        return {k: 100 * r.absorbed / r.parents if r.parents else float("nan") for k, r in g.iterrows()}
    def row(label, sub):
        p = pct(sub)
        cells = []
        for a in accs:
            for part in ("duplo", "coord"):
                v = p.get((part, a), float("nan"))
                cells.append("--" if v != v else f"{v:.1f}")
        return f"{label} & " + " & ".join(cells) + r" \\"
    rows = [r"\toprule",
            r"& \multicolumn{2}{c}{\textbf{0.9}} & \multicolumn{2}{c}{\textbf{0.95}} & \multicolumn{2}{c}{\textbf{0.99}} \\",
            r"\cmidrule(lr){2-3} \cmidrule(lr){4-5} \cmidrule(lr){6-7}",
            r"\textbf{Source reads} & \ours & Coord. & \ours & Coord. & \ours & Coord. \\",
            r"\midrule", r"\multicolumn{7}{l}{\textit{All on-target source reads, by dataset}} \\"]
    ov = t[t.table == "overall"]
    for lib, n in (("s2026", 1), ("s2027", 2), ("s2028", 3)):
        rows.append(row(f"enrich-viral-{n}", ov[ov.lib == lib]))
    rows += [r"\midrule", r"\multicolumn{7}{l}{\textit{By the source read's own family size (reads), pooled over datasets}} \\"]
    fs = t[t.table == "own_family_size"]
    for g in ("1", "2", "3-5", "6-20", ">20"):
        rows.append(row(g.replace("-", "--").replace(">", "$>$"), fs[fs.group == g]))
    nn = t[t.table == "nn_ani_x_ratio"].copy()
    nn["ani"] = nn.group.str.split("|").str[0]; nn["ratio"] = nn.group.str.split("|").str[1]
    rows += [r"\midrule", r"\multicolumn{7}{l}{\textit{By identity to the nearest more abundant source read, pooled over datasets}} \\"]
    for g, lab in (("<0.80", "$<$0.80"), ("0.80-0.90", "0.80--0.90"), ("0.90-0.95", "0.90--0.95"),
                   ("0.95-0.99", "0.95--0.99"), (">=0.99", "$\\geq$0.99")):
        rows.append(row(lab, nn[nn.ani == g]))
    rows += [r"\midrule", r"\multicolumn{7}{l}{\textit{Nearest more abundant source read at least 95\% identical, by how much more abundant}} \\"]
    hi = nn[nn.ani.isin(["0.95-0.99", ">=0.99"])]
    for g, lab in (("<=2x", "Up to 2$\\times$"), ("2-10x", "2--10$\\times$"), (">10x", "Over 10$\\times$")):
        rows.append(row(lab, hi[hi.ratio == g]))
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l rr rr rr}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_oracle():
    """Oracle coordinate-based grouping from the truth table (oracle_coord.py, 2026-10-13), on-target
    reads. The oracle ignores read sequence, so it is the same at every accuracy; acc090 is shown."""
    t = pd.read_csv(f"{D}/results/oracle_coord/oracle_scores.tsv", sep="\t")
    t = t[(t.scope == "viral") & (t.acc == "acc090")]
    rows = [r"\toprule",
            r"& \multicolumn{2}{c}{\textbf{5$'$ position only}} & \multicolumn{2}{c}{\textbf{Both ends}} \\",
            r"\cmidrule(lr){2-3} \cmidrule(lr){4-5}",
            r"\textbf{Dataset} & Read $F_1$ & Pair precision / $F_1$ & Read $F_1$ & Pair precision / $F_1$ \\",
            r"\midrule"]
    for lib, n in LIBS:
        c = []
        for crit in ("oracle_5prime", "oracle_both_ends"):
            r = t[(t.lib == lib) & (t.criterion == crit)].iloc[0]
            c += [f"{r.read_F1:.3f}", f"{r.pair_P:.3f} / {r.pair_F1:.3f}"]
        rows.append(f"enrich-viral-{n} & " + " & ".join(c) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l cc cc}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_both_ends():
    """Picard MarkDuplicates at its defaults (the 5' rule) and in flow mode with both ends exact, on
    on-target reads, against Duplo (moderate). Flow mode's scores are those of both_ends_coord.py's
    both_exact grouping (2026-10-13), whose marks were identical to Picard's flow-mode flags in all 18
    library, accuracy and reference combinations (picard_flow_ends.py, Jaccard 1.000, 2026-10-26);
    Picard writes no duplicate sets for unpaired reads, so its pair-level scores come from that grouping.
    The 5 bp both_w5 grouping is no longer reported (user, 2026-10-27)."""
    t = pd.read_csv(f"{D}/results/both_ends_coord/both_ends.tsv", sep="\t").drop_duplicates(
        ["library", "accuracy", "reference", "grouping"])
    cols = [("complete", "5prime"), ("complete", "both_exact"), ("sources_removed", "5prime"),
            ("sources_removed", "both_exact")]
    rows = [r"\toprule",
            r"& & \multicolumn{2}{c}{\textbf{Complete reference}} & \multicolumn{2}{c}{\textbf{Sources removed}} \\",
            r"\cmidrule(lr){3-4} \cmidrule(lr){5-6}",
            r"\textbf{Dataset} & \textbf{\ours} & Default & Flow mode & Default & Flow mode \\",
            r"\midrule"]
    for level, col in (("Read", "read_F1"), ("Pair", "pair_F1")):
        rows.append(rf"\multicolumn{{6}}{{l}}{{\textit{{{level}wise $F_1$}}}} \\")
        for lib, n in LIBS:
            for ai, acc in enumerate(("acc090", "acc095", "acc099")):
                s = pd.read_csv(crop0_paths(lib, "moderate")[0], sep="\t")  # Duplo, crop 0
                dup = s[(s.accuracy == acc) & (s.scope == "viral") & (s.method == "Duplo")].iloc[0][col]
                c = [f"{dup:.3f}"]
                for ref, grp in cols:
                    r = t[(t.library == lib) & (t.accuracy == acc) & (t.reference == ref) & (t.grouping == grp)]
                    c.append(f"{r.iloc[0][col]:.3f}")
                rows.append(f"enrich-viral-{n}-{ACC_LABEL[acc]} & " + " & ".join(c) + r" \\")
        if level == "Read":
            rows.append(r"\midrule")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l c cc cc}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_sensitivity():
    """One parameter at a time on library 1 (Duplo-ablations run_sensitivity.sh, 2026-10-14 to 17), on-target
    reads, with the bin cap M and representatives K and their split families and wall time."""
    base = f"{A}/sensitivity"
    runs = [("delta", "baseline", r"Default ($\delta=0.30$, $\varphi_{\text{end}}=0.70$)")]
    runs += [("delta_low", "d015", r"$\delta=0.15$"), ("delta_low", "d0175", r"$\delta=0.175$")]
    runs += [("delta", f"d0{v}", rf"$\delta={v/100:.2f}$") for v in (20, 25, 35, 40)]
    runs += [("endpoint", f"e0{v}", rf"$\varphi_{{\text{{end}}}}={v/100:.2f}$") for v in (60, 65, 75, 80)]
    tabs = {k: pd.read_csv(f"{base}/{k}_s2026/SCORES.tsv", sep="\t") for k in ("delta", "delta_low", "endpoint")}
    rows = [r"\toprule",
            r"& \multicolumn{3}{c}{\textbf{Readwise $F_1$}} & \multicolumn{3}{c}{\textbf{Pairwise $F_1$}} \\",
            r"\cmidrule(lr){2-4} \cmidrule(lr){5-7}",
            r"\textbf{Run} & 0.9 & 0.95 & 0.99 & 0.9 & 0.95 & 0.99 \\",
            r"\midrule"]
    for job, var, lab in runs:
        t = tabs[job]
        t = t[(t.scope == "viral") & (t.variant == var)].set_index("accuracy")
        c = [f"{t.loc[a, 'read_F1']:.3f}" for a in ("acc090", "acc095", "acc099")]
        c += [f"{t.loc[a, 'pair_F1']:.3f}" for a in ("acc090", "acc095", "acc099")]
        rows.append(lab + " & " + " & ".join(c) + r" \\")
        if var in ("baseline", "d040"):
            rows.append(r"\midrule")
    # Bin cap M and representatives K (sweep_bins_reps_s2026, 2026-10-17): F1, then split families and
    # wall time against the fresh default run of the same job (same node, 10 cores).
    br = f"{base}/bins_reps_s2026"
    mk = [("bin20k", r"$M=20{,}000$"), ("bin80k", r"$M=80{,}000$"), ("k4", r"$K=4$"), ("k16", r"$K=16$")]
    sc = pd.read_csv(f"{br}/SCORES.tsv", sep="\t")
    rows.append(r"\midrule")
    for var, lab in mk:
        t = sc[(sc.scope == "viral") & (sc.variant == var)].set_index("accuracy")
        c = [f"{t.loc[a, 'read_F1']:.3f}" for a in ("acc090", "acc095", "acc099")]
        c += [f"{t.loc[a, 'pair_F1']:.3f}" for a in ("acc090", "acc095", "acc099")]
        rows.append(lab + " & " + " & ".join(c) + r" \\")
    sp = pd.read_csv(f"{br}/split_families.tsv", sep="\t")
    sp = sp[sp.family_size == "all"]
    tm = pd.read_csv(f"{br}/timing.tsv", sep="\t")
    rows += [r"\midrule",
             r"& \multicolumn{3}{c}{\textbf{Families split (\%)}} & \multicolumn{3}{c}{\textbf{Wall time (h)}} \\",
             r"\cmidrule(lr){2-4} \cmidrule(lr){5-7}",
             r"\textbf{Run} & 0.9 & 0.95 & 0.99 & 0.9 & 0.95 & 0.99 \\", r"\midrule"]
    for var, lab in [("baseline", r"Default ($M=40{,}000$, $K=8$)")] + mk:
        c = [f"{sp[(sp.partition == var) & (sp.acc == a)].iloc[0].split_pct:.1f}" for a in ("acc090", "acc095", "acc099")]
        c += [f"{tm[(tm.run == var) & (tm.acc == a)].iloc[0].wall_s / 3600:.1f}" for a in ("acc090", "acc095", "acc099")]
        rows.append(lab + " & " + " & ".join(c) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l ccc ccc}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_quality_filter():
    """Serum depth and genome coverage with samtools mpileup's base-quality filter at its default
    (min-BQ 13, as in Tables S11 and S19) and off (min-BQ 0), from serum_quality_filter.sh
    (2026-10-17). Duplo against Picard MarkDuplicates at every dilution point."""
    t = pd.read_csv(f"{D}/results/experiments/titrations/quality_filter/quality_filter.tsv", sep="\t")
    reps = (("apr03", "1"), ("apr07", "2"), ("apr15", "3"))
    rows = [r"\toprule",
            r"& \multicolumn{2}{c}{\textbf{Depth ratio, capped}} & \multicolumn{2}{c}{\textbf{Depth ratio, uncapped}} & \multicolumn{2}{c}{\textbf{Genome coverage, Q0 (\%)}} \\",
            r"\cmidrule(lr){2-3} \cmidrule(lr){4-5} \cmidrule(lr){6-7}",
            r"\textbf{Dataset} & Q13 & Q0 & Q13 & Q0 & \ours & MarkDuplicates \\", r"\midrule"]
    def val(rep, bc, arm, cap, q, col):
        r = t[(t.replicate == rep) & (t.dilution == bc) & (t.arm == arm) & (t["cap"] == cap) & (t.min_bq == q)]
        return float(r.iloc[0][col])
    for rep, n in reps:
        for bc in sorted(t[t.replicate == rep].dilution.unique()):
            c = []
            for cap in (8000, 0):
                for q in (13, 0):
                    c.append(f"{val(rep, bc, 'duplo', cap, q, 'mean_depth') / val(rep, bc, 'picard', cap, q, 'mean_depth'):.2f}")
            c += [f"{val(rep, bc, a, 8000, 0, 'genome_frac'):.2f}" for a in ("duplo", "picard")]
            rows.append(f"{dname(rep, bc)} & " + " & ".join(c) + r" \\")
        if n != "3":
            rows.append(r"\midrule")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l cc cc cc}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_haplotypes_full():
    """Haplotypes and variable sites RVHaplo reported on the fixed reference MN073106.1, from each
    tool's full output and the reads before deduplication (slurm/haplotypes/rvhaplo_fixedref_full.sh and
    fixedref_stability.py, 2026-10-21; main-text Figure 6). A point whose run has not finished is "--";
    arms without any finished point are left out."""
    t = pd.read_csv(f"{D}/results/haplotypes_fixedref/stability_full.tsv", sep="\t")
    # A finished run is "ok", or "failed"/"no_result:<reason>" when RVHaplo reconstructed no haplotype
    # (fixedref_stability.py relabeled "failed" as "no_result:*" on 2026-10-27).
    t = t[t.status.eq("ok") | t.status.str.startswith(("failed", "no_result"))]
    # TELSVirus and pbmarkdup are left out: they barely deduplicated (user, 2026-10-26).
    arms = [a for a in (("pre_dedup", "Before"), ("duplo", r"\ours"), ("picard", "Picard"),
                        ("samtools", "SAMtools"))
            if (t.arm == a[0]).any()]
    n = 1 + 2 * len(arms)
    rows = [r"\toprule", "& " + " & ".join(rf"\multicolumn{{2}}{{c}}{{{lab}}}" for _, lab in arms) + r" \\",
            " ".join(rf"\cmidrule(lr){{{2 + 2*i}-{3 + 2*i}}}" for i in range(len(arms))),
            r"\textbf{Dataset} & " + " & ".join(["Haps & Sites"] * len(arms)) + r" \\"]
    for rep, k in REP.items():
        rows += [r"\midrule"]
        for i in range(1, 10):
            bc = f"bc{i:02d}"
            if rep == "apr03" and bc == "bc07":
                continue
            c = []
            for arm, _ in arms:
                r = t[(t.arm == arm) & (t.replicate == rep) & (t.dilution == bc)]
                c += ["--", "--"] if r.empty else [str(int(r.iloc[0].haplotypes)), str(int(r.iloc[0].snv_sites))]
            rows.append(f"{dname(rep, bc)} & " + " & ".join(c) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l " + " ".join(["rr"] * len(arms)) + "}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_hiv7():
    """Seven-strain HIV mixture of the devider benchmark (experiments/synthetic/devider_hiv,
    2026-10-21): RVHaplo on each arm's full output of the PCR libraries, scored by benchmark.py score
    into rvhaplo_summary.tsv, and the molecules each arm keeps among the sequences RVHaplo was given
    (molecules_kept.py, *_aligned columns). The depth control's two subsampled arms (slurm/synthetic/depth_control.sh,
    2026-10-26) are scored into rvhaplo_depth_summary.tsv; read lengths from read_lengths_by_arm.py.
    Each cell is the mean over the three replicates with the range, or the range alone for counts of
    molecules and sequences. Reads are those aligned to OR483991.1, from each run's status file."""
    root = f"{D}/results/devider_hiv7"
    t = pd.concat([pd.read_csv(f"{root}/rvhaplo_summary.tsv", sep="\t"),
                   pd.read_csv(f"{root}/rvhaplo_depth_summary.tsv", sep="\t")])
    t = t[t.condition.str.startswith("pcr_")]
    assert len(t) == 45 and (t.status == "ok").all()
    t["group"] = t.condition.str.rsplit("_s", n=1).str[0]
    t["reads"] = [int(open(f"{root}/{c}/rvhaplo/{a}/runs/OR483991.1.status").read().split()[1])
                  for c, a in zip(t.condition, t.arm)]
    m = pd.read_csv(f"{root}/molecules_kept.tsv", sep="\t").rename(columns={"library": "condition"})
    m["merged"] = m.merged_aligned
    m["surplus"] = m.surplus_aligned
    m["opposite"] = 100 * (m.surplus_aligned - m.surplus_same_strand_aligned) / m.surplus_aligned
    rl = pd.read_csv(f"{root}/read_lengths.tsv", sep="\t").rename(columns={"library": "condition"})
    t = t.merge(m[["condition", "arm", "merged", "surplus", "opposite"]], on=["condition", "arm"], how="left", validate="1:1")
    t = t.merge(rl[["condition", "arm", "median_aligned_length"]], on=["condition", "arm"], how="left", validate="1:1")
    assert t[["merged", "surplus", "opposite", "median_aligned_length"]].notna().all().all()
    arms = [("pre_dedup", "Before"), ("raw_at_duplo", "Before$^{a}$"), ("duplo", r"\ours"),
            ("duplo_at_picard", r"\ours$^{b}$"), ("picard", "Picard")]
    groups = [("pcr_acc090", r"90\%"), ("pcr_acc095", r"95\%"), ("pcr_acc099", r"99\%")]
    measures = [("recovered_haplotypes", "Strains recovered (of 7)", "{:.1f}", "{:g}"),
                ("unmatched_predictions", "Haplotypes matching no strain", "{:.1f}", "{:g}"),
                ("abundance_l1", "Abundance error (summed absolute difference)", "{:.2f}", "{:.2f}"),
                ("reads", "Reads aligned to OR483991.1", None, "{:,.0f}"),
                ("median_aligned_length", "Median aligned read length (bp)", None, "{:,.0f}"),
                ("merged", "Molecules without an output sequence (of about 20{,}000)", None, "{:,.0f}"),
                ("surplus", "Output sequences beyond one per represented molecule", None, "{:,.0f}"),
                ("opposite", r"Of those, copies read from the opposite strand (\%)", None, "{:.0f}")]
    n = 1 + len(arms)
    # longtable, not tabular: this table is taller than a page with the depth-control arms and read
    # length added (2026-10-26, "Float too large for page"); \endhead repeats the header on each page.
    rows = [r"\toprule", r"\textbf{Accuracy} & " + " & ".join(rf"\textbf{{{l}}}" for _, l in arms) + r" \\",
            r"\midrule", r"\endhead"]
    for i, (col, title, fm, fr) in enumerate(measures):
        if i:
            rows.append(r"\midrule")
        rows.append(rf"\multicolumn{{{n}}}{{l}}{{\textit{{{title}}}}} \\")
        for g, lab in groups:
            c = []
            for arm, _ in arms:
                v = t[(t.group == g) & (t.arm == arm)][col].astype(float)
                assert len(v) == 3, (g, arm)
                rng = fr.format(v.min()) + ("" if fr.format(v.min()) == fr.format(v.max()) else "--" + fr.format(v.max()))
                cell = rng if fm is None else fm.format(v.mean()) + " (" + rng + ")"
                c.append(cell.replace(",", "{,}"))
            rows.append(f"{lab} & " + " & ".join(c) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{longtable}{l " + " ".join(["c"] * len(arms)) + "}\n" + "\n".join(rows) + "\n\\end{longtable}"


def table_minor_rvhaplo():
    """RVHaplo on the two-haplotype libraries against their known answer (slurm/synthetic/minor_rvhaplo.sh,
    experiments/synthetic/minor_haplotypes/score_rvhaplo.py -> results/minor_haplotypes/rvhaplo_truth.tsv,
    2026-10-24): each arm's full output of the strand-mixed reads, per minor share over the seven
    divergences and three accuracies (21 libraries). The depth control's two subsampled arms
    (slurm/synthetic/depth_control.sh, 2026-10-26) sit beside the full outputs; read lengths from
    read_lengths_by_arm.py."""
    arm_ids = ["pre_dedup", "raw_at_duplo", "duplo", "duplo_at_picard", "picard"]
    key = ["divergence", "minor_frac", "acc", "arm"]

    def load(name):
        x = pd.read_csv(f"{D}/results/minor_haplotypes/{name}", sep="\t")
        x = x[x.arm.isin(arm_ids)]                  # other arms (the crop ablation) are reported apart
        assert len(x) == 420 and (x.status == "ok").all(), name
        return x

    # Primary rule (user, 2026-10-28): a haplotype is assigned only if it covers at least 80% of the
    # substitution sites (score_rvhaplo.py --min-sites 0.8), as the seven-strain benchmark requires 80% of
    # the genome and of its informative positions; adding 80% of the genome changes no count here. No
    # minimum (rvhaplo_truth.tsv) and 50% are the sensitivity check (reviewer, 2026-10-26).
    t = load("rvhaplo_truth_minsites80.tsv")
    for m, name in (("0", "rvhaplo_truth.tsv"), ("50", "rvhaplo_truth_minsites50.tsv")):
        t = t.merge(load(name)[key + ["correct"]].rename(columns={"correct": f"correct{m}"}),
                    on=key, how="left", validate="1:1")
    t["library"] = [f"div{d:g}_minor{100 * m:g}_{a}" for d, m, a in zip(t.divergence, t.minor_frac, t.acc)]
    rl = pd.read_csv(f"{D}/results/minor_haplotypes/read_lengths.tsv", sep="\t")
    t = t.merge(rl[["library", "arm", "median_aligned_length"]], on=["library", "arm"], how="left", validate="1:1")
    assert t.median_aligned_length.notna().all()
    t["minor"] = (t.var1 > 0).astype(int)
    t["false_site"] = (t.snv_precision < 1).astype(int)
    t["extra"] = t.haplotypes - t.var0.clip(upper=1) - t.var1.clip(upper=1)
    t["abund_err"] = (100 * (t.minor_abundance - t.minor_share_truth).abs()).where(t.var1 > 0)
    # Among correctly assigned libraries only: how much of the genome the assigned minor haplotype
    # spans, and its edit distance to its own true sequence (reviewer, 2026-10-25).
    t["minor_cov"] = t.var1_span.where(t.correct == 1)
    t["minor_id"] = (100 - t.var1_err_per_kb / 10).where(t.correct == 1)
    arms = [("pre_dedup", "Before"), ("raw_at_duplo", "Before$^{a}$"), ("duplo", r"\ours"),
            ("duplo_at_picard", r"\ours$^{b}$"), ("picard", "Picard")]

    def span_cell(v):
        x = v.minor_cov.dropna()
        return f"{x.median():.2f} ({x.min():.2f})" if len(x) else "--"

    def id_cell(v):
        x = v.minor_id.dropna()
        return f"{x.median():.1f} ({x.min():.1f})" if len(x) else "--"

    measures = [
        ("Libraries with both haplotypes correctly assigned, and no other (of 21)", lambda v: f"{int(v.correct.sum())}"),
        ("The same, with no minimum coverage / at least 50\\% of the substitution sites covered (of 21)",
         lambda v: f"{int(v.correct0.sum())} / {int(v.correct50.sum())}"),
        ("Libraries with a haplotype assigned to the minor haplotype (of 21)", lambda v: f"{int(v.minor.sum())}"),
        ("Variable-site recall, median (minimum)", lambda v: f"{v.snv_recall.median():.2f} ({v.snv_recall.min():.2f})"),
        ("Libraries with a reported site that is not a substitution site (of 21)", lambda v: f"{int(v.false_site.sum())}"),
        ("Haplotypes beyond one of each true haplotype (total)", lambda v: f"{int(v.extra.sum())}"),
        ("Minor abundance error where reconstructed, median (percentage points)",
         lambda v: f"{v.abund_err.median():.1f}" if v.abund_err.notna().any() else "--"),
        ("Minor-haplotype match, genome coverage where correctly assigned, median (minimum)", span_cell),
        ("Minor-haplotype match, identity to its own haplotype where correctly assigned, median (minimum, \\%)", id_cell),
        ("Median aligned read length, median over libraries (bp)", lambda v: f"{v.median_aligned_length.median():.0f}"),
    ]
    # longtable, not tabular: this table is taller than a page with the depth-control arms and read
    # length added (2026-10-26, "Float too large for page"); \endhead repeats the header on each page.
    rows = [r"\toprule", r"\textbf{Minor share} & " + " & ".join(rf"\textbf{{{l}}}" for _, l in arms) + r" \\",
            r"\midrule", r"\endhead"]
    for i, (title, fmt) in enumerate(measures):
        if i:
            rows.append(r"\midrule")
        rows.append(rf"\multicolumn{{{1 + len(arms)}}}{{l}}{{\textit{{{title}}}}} \\")
        for mf in (0.25, 0.04, 0.02, 0.01):
            cells = []
            for arm, _ in arms:
                v = t[(t.minor_frac == mf) & (t.arm == arm)]
                assert len(v) == 21, (mf, arm, len(v))
                cells.append(fmt(v))
            rows.append(rf"{100 * mf:g}\% & " + " & ".join(cells) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{longtable}{l " + " ".join(["c"] * len(arms)) + "}\n" + "\n".join(rows) + "\n\\end{longtable}"


def table_detection_support():
    """Oral-fluid detections kept under stricter detection criteria (detection_support.py, job
    oral_detection_support, 2026-10-14). Duplo is shown as [NEW] until its oral run is scored."""
    # Viruses as NCBI species (ncbi_species_map.py, 2026-10-27; N. Noyes): the same scripts with
    # --strain-db results/experiments/oral/species_map/strain_db.species.tsv. The name-level run of
    # 2026-10-14 is kept in results/experiments/oral/detection_support/.
    t = pd.read_csv(f"{D}/results/experiments/oral/species/detection_support/detection_support.tsv", sep="\t")
    crit = [("reads>=1", r"At least 1 read (main-text Table~2)"), ("reads>=5", "At least 5 reads"),
            ("reads>=10", "At least 10 reads"), ("reads>=50", "At least 50 reads"),
            ("cov>20%", r"An accession over 20\% covered"), ("cov>80%", r"An accession over 80\% covered")]
    tools = [("duplo", r"\ours"), ("picard", "MarkDuplicates"), ("samtools", "markdup"), ("fastdup", "FastDup")]   # FastDup added 2026-12-05 (fork, all 144 datasets)
    rows = [r"\toprule",
            r"& & \multicolumn{4}{c}{\textbf{Detections kept (\%)}} \\",
            r"\cmidrule(lr){3-6}",
            r"\textbf{Criterion} & \textbf{Before} & " + " & ".join(l for _, l in tools) + r" \\",
            r"\midrule"]
    for key, lab in crit:
        d = t[t.criterion == key].set_index("tool")
        before = int(d.detections_before.iloc[0])
        c = [f"{before:,}".replace(",", "{,}")]
        for tool, _ in tools:
            c.append(f"{int(d.loc[tool, 'detections_kept']):,} ({d.loc[tool, 'kept_pct']:.1f})".replace(",", "{,}")
                     if tool in d.index else "[NEW]")
        rows.append(lab + " & " + " & ".join(c) + r" \\")
        if key == "reads>=50":
            rows.append(r"\midrule")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l r cccc}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_minor():
    """Minor-haplotype libraries (minor_haplotypes.sh, 2026-10-15): score_minor / score_alleles summaries,
    ranges over the seven divergences for each minor share and accuracy."""
    import csv
    import glob
    from collections import defaultdict
    V = defaultdict(dict)
    # Both partitions on the strand-mixed reads (the forward-strand reads with a seeded half
    # reverse-complemented): the coordinate-based grouping from minor_mixed_strands.sh (2026-10-15),
    # Duplo from its rerun on the same reads, minor_mixed_duplo.sh (2026-10-17).
    for src, part in (("summary_duplo.tsv", "duplo"), ("summary.tsv", "coord")):
        for p in glob.glob(f"{D}/results/minor_haplotypes/mixed_strands/runs/*/{src}"):
            for r in csv.DictReader(open(p), delimiter="\t"):
                if r["partition"] == part:
                    V[(float(r["minor_frac"]), r["acc"])].setdefault((r["partition"], r["metric"], r["group"]), []).append(float(r["value"]))

    def rng(d, key, scale=100.0, minus=None):
        xs = d[key]
        if minus is not None:
            xs = [x - y for x, y in zip(xs, d[minus])]
        lo, hi = (round(min(xs) * scale, 1) + 0.0, round(max(xs) * scale, 1) + 0.0)
        if minus is None:
            return f"{lo:.1f}--{hi:.1f}"
        sg = lambda v: f"{v:.1f}".replace("-", "$-$") if v != 0 else "0.0"
        return f"{sg(lo)} to {sg(hi)}"

    accs = (("acc090", r"90\%"), ("acc095", r"95\%"), ("acc099", r"99\%"))
    head = r"\textbf{Minor share} & \textbf{Accuracy} & "
    rows = [r"\toprule",
            r"& & \multicolumn{2}{c}{\textbf{Minor molecules lost}} & \multicolumn{2}{c}{\textbf{Major molecules lost}} & \multicolumn{2}{c}{\textbf{Minor share, output $-$ truth}} \\",
            r"\cmidrule(lr){3-4} \cmidrule(lr){5-6} \cmidrule(lr){7-8}",
            head + r"\ours & Coord. & \ours & Coord. & \ours & Coord. \\", r"\midrule"]
    rows2 = [r"\midrule",
             r"& & \multicolumn{3}{c}{\textbf{Minor sites supported}} & \multicolumn{3}{c}{\textbf{Sequences carrying both alleles}} \\",
             r"\cmidrule(lr){3-5} \cmidrule(lr){6-8}",
             head + r"Input & \ours & Coord. & Input & \ours & Coord. \\", r"\midrule"]
    for fi, frac in enumerate((0.25, 0.04, 0.02, 0.01)):
        for ai, (acc, lab) in enumerate(accs):
            d = V[(frac, acc)]
            lead = (f"{100 * frac:g}\\%" if ai == 0 else "") + f" & {lab} & "
            rows.append(lead + " & ".join([
                rng(d, ("duplo", "minor_lost", "all")), rng(d, ("coord", "minor_lost", "all")),
                rng(d, ("duplo", "major_lost", "all")), rng(d, ("coord", "major_lost", "all")),
                rng(d, ("duplo", "minor_share_output", "all"), minus=("duplo", "minor_share_molecules", "truth")),
                rng(d, ("coord", "minor_share_output", "all"), minus=("coord", "minor_share_molecules", "truth"))]) + r" \\")
            rows2.append(lead + " & ".join([
                rng(d, ("duplo", "minor_sites_supported", "input")), rng(d, ("duplo", "minor_sites_supported", "output")),
                rng(d, ("coord", "minor_sites_supported", "output")),
                rng(d, ("duplo", "mixed_sequences", "input")), rng(d, ("duplo", "mixed_sequences", "output")),
                rng(d, ("coord", "mixed_sequences", "output"))]) + r" \\")
    # Endpoint threshold 0.75 against the default, 25% minor share, forward-strand reads
    # (minor_strict_endpoint.sh, 2026-10-16).
    W = {}
    for src, tag in (("runs", "e070"), ("strict_endpoint/runs", "e075")):
        for p in glob.glob(f"{D}/results/minor_haplotypes/{src}/div*_minor25/summary.tsv"):
            for r in csv.DictReader(open(p), delimiter="\t"):
                if r["partition"] == "duplo":
                    W.setdefault((tag, r["acc"]), {}).setdefault((r["metric"], r["group"]), []).append(float(r["value"]))
    rows3 = [r"\midrule",
             r"& & \multicolumn{2}{c}{\textbf{Minor molecules lost}} & \multicolumn{2}{c}{\textbf{Major molecules lost}} & \multicolumn{2}{c}{\textbf{Both alleles, output $-$ input}} \\",
             r"\cmidrule(lr){3-4} \cmidrule(lr){5-6} \cmidrule(lr){7-8}",
             r"\textbf{\ours, 25\%} & \textbf{Accuracy} & $\varphi_{\text{end}}=0.70$ & 0.75 & 0.70 & 0.75 & 0.70 & 0.75 \\", r"\midrule"]
    for acc, lab in accs:
        c = []
        for metric, minus in ((("minor_lost", "all"), None), (("major_lost", "all"), None),
                              (("mixed_sequences", "output"), ("mixed_sequences", "input"))):
            for tag in ("e070", "e075"):
                c.append(rng(W[(tag, acc)], metric, minus=minus))
        rows3.append(f" & {lab} & " + " & ".join(c) + r" \\")
    rows += rows2 + rows3 + [r"\bottomrule"]
    return "\\begin{tabular}{ll *{6}{c}}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_mixed_strands():
    """Reads from both strands on all three held-out virus sets (rebuilt 2026-12-03 for main-text Section 2.2,
    comment C006): enrich-viral-1..3 as simulated (every read on the forward strand of its fragment) and
    enrich-viral-4..6, the same datasets with half of their reads reverse-complemented (mix_strands.py;
    crop0_mixed_strands.sh for seed 2026, mixed_strands_seed.sh for 2027 and 2028). Viral reads, default
    setting, reference-based methods with the complete viral database; duplicate and pairwise classification
    from score_dup_class.py (SCORES_dupclass*.tsv), MarkDuplicates' flow mode (exact ends) from
    both_ends_coord.py (both_ends_dupclass.tsv). MarkDuplicates, markdup and FastDup form identical groups
    on all 18 datasets and share one column."""
    seeds = (("s2026", 1), ("s2027", 2), ("s2028", 3))
    meths = [("Duplo", r"\ours"), ("picard", "Ref."), ("flow", "Flow"), ("TLS-BLAT", "TELSVirus"),
             ("pbmarkdup", "pbmarkdup")]
    rows_out = []
    for orient in ("fwd", "mix"):
        for seed, n in seeds:
            if orient == "fwd":
                sc = pd.read_csv(f"{D}/results/heldout/{seed}/dupclass/SCORES_dupclass_complete.tsv", sep="\t")
                be = pd.read_csv(f"{D}/results/heldout/{seed}/dupclass/both_ends_dupclass.tsv", sep="\t")
                be = be[be.reference == "complete"]
                name = f"enrich-viral-{n}"
            else:
                sc = pd.read_csv(f"{D}/results/mixed_strands/{seed}/crop0/SCORES_dupclass.tsv", sep="\t")
                be = pd.read_csv(f"{D}/results/mixed_strands/{seed}/both_ends_dupclass.tsv", sep="\t")
                be = be[be.reference == "complete_mixed"]
                name = f"enrich-viral-{n + 3}"
            sc = sc[sc.scope == "viral"]
            for acc, suf in (("acc090", "0.9"), ("acc095", "0.95"), ("acc099", "0.99")):
                v = {}
                for m, _ in meths:
                    if m == "flow":
                        r = be[(be.accuracy == acc) & (be.grouping == "both_exact")].iloc[0]
                    else:
                        r = sc[(sc.accuracy == acc) & (sc.method == m)].iloc[0]
                    v[m] = r
                for a, b in (("picard", "samtools"), ("picard", "FastDup")):
                    rb = sc[(sc.accuracy == acc) & (sc.method == b)].iloc[0]
                    assert abs(rb.dup_F1 - v[a].dup_F1) < 1e-9 and abs(rb.pair_F1 - v[a].pair_F1) < 1e-9, (seed, acc, b)
                c = [f"{v[m].dup_F1:.3f}" for m, _ in meths] + [f"{v[m].pair_F1:.3f}" for m, _ in meths] \
                    + [f"{v[m].pair_R:.3f}" for m in ("Duplo", "picard")]
                rows_out.append((orient, f"{name}-{suf}", c))
    hd = " & ".join(l for _, l in meths)
    rows = [r"\toprule",
            r"& \multicolumn{5}{c}{\textbf{Duplicate classification $F_1$}} & \multicolumn{5}{c}{\textbf{Pairwise classification $F_1$}} & \multicolumn{2}{c}{\textbf{Pairwise recall}} \\",
            r"\cmidrule(lr){2-6} \cmidrule(lr){7-11} \cmidrule(lr){12-13}",
            r"\textbf{Dataset} & " + hd + " & " + hd + r" & \ours & Ref. \\", r"\midrule"]
    for orient, lab in (("fwd", "Every read on the forward strand"), ("mix", "Half of the reads reverse-complemented")):
        rows.append(rf"\multicolumn{{13}}{{l}}{{\textit{{{lab}}}}} \\")
        rows += [f"{nm} & " + " & ".join(c) + r" \\" for o, nm, c in rows_out if o == orient]
        if orient == "fwd":
            rows.append(r"\midrule")
    rows.append(r"\bottomrule")
    top = "\\begin{tabular}{l *{12}{c}}\n" + "\n".join(rows) + "\n\\end{tabular}"
    # Lower panel (2026-12-07): the other reference-free methods (mixed_strands_exact.sh; Clumpify from
    # clumpify_groups.sh), so that every method is reported on all 18 datasets.
    other = [("FASTX", r"\shortstack{FASTX\\Collapser}"), ("CD-HIT-DUP", r"\shortstack{CD-HIT-\\DUP}"),
             ("seqkit", r"\shortstack{seqkit\\rmdup}"), ("Clumpify", "Clumpify"), ("Dedupe", "Dedupe"),
             ("TrieDedup", "TrieDedup"), ("dupaway", r"\shortstack{Fastq-\\dupaway}")]
    cg = pd.read_csv(f"{D}/results/clumpify_groups/SCORES.tsv", sep="\t")
    cg = cg[(cg.scope == "viral") & (cg.setting == "moderate")]
    dd = pd.read_csv(f"{D}/results/dedupe_sh/SCORES.tsv", sep="\t")
    dd = dd[(dd.scope == "viral") & (dd.setting == "default")].drop_duplicates(["dataset", "accuracy"], keep="last")
    hd = " & ".join(l for _, l in other)
    low = [r"\toprule",
           r"& \multicolumn{7}{c}{\textbf{Duplicate classification $F_1$}} & \multicolumn{7}{c}{\textbf{Pairwise classification $F_1$}} \\",
           r"\cmidrule(lr){2-8} \cmidrule(lr){9-15}", r"\textbf{Dataset} & " + hd + " & " + hd + r" \\", r"\midrule"]
    for orient, lab in (("fwd", "Every read on the forward strand"), ("mix", "Half of the reads reverse-complemented")):
        low.append(rf"\multicolumn{{15}}{{l}}{{\textit{{{lab}}}}} \\")
        for seed, n in seeds:
            f = (f"{D}/results/heldout/{seed}/dupclass/SCORES_dupclass_complete.tsv" if orient == "fwd"
                 else f"{D}/results/mixed_strands/{seed}/crop0/SCORES_dupclass.tsv")
            sc = pd.read_csv(f, sep="\t")
            sc = sc[sc.scope == "viral"]
            kc = cg[cg.dataset == f"{'forward' if orient == 'fwd' else 'mixed'}_{seed}"]
            kd = dd[dd.dataset == f"{'forward' if orient == 'fwd' else 'mixed'}_{seed}"]
            for acc, suf in (("acc090", "0.9"), ("acc095", "0.95"), ("acc099", "0.99")):
                v = [(kc[kc.accuracy == acc] if m == "Clumpify" else kd[kd.accuracy == acc] if m == "Dedupe"
                      else sc[(sc.accuracy == acc) & (sc.method == m)]).iloc[0]
                     for m, _ in other]
                c = [f"{r.dup_F1:.3f}" for r in v] + [f"{r.pair_F1:.3f}" for r in v]
                low.append(f"enrich-viral-{n + (3 if orient == 'mix' else 0)}-{suf} & " + " & ".join(c) + r" \\")
        if orient == "fwd":
            low.append(r"\midrule")
    low.append(r"\bottomrule")
    return (top + "\n\n\\vspace{8pt}\n\n{\\setlength{\\tabcolsep}{1.8pt}\\begin{tabular}{l *{14}{c}}\n" + "\n".join(low)
            + "\n\\end{tabular}}")


def table_seq_level():
    """Parent survival at the sequence level (seq_level_survival.py, 2026-10-13): parents at least
    0.998 identical form one class; a class is lost when every member is lost."""
    t = pd.read_csv(f"{D}/results/rare_parent/seq_level.tsv", sep="\t")
    t = t[t.threshold.astype(str) == "0.998"]
    rows = [r"\toprule",
            r"& \multicolumn{3}{c}{\textbf{All on-target source reads}} & \multicolumn{3}{c}{\textbf{Neighbor $\geq$0.99 identical}} \\",
            r"\cmidrule(lr){2-4} \cmidrule(lr){5-7}",
            r"\textbf{Dataset} & Source reads lost & Sequences lost & Kept by twin & Source reads lost & Sequences lost & Kept by twin \\",
            r"\midrule"]
    for lib, n in LIBS:
        for ai, acc in enumerate(("acc090", "acc095", "acc099")):
            c = []
            for sub in ("all", "nn>=0.99"):
                d = t[(t.lib == lib) & (t.acc == acc) & (t.subset == sub)].set_index("partition")
                for col in ("lost_pct", "classes_lost_pct", "lost_with_sequence_kept_pct"):
                    c.append(f"{d.loc['duplo', col]:.1f} / {d.loc['coord', col]:.1f}")
            rows.append(f"enrich-viral-{n}-{ACC_LABEL[acc]} & " + " & ".join(c) + r" \\")
        if n != 3:
            rows.append(r"\midrule")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l cccccc}\n" + "\n".join(rows) + "\n\\end{tabular}"


def table_split_families():
    """Duplicate families spread over more than one output sequence (split_families.py, 2026-10-13)."""
    t = pd.read_csv(f"{D}/results/split_families/split_families.tsv", sep="\t")
    rows = [r"\toprule",
            r"& \multicolumn{2}{c}{\textbf{0.9}} & \multicolumn{2}{c}{\textbf{0.95}} & \multicolumn{2}{c}{\textbf{0.99}} \\",
            r"\cmidrule(lr){2-3} \cmidrule(lr){4-5} \cmidrule(lr){6-7}",
            r"\textbf{Families} & \ours & Coord. & \ours & Coord. & \ours & Coord. \\",
            r"\midrule", r"\multicolumn{7}{l}{\textit{Share split (\%), all families of two or more reads, by dataset}} \\"]
    def cells(sel, col, fmt):
        out = []
        for acc in ("acc090", "acc095", "acc099"):
            for part in ("duplo", "coord"):
                d = sel[(sel.acc == acc) & (sel.partition == part)]
                out.append(fmt.format(d[col].iloc[0]) if len(d) else "--")
        return out
    al = t[t.family_size == "all"]
    for lib, n in LIBS:
        rows.append(f"enrich-viral-{n} & " + " & ".join(cells(al[al.lib == lib], "split_pct", "{:.1f}")) + r" \\")
    rows += [r"\midrule", r"\multicolumn{7}{l}{\textit{Output sequences per family, by dataset}} \\"]
    for lib, n in LIBS:
        rows.append(f"enrich-viral-{n} & " + " & ".join(cells(al[al.lib == lib], "mean_units", "{:.2f}")) + r" \\")
    rows += [r"\midrule", r"\multicolumn{7}{l}{\textit{Share split (\%) by family size, enrich-viral-1}} \\"]
    l1 = t[t.lib == "s2026"]
    for g, lab in (("2", "2"), ("3-5", "3--5"), ("6-20", "6--20"), (">20", "$>$20")):
        rows.append(f"{lab} & " + " & ".join(cells(l1[l1.family_size == g], "split_pct", "{:.1f}")) + r" \\")
    rows.append(r"\bottomrule")
    return "\\begin{tabular}{l rr rr rr}\n" + "\n".join(rows) + "\n\\end{tabular}"


SIZE_RANGES = [("2", 2, 2), ("3-5", 3, 5), ("6-20", 6, 20), (">20", 21, 10**9)]

# --------------------------------------------------------------------------- driver
SOURCES = {"s2026": 1736, "s2027": 80, "s2028": 217}  # viral source genomes (genomes or segments) per library (PANELS / datagen)

EDIT_FRAC_RUNS = ["serum_apr03_bc05", "serum_apr07_bc04", "serum_apr15_bc01", "serum_apr15_bc05",
                  "oral_SRR28475801", "oral_SRR28475838", "oral_SRR28475958", "oral_SRR28475894",
                  "oral_SRR28475956"]


def _edit_frac_name(run):
    kind, rest = run.split("_", 1)
    if kind == "serum":
        sample, bc = rest.split("_")
        return dname(sample, bc)
    order = sorted(os.path.basename(f).replace("_trimmed.fastq.gz", "")
                   for f in os.listdir(f"{D}/results/oral_samples") if f.endswith("_trimmed.fastq.gz"))
    return f"oral-fluids-{order.index(rest) + 1}"


def table_edit_frac():
    """Edit fraction between pairs of reads in the nine datasets of slurm/tuning/check.sh (formerly
    Supplementary Figure S2): pairs.tsv of tuning/similarity_distribution.py with the delta = 0.175 tuning
    settings, regenerated 2026-12-11 (job 55288985) into results/tuning_rerun_2026-12-11/ because the
    original pairs.tsv files were deleted; their summary.txt files in results/tuning/ are the check."""
    base = f"{D}/results/tuning_rerun_2026-12-11"
    edges = np.round(np.arange(0, 0.5001, 0.025), 3)
    qs = [1, 5, 10, 25, 50]
    top = [r"\toprule",
           r"& & & \multicolumn{" + str(len(qs)) + r"}{c}{\textbf{Edit-fraction percentile}} \\",
           r"\cmidrule(lr){4-" + str(3 + len(qs)) + "}",
           r"\textbf{Dataset} & \textbf{Pairs} & \textbf{Above 0.50} & " + " & ".join({1: "1st", 2: "2nd", 3: "3rd"}.get(q, f"{q}th") for q in qs) + r" \\",
           r"\midrule"]
    hist = {}
    for run in EDIT_FRAC_RUNS:
        e = pd.read_csv(f"{base}/{run}/pairs.tsv", sep="\t", usecols=["edit_frac"], na_values="NA").edit_frac
        within = e.dropna().to_numpy()
        hist[run] = np.histogram(within, edges)[0]
        top.append(f"{_edit_frac_name(run)} & {len(e):,} & {int(e.isna().sum()):,} & ".replace(",", "{,}")
                   + " & ".join(f"{v:.3f}" for v in np.percentile(within, qs)) + r" \\")
    top.append(r"\bottomrule")
    names = [_edit_frac_name(r) for r in EDIT_FRAC_RUNS]
    bottom = [r"\toprule",
              r"& \multicolumn{" + str(len(names)) + r"}{c}{\textbf{Pairs in the bin}} \\",
              r"\cmidrule(lr){2-" + str(1 + len(names)) + "}",
              r"\textbf{Edit fraction} & " + " & ".join(names) + r" \\", r"\midrule"]
    for k in range(len(edges) - 1):
        bottom.append(f"{edges[k]:.3f}--{edges[k + 1]:.3f} & "
                      + " & ".join(f"{int(hist[r][k]):,}".replace(",", "{,}") for r in EDIT_FRAC_RUNS) + r" \\")
    bottom.append(r"\bottomrule")
    return ("\\begin{tabular}{l rr " + "r" * len(qs) + "}\n" + "\n".join(top) + "\n\\end{tabular}\n\n\\vspace{8pt}\n\n"
            + "\\begin{tabular}{l " + "r" * len(names) + "}\n" + "\n".join(bottom) + "\n\\end{tabular}")


# --------------------------------------------------------------------------- XLSX (Additional file 2)
# The tables are typeset in <clone>/additional-file-2.tex (captions there, bodies between the AUTO
# markers above) and published as one workbook: --xlsx converts every table environment to rows of
# text, writes them as TSV files with a manifest (--data-dir), and builds the workbook with
# export_xlsx.py.

def _arg(text, i):
    """(content, index after) of the brace group starting at text[i] == '{'."""
    assert text[i] == "{", text[i:i + 30]
    depth = 0
    for j in range(i, len(text)):
        if text[j] == "{" and (j == 0 or text[j - 1] != "\\"):
            depth += 1
        elif text[j] == "}" and text[j - 1] != "\\":
            depth -= 1
            if depth == 0:
                return text[i + 1:j], j + 1
    raise ValueError("unbalanced braces: " + text[i:i + 60])


def _replace_cmd(text, cmd, fn, nargs=1):
    """Replace every \\cmd{a1}...{an} with fn(a1, ..., an), innermost-safe by rescanning."""
    pat = re.compile(r"\\" + cmd + r"(?![A-Za-z])\s*")
    while True:
        m = pat.search(text)
        if not m:
            return text
        i, args = m.end(), []
        for _ in range(nargs):
            while text[i] == " ":
                i += 1
            a, i = _arg(text, i)
            args.append(a)
        text = text[:m.start()] + fn(*args) + text[i:]


MATH = [(r"F_\{?1\}?", "F1"), (r"\\varphi_\{\\text\{end\}\}", "φ_end"), (r"\\times", "×"), (r"\\geq", "≥"),
        (r"\\leq", "≤"), (r"\\pm", "±"), (r"\\delta", "δ"), (r"\\varphi", "φ"), (r"\\mu", "μ"),
        (r"\\sigma", "σ"), (r"\\text\{([^{}]*)\}", r"\1"), (r"\^\{([^{}]*)\}", r"^\1"), (r"_\{([^{}]*)\}", r"_\1")]


def latex_text(t, cell=False):
    """Plain text of a LaTeX fragment; in a table cell (cell=True) a bold cell becomes **text**."""
    t = t.replace("{,}", ",").replace(r"\ours", "Duplo").replace(r"\space", " ")
    t = re.sub(r"\$([^$]*)\$", lambda m: _math(m.group(1)), t)
    t = _replace_cmd(t, "shortstack", lambda a: re.sub(r"-\s*\\\\\s*", "-", a).replace(r"\\", " "))
    t = _replace_cmd(t, "hspace", lambda a: "")
    t = re.sub(r"\\(allowbreak|centering|raggedright|arraybackslash)\b", "", t)
    for c in ("textit", "emph", "texttt", "textup", "textsc", "mbox", "url", "textrm"):
        t = _replace_cmd(t, c, lambda a: a)
    whole_bold = cell and re.fullmatch(r"\s*\\textbf\{.*\}\s*", t, re.S) and _arg(t.strip(), 7)[1] == len(t.strip())
    t = _replace_cmd(t, "textbf", lambda a: a)
    t = (t.replace(r"\%", "%").replace(r"\&", "&").replace(r"\_", "_").replace(r"\#", "#")
         .replace("``", "“").replace("''", "”").replace("---", "—").replace("--", "–")
         .replace(r"\ ", " ").replace("~", " ").replace(r"\,", " "))
    t = re.sub(r"(?<!\\)[{}]", "", t)
    t = re.sub(r"\s+", " ", t).strip()
    return f"**{t}**" if whole_bold and t else t


def _math(m):
    for a, b in MATH:
        m = re.sub(a, b, m)
    return m.replace("\\", "").replace("{", "").replace("}", "")


def caption_text(t):
    """A caption for the workbook: references into the PDF supplement name Additional file 1."""
    t = re.sub(r"Supplementary (Notes?|Figures?)~", r"Additional file 1: \1 ", t)
    t = t.replace("(Supplementary Methods)", "(Additional file 1: Supplementary Methods)")
    t = re.sub(r"Supplementary (Tables?)~", r"\1 ", t)
    return latex_text(t)


def tabular_rows(body):
    """(rows, header_rows) of one tabular body: rows above the first \\midrule are headers."""
    body = re.sub(r"\\(toprule|bottomrule)\b", "", body)
    body = re.sub(r"\\cmidrule(\([^)]*\))?\{[^}]*\}", "", body)
    body = _replace_cmd(body, "shortstack", lambda a: re.sub(r"-\s*\\\\\s*", "-", a).replace(r"\\", " "))
    rows, header, in_header = [], set(), True
    for chunk in re.split(r"\\\\", body):
        if r"\midrule" in chunk:
            in_header = False
            chunk = chunk.replace(r"\midrule", "")
        chunk = chunk.strip()
        if not chunk:
            continue
        cells = []
        for c in re.split(r"(?<!\\)&", chunk):
            c = c.strip()
            m = re.match(r"\\multicolumn\s*\{(\d+)\}", c)
            if m:
                _, i = _arg(c, c.index("{", m.end()))           # column spec
                text, _ = _arg(c, i)
                cells += [latex_text(text, cell=True)] + [""] * (int(m.group(1)) - 1)
            else:
                cells.append(latex_text(c, cell=True))
        rows.append(cells)
        if in_header:
            header.add(len(rows))
    return rows, header


def _unstack(rows, header):
    """A list typeset in k-column blocks side by side (Dataset | Accession | Dataset | ...) back to one block."""
    if header != {1}:
        return rows, header
    h = rows[0]
    for k in (2, 3):
        if len(h) > k and len(h) % k == 0 and h == h[:k] * (len(h) // k):
            out = [h[:k]]
            for b in range(len(h) // k):
                out += [r[b * k:(b + 1) * k] for r in rows[1:] if any(x for x in r[b * k:(b + 1) * k])]
            return out, {1}
    return rows, header


def _strip_comments(tex):
    return "\n".join(re.sub(r"(?<!\\)%.*$", "", ln) for ln in tex.split("\n"))


def tex_tables(tex):
    """Every table environment of a .tex file: dicts with sheet, title, caption, rows, header_rows."""
    tex = _strip_comments(tex)
    out = []
    for env in re.finditer(r"\\begin\{(table\*?)\}(.*?)\\end\{\1\}", tex, re.S):
        e = env.group(2)
        m = re.search(r"\\stab\s*\{([^}]*)\}", e)
        if not m:
            continue
        number = m.group(1)
        caption = caption_text(_arg(e, m.end())[0])
        rows, header = [], set()
        for tab in re.finditer(r"\\begin\{(tabularx?)\}(.*?)\\end\{\1\}", e, re.S):
            t, i = tab.group(2), 0
            for _ in range(2 if tab.group(1) == "tabularx" else 1):   # width, column spec
                i = _arg(t, t.index("{", i))[1]
            r, h = _unstack(*tabular_rows(t[i:]))
            if rows:
                rows.append([])                                        # blank row between panels
            header |= {x + len(rows) for x in h}
            rows += r
        # title = the caption's first sentence, legend = the rest (Genome Biology's title + description)
        parts = re.split(r"(?<=[a-z0-9)])\.\s+(?=[A-Z])", caption, maxsplit=1)
        title, legend = parts[0].rstrip("."), (parts[1] if len(parts) > 1 else "")
        out.append({"sheet": f"Table {number}", "title": f"Table {number}. {title}.",
                    "caption": legend.strip(), "rows": rows, "header_rows": header})
    return out


def tex_notes(tex):
    """Paragraphs before the first table environment, as plain text (the notes on the contents sheet)."""
    head = _strip_comments(tex).split(r"\begin{table", 1)[0]
    head = re.sub(r"\\(section|subsection)\*?\{[^}]*\}|\\addcontentsline\{[^}]*\}\{[^}]*\}\{[^}]*\}|\\clearpage", "", head)
    return [caption_text(p) for p in re.split(r"\n\s*\n", head) if latex_text(p)]


def export(tex_path, data_dir, xlsx, workbook_title):
    import csv
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from export_xlsx import write_workbook
    tex = open(tex_path).read()
    tables, notes = tex_tables(tex), tex_notes(tex)
    if data_dir:
        os.makedirs(data_dir, exist_ok=True)
        with open(os.path.join(data_dir, "manifest.tsv"), "w", newline="") as mf:
            w = csv.writer(mf, delimiter="\t", lineterminator="\n")
            w.writerow(["file", "sheet", "title", "caption", "header_rows"])
            for t in tables:
                f = t["sheet"].replace(" ", "_") + ".tsv"
                with open(os.path.join(data_dir, f), "w", newline="") as fh:
                    csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(t["rows"])
                w.writerow([f, t["sheet"], t["title"], t["caption"], ",".join(map(str, sorted(t["header_rows"])))])
        open(os.path.join(data_dir, "notes.txt"), "w").write("\n\n".join(notes) + "\n")
    if xlsx:
        write_workbook(xlsx, tables, workbook_title, notes)
    print(f"exported {len(tables)} tables" + (f" to {xlsx}" if xlsx else "") + (f" and {data_dir}/" if data_dir else ""))


BLOCKS = {
    "table-s1": table_s1,
    **{f"table-s{1 + n}{c}": (lambda lib=lib, sc=sc: table_full(lib, None, sc))
       for lib, n in LIBS for c, sc in zip("abc", ("overall", "viral", "background"))},
    **{f"table-s{4 + n}": (lambda lib=lib: table_settings(lib)) for lib, n in LIBS},
    **{f"table-s8{c}": (lambda lib=lib: table_degraded(lib)) for (lib, _), c in zip(LIBS, "abc")},
    "table-s9": table_panels,
    "table-s10": table_ablations,
    "table-s11": table_serum,
    "table-s12": table_false_pairs,
    "table-s13": table_picard_singleref,
    "table-s14": table_consensus_sizes,
    "table-s15": table_consensus_rescoring,
    "table-s16": table_serum_reads,
    "table-s17": table_consensus_real,
    "table-s18": table_end_diversity,
    "table-s20": table_rare_parent,
    "table-s22": table_oracle,
    "table-s23": table_seq_level,
    "table-s24": table_split_families,
    "table-s25": table_both_ends,
    "table-s26": table_sensitivity,
    "table-s27": table_minor,
    "table-s28": table_detection_support,
    "table-s29": table_mixed_strands,
    "table-s30": table_quality_filter,
    "table-s31": table_haplotypes_full,
    "table-s32": table_hiv7,
    "table-s33": table_minor_rvhaplo,
    "table-edit-frac": table_edit_frac,   # Table S12 (formerly Supplementary Figure S2)
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tex", default=TEX)
    ap.add_argument("--check", action="store_true", help="report which blocks would change; write nothing")
    ap.add_argument("--only", help="comma-separated block names (e.g. table-s31); default every block")
    ap.add_argument("--xlsx", help="after rewriting the blocks, write every table of --tex to this workbook "
                    "(default: Additional_file_2.xlsx beside --tex; 'none' to skip)")
    ap.add_argument("--data-dir", help="also write each table as TSV with manifest.tsv and notes.txt "
                    "(default: additional-file-2/ beside --tex; 'none' to skip)")
    ap.add_argument("--workbook-title", default=WORKBOOK_TITLE)
    a = ap.parse_args()
    if not os.path.isfile(a.tex):
        sys.exit(f"no {a.tex}: give --tex <Overleaf clone>/supplementary.tex or set PAPER_DIR")
    only = set(a.only.split(",")) if a.only else None
    tex = open(a.tex).read()
    changed, missing = [], []
    for name, fn in BLOCKS.items():
        if only and name not in only:
            continue
        pat = re.compile(rf"(% AUTO-BEGIN {re.escape(name)}\n)(.*?)(% AUTO-END {re.escape(name)}\n)", re.S)
        if not pat.search(tex):
            missing.append(f"{name} (no markers)")
            continue
        try:
            body = fn() + "\n"
        except (FileNotFoundError, IndexError, KeyError) as e:
            missing.append(f"{name} ({e.__class__.__name__}: {e})")
            continue
        new = pat.sub(lambda m: m.group(1) + body + m.group(3), tex, count=1)
        if new != tex:
            changed.append(name)
            tex = new
    if not a.check:
        open(a.tex, "w").write(tex)
    print(("would change: " if a.check else "rewrote: ") + (", ".join(changed) or "nothing"))
    if missing:
        print("left unchanged: " + "; ".join(missing), file=sys.stderr)
    if not a.check:
        here = os.path.dirname(os.path.abspath(a.tex))
        xlsx = None if a.xlsx == "none" else (a.xlsx or os.path.join(here, "Additional_file_2.xlsx"))
        ddir = None if a.data_dir == "none" else (a.data_dir or os.path.join(here, "additional-file-2"))
        if xlsx or ddir:
            export(a.tex, ddir, xlsx, a.workbook_title)


if __name__ == "__main__":
    main()
