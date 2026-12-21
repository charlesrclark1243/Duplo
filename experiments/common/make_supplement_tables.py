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
    python3 experiments/common/make_supplement_tables.py --only table-s11   # one block
    python3 experiments/common/make_supplement_tables.py --only none        # only re-export the XLSX

Blocks (2026-12-18; every block is in the paper) and their sources (D = this repository's results/):
  table-s2b/s3b/s4b  Tables S1-S3, enrich-viral-1/2/3: D/heldout/s*/crop0/full_1m (Duplo, TELSVirus at
                     crop length 0), full_1m/*/SCORES.tsv (other methods), dupclass/SCORES_dupclass_{complete,
                     reduced}.tsv (duplicate classification, complete and reduced viral database),
                     markdup_hostref/SCORES_hostref.tsv, D/clumpify_groups/ and D/dedupe_sh/SCORES.tsv
  table-s11          Table S4: D/experiments/titrations/uncapped/uncapped.tsv (slurm/serum/titrations_uncapped.sh)
  table-s14          Table S5: D/consensus_accuracy_v2_crop0/per_cluster.tsv (slurm/synthetic/crop0_consensus_accuracy.sh)
  table-s16          Table S6: D/read_metrics_split/ and D/read_metrics_fastdup/read_metrics.tsv (slurm/serum/read_metrics.sh)
  table-s17          Table S7: D/consensus_vs_members_ed/ (slurm/serum/consensus_vs_members_ed.sh)
  table-s30          Table S8: D/experiments/titrations/quality_filter/quality_filter.tsv (slurm/serum/quality_filter.sh)
  table-s29          Table S10: D/mixed_strands/s*/crop0/SCORES_dupclass.tsv and D/heldout/s*/dupclass/ (mixed_strands*.sh)
  table-s28          Table S11: D/experiments/oral/species/detection_support/detection_support.tsv (slurm/oral/species.sh)
  table-edit-frac    Table S12: D/tuning_rerun_2026-12-11/<dataset>/pairs.tsv (slurm/tuning/edit_frac_table.sh)
Table S9 (oral accessions) is written by hand. Scopes: "viral" reads come from the viral database and
"background" reads from the host genome.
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
        # Tables S1-S3: duplicate classification (slurm/synthetic/score_dup_class.sh, 2026-12-01)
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


# --------------------------------------------------------------------------- Tables S1-S3 (blocks table-s2b, s3b, s4b)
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






# --------------------------------------------------------------------------- Table S4 (block table-s11)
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




# --------------------------------------------------------------------------- Table S5 (block table-s14)
SIZES = ["2", "3-5", "6-20", ">20"]


def consensus_frames():
    v2 = pd.read_csv(f"{M('consensus_accuracy_v2_crop0')}/per_cluster.tsv", sep="\t")  # crop-0 clusters
    v2["cls"] = np.where(v2.tied_majority == 1, "tied", np.where(v2.purity == 1, "pure", "impure"))
    return v2[v2.scope == "on-target"]


def table_consensus_sizes():
    v2 = consensus_frames()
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


# --------------------------------------------------------------------------- Tables S6-S7 (blocks table-s16, s17)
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


def table_quality_filter():
    """Serum depth and genome coverage with samtools mpileup's base-quality filter at its default
    (min-BQ 13, as in Table S4 and main-text Figure 3) and off (min-BQ 0), from serum_quality_filter.sh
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


def table_mixed_strands():
    """Reads from both strands on all three held-out virus sets (rebuilt 2026-12-03 for the main-text Results on simulated data,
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


SIZE_RANGES = [("2", 2, 2), ("3-5", 3, 5), ("6-20", 6, 20), (">20", 21, 10**9)]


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


# --------------------------------------------------------------------------- driver
BLOCKS = {
    **{f"table-s{1 + n}b": (lambda lib=lib: table_full(lib, None, "viral")) for lib, n in LIBS},
    "table-s11": table_serum,
    "table-s14": table_consensus_sizes,
    "table-s16": table_serum_reads,
    "table-s17": table_consensus_real,
    "table-s28": table_detection_support,
    "table-s29": table_mixed_strands,
    "table-s30": table_quality_filter,
    "table-edit-frac": table_edit_frac,   # Table S12 (formerly Supplementary Figure S2)
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tex", default=TEX)
    ap.add_argument("--check", action="store_true", help="report which blocks would change; write nothing")
    ap.add_argument("--only", help="comma-separated block names (e.g. table-s11); default every block")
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
