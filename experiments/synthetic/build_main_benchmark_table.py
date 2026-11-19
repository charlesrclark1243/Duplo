#!/usr/bin/env python3
"""Build the data table of Figure 2 (main benchmark, on-target reads) from the held-out score files.

For each held-out library (1-3 = seeds 2026-2028), on-target (scope "viral") read- and pair-level F1
at the moderate setting and each accuracy:
  Duplo, TELSVirus, pbmarkdup   results/heldout/s<seed>/full_1m/moderate/SCORES.tsv
  Coord_full                    Picard MarkDuplicates on the complete reference (viral panel + host),
                                results/heldout/s<seed>/markdup_hostref/SCORES_hostref.tsv
  Coord_removed                 Picard MarkDuplicates without the library's source sequences
                                (degraded-reference tier "exact"),
                                results/degraded_reference/Synth_heldout_s<seed>/scores_exact.tsv
  Coord_removed unaligned       percentage of on-target reads with no primary alignment in that tier
F1 is rounded to four decimals, the unaligned percentage to one.

    python3 experiments/synthetic/build_main_benchmark_table.py
        [--out results/heldout/main_benchmark_ontarget_f1.tsv]
    python3 experiments/synthetic/build_main_benchmark_table.py --crop0
        Duplo and TELSVirus with crop_len=0, from results/heldout/s<seed>/crop0/full_1m/moderate/SCORES_tls.tsv
        (crop0_full1m.sh + crop0_full1m_tls.sh); every other method as above. Default output
        results/heldout/main_benchmark_ontarget_f1_crop0.tsv.

The degraded-reference scores are read from this repository's results/, or from the ablations
worktree's (ABLATIONS_REPO, default ../Duplo-ablations) where the paper's runs wrote them.
"""
import argparse
import csv
import os

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
ABL = os.environ.get("ABLATIONS_REPO", os.path.join(os.path.dirname(REPO), "Duplo-ablations"))
LIBS = [(1, 2026), (2, 2027), (3, 2028)]
ACCS = ["acc090", "acc095", "acc099"]
# table name -> method name in SCORES.tsv
FULL_1M = [("Duplo", "Duplo"), ("TELSVirus", "TLS-BLAT"), ("pbmarkdup", "pbmarkdup")]


def degraded_dir(seed):
    own = os.path.join(REPO, "results", "degraded_reference", f"Synth_heldout_s{seed}")
    return own if os.path.exists(own) else os.path.join(ABL, "results", "degraded_reference", f"Synth_heldout_s{seed}")


def viral_rows(path, method, tier=None):
    """{accuracy: row} for one method's on-target rows of a score table."""
    out = {}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["scope"] == "viral" and r["method"] == method and (tier is None or r["tier"] == tier):
                out[r["accuracy"]] = r
    missing = [a for a in ACCS if a not in out]
    if missing:
        raise SystemExit(f"{path}: no viral rows for {method} at {', '.join(missing)}")
    return out


def f1_lines(lib, name, rows):
    return [[str(lib), name, level] + [str(round(float(rows[a][f"{level}_F1"]), 4)) for a in ACCS]
            for level in ("read", "pair")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=None)
    ap.add_argument("--crop0", action="store_true", help="Duplo and TELSVirus with crop_len=0 (crop0/full_1m/moderate/SCORES_tls.tsv)")
    a = ap.parse_args()
    a.out = a.out or os.path.join(REPO, "results", "heldout", "main_benchmark_ontarget_f1" + ("_crop0" if a.crop0 else "") + ".tsv")
    lines = []
    for lib, seed in LIBS:
        res = os.path.join(REPO, "results", "heldout", f"s{seed}")
        scores = os.path.join(res, "full_1m", "moderate", "SCORES.tsv")
        crop0 = os.path.join(res, "crop0", "full_1m", "moderate", "SCORES_tls.tsv") if a.crop0 else scores
        full = viral_rows(os.path.join(res, "markdup_hostref", "SCORES_hostref.tsv"), "picard")
        removed = viral_rows(os.path.join(degraded_dir(seed), "scores_exact.tsv"), "Picard", tier="exact")
        lines += f1_lines(lib, "Duplo", viral_rows(crop0, "Duplo"))
        lines += f1_lines(lib, "Coord_full", full)
        lines += f1_lines(lib, "Coord_removed", removed)
        # each coordinate-based tool reported separately (2026-11-17): Coord_* above is Picard MarkDuplicates
        lines += f1_lines(lib, "SAMtools_full", viral_rows(os.path.join(res, "markdup_hostref", "SCORES_hostref.tsv"), "samtools"))
        lines += f1_lines(lib, "FastDup_full", viral_rows(os.path.join(res, "markdup_hostref", "SCORES_hostref.tsv"), "FastDup"))
        lines += f1_lines(lib, "SAMtools_removed", viral_rows(os.path.join(degraded_dir(seed), "scores_exact.tsv"), "samtools", tier="exact"))
        lines += f1_lines(lib, "FastDup_removed", viral_rows(os.path.join(degraded_dir(seed), "scores_exact.tsv"), "FastDup", tier="exact"))
        for name, method in FULL_1M[1:]:
            lines += f1_lines(lib, name, viral_rows(crop0 if name == "TELSVirus" else scores, method))
        lines.append([str(lib), "Coord_removed", "unaligned"]
                     + [str(round(100 * float(removed[acc]["frac_unmapped"]), 1)) for acc in ACCS])
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as o:
        if a.crop0:
            o.write("# --crop0: Duplo and TLS-BLAT rows from crop0/full_1m/moderate/SCORES_tls.tsv (crop_len=0).\n")
        o.write("# Built by experiments/synthetic/build_main_benchmark_table.py from results/heldout/s{2026,2027,2028}/"
                "full_1m/moderate/SCORES.tsv (Duplo, TLS-BLAT, pbmarkdup),\n"
                "# markdup_hostref/SCORES_hostref.tsv (Coord_full = Picard viral+host) and degraded_reference "
                "scores_exact.tsv (Coord_removed); scope = viral.\n")
        o.write("library\tmethod\tlevel\t" + "\t".join(ACCS) + "\n")
        for row in lines:
            o.write("\t".join(row) + "\n")
    print(f"wrote {len(lines)} rows to {a.out}")


if __name__ == "__main__":
    main()
