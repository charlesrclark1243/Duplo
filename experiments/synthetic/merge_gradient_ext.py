#!/usr/bin/env python3
"""Merge the extended similarity subsets (band floors 0.765-0.936, slurm/synthetic/gradient_ext.sh) with
the original gradient (floors 0.289-0.731) into new combined score files. The originals are read
only. The extended grid reproduces every original cell exactly (checked by gradient_ext.sh),
and the two sets of floors do not overlap, so the rows are simply concatenated.

Writes, in --out:
  gradient_scores_{loose,moderate,strict}.tsv           original + extension
  gradient_scores_moderate_with_srcremoved.tsv          as slurm/synthetic/gradient_srcremoved.sh builds it:
      the moderate rows plus the coordinate-based tools aligned to the sources-removed panel,
      renamed "<tool> (sources removed)"

  merge_gradient_ext.py --out results/heldout/s2026/gradient_combined

With --crop0, the gradient rows come instead from crop0/{gradient,gradient_ext}/
gradient_scores_<setting>_crop0_tls.tsv (crop0_gradient.sh + crop0_gradient_tls.sh: Duplo and TELSVirus
with crop_len=0, every other tool unchanged), written to gradient_combined_crop0 by default:

  merge_gradient_ext.py --crop0
"""
import argparse
import os

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
RES = os.path.join(REPO, "results", "heldout", "s2026")
DATA = os.environ.get("DATA_DIR", os.path.join(os.path.dirname(REPO), "data"))


def rows(path):
    with open(path) as f:
        hdr = next(f)
        return hdr, [ln for ln in f if ln.strip()]


def floors(lines):
    return {ln.split("\t", 1)[0].split("_")[1] for ln in lines}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=None)
    ap.add_argument("--crop0", action="store_true",
                    help="Duplo and TELSVirus rows with crop_len=0 (crop0/<gradient>/*_crop0_tls.tsv)")
    a = ap.parse_args()
    a.out = a.out or f"{RES}/gradient_combined" + ("_crop0" if a.crop0 else "")
    os.makedirs(a.out, exist_ok=True)

    def src_file(g, s):
        if a.crop0:
            return f"{RES}/crop0/{g}/gradient_scores_{s}_crop0_tls.tsv"
        return f"{RES}/{g}/gradient_scores_{s}.tsv"

    for s in ("loose", "moderate", "strict"):
        h0, r0 = rows(src_file("gradient", s))
        h1, r1 = rows(src_file("gradient_ext", s))
        assert h0 == h1, f"header mismatch in {s}"
        clash = floors(r0) & floors(r1)
        assert not clash, f"floors in both files: {clash}"
        with open(f"{a.out}/gradient_scores_{s}.tsv", "w") as o:
            o.write(h0)
            o.writelines(r0 + r1)
        print(f"{s}: {len(r0)} + {len(r1)} rows, floors {len(floors(r0))} + {len(floors(r1))}")
    hdr, mod = rows(f"{a.out}/gradient_scores_moderate.tsv")
    src = []
    for p in (f"{DATA}/Synth_heldout_s2026_chain_srcremoved/gradient_scores_srcremoved.tsv",
              f"{DATA}/Synth_heldout_s2026_chain_ext_srcremoved/gradient_scores_srcremoved.tsv"):
        _, r = rows(p)
        for ln in r:
            c = ln.rstrip("\n").split("\t")
            if c[7].endswith(" (viral+host)"):
                c[7] = c[7][: -len(" (viral+host)")] + " (sources removed)"
                src.append("\t".join(c) + "\n")
    with open(f"{a.out}/gradient_scores_moderate_with_srcremoved.tsv", "w") as o:
        o.write(hdr)
        o.writelines(mod + src)
    print(f"moderate_with_srcremoved: {len(mod)} + {len(src)} sources-removed rows")


if __name__ == "__main__":
    main()
