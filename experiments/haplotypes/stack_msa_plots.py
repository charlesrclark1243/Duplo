#!/usr/bin/env python3
"""Stack haplotype_msa.py pictures of one sample, one per arm, into a single image, top to bottom, at the
width of the widest (user, 2026-10-31: oral samples whose fragment haplotypes differ between Duplo and
TELSVirus). Pictures that do not exist are skipped.
  stack_msa_plots.py --out <sample>_comparison.png <picture> [<picture> ...]
"""
import argparse

from PIL import Image


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("pictures", nargs="+")
    a = ap.parse_args()
    ims = []
    for p in a.pictures:
        try:
            ims.append(Image.open(p).convert("RGB"))
        except FileNotFoundError:
            continue
    w = max(im.width for im in ims)
    canvas = Image.new("RGB", (w, sum(im.height for im in ims)), "white")
    y = 0
    for im in ims:
        canvas.paste(im, (0, y))
        y += im.height
    canvas.save(a.out)
    print(f"wrote {a.out}: {len(ims)} pictures")


if __name__ == "__main__":
    main()
